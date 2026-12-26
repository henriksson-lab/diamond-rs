//! Partitioned seed array matching C++ DIAMOND's SeedArray.
//!
//! Seeds are partitioned by their low bits (seedp_bits) into buckets.
//! Within each partition, entries are stored contiguously in a flat array.
//! This gives cache-friendly access during the join phase and enables
//! per-partition parallelism.

use crate::basic::reduction::Reduction;
use crate::basic::seed::{self, PackedSeed, SeedPartition};
use crate::basic::seed_iterator::SketchIterator;
use crate::basic::shape::Shape;
use crate::basic::value::{Letter, Loc};
#[cfg(test)]
use crate::basic::value::{MASK_LETTER, SEED_MASK};
use crate::search::seed_match::SeedMatch;
use crate::util::data_structures::BitVector;

/// A single entry in the seed array: the seed key (with partition bits stripped)
/// and the location it came from.
#[derive(Clone, Copy, Debug)]
pub struct SeedEntry {
    /// Seed key with low seedp_bits removed (the "offset" part).
    pub key: u32,
    /// Absolute location in the padded `SequenceSet` backing store. This is
    /// upstream's pointer-relative location: records are separated by one
    /// delimiter and the first record starts after the perimeter padding.
    pub loc: u32,
}

/// Partitioned seed array. Seeds are grouped by `seed & seedp_mask` into partitions.
/// Within each partition, entries are stored contiguously.
pub struct SeedArray {
    /// Flat storage of all entries, grouped by partition.
    data: Vec<SeedEntry>,
    /// offsets[p] = start index of partition p in data. Length = num_partitions + 1.
    offsets: Vec<usize>,
    /// Absolute sequence starts for decoding `SeedEntry::loc`.
    seq_offsets: Vec<u32>,
    /// Number of partition bits.
    pub seedp_bits: i32,
}

/// Upstream `SeedHistogram` counts for one shape, retaining the sequence
/// partition that produced each count.  The worker dimension is required to
/// derive disjoint fill cursors without atomics while preserving record order.
pub struct WorkerPartitionCounts {
    worker_counts: Vec<Vec<usize>>,
    sequence_count: usize,
    num_partitions: usize,
}

/// Match upstream `enum_seeds`: reduce a complete sequence once, then extract
/// every overlapping shape from the compact reduced bytes.  Seed masking is
/// preserved as the reduction's sentinel so `set_seed_reduced` rejects exactly
/// the same windows as the direct extractor.
#[inline]
fn reduce_seed_sequence_into(seq: &[Letter], reduction: &Reduction, out: &mut Vec<Letter>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().map(|&raw| reduction.reduce_seed_letter(raw)));
}

/// Round-local source-query membership. Context records keep their original
/// positions and sequence boundaries; skipped records are never compacted.
#[inline]
pub(crate) fn query_is_skipped(skip: Option<&BitVector>, contexts: usize, context: usize) -> bool {
    skip.is_some_and(|mask| mask.get(context / contexts))
}

pub(crate) fn validate_query_skip(
    skip: Option<&BitVector>,
    contexts: usize,
    sequence_count: usize,
) {
    assert!(contexts > 0, "query context count must be positive");
    if let Some(mask) = skip {
        assert_eq!(
            mask.size() as usize,
            sequence_count.div_ceil(contexts),
            "source-query skip mask does not cover the context block"
        );
    }
}

/// Source SequenceSet::source_length uses the GLOBAL context count, including
/// reference protein records in a translated search. An incomplete trailing
/// group with fewer than three records is undefined upstream; safely reject
/// it only while a positive length threshold is active.
#[inline]
pub(crate) fn query_is_too_short(
    seqs: &[&[Letter]],
    contexts: usize,
    minimum: Loc,
    context: usize,
) -> bool {
    if minimum <= 0 {
        return false;
    }
    if contexts == 1 {
        return seqs[context].len() < minimum as usize;
    }
    assert!(contexts > 0);
    let begin = context - context % contexts;
    let Some(group) = seqs.get(begin..begin + 3) else {
        return true;
    };
    let length = group
        .iter()
        .try_fold(2usize, |total, seq| total.checked_add(seq.len()));
    length.is_none_or(|length| length < minimum as usize)
}

impl SeedArray {
    fn sequence_offsets(seqs: &[&[Letter]]) -> Vec<u32> {
        let mut offsets = Vec::with_capacity(seqs.len() + 1);
        let mut total = crate::data::sequence_set::LetterStringSet::PERIMETER_PADDING;
        offsets.push(u32::try_from(total).expect("seed array compact location overflow"));
        for seq in seqs {
            total = total
                .checked_add(seq.len() + 1)
                .expect("sequence set length overflow");
            offsets.push(u32::try_from(total).expect("seed array compact location overflow"));
        }
        offsets
    }

    /// Compute the upstream block histogram for every shape in one traversal.
    /// Reduction is shared across shapes for each record, matching
    /// `SeedHistogram(... serial=false)` and its multi-shape `enum_seeds`.
    pub fn count_partitions_by_worker_all_shapes(
        seqs: &[&[Letter]],
        shapes: &[Shape],
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: usize,
    ) -> Vec<WorkerPartitionCounts> {
        Self::count_partitions_by_worker_all_shapes_with_skip(
            seqs,
            shapes,
            reduction,
            seedp_bits,
            min_query_len.min(Loc::MAX as usize) as Loc,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn count_partitions_by_worker_all_shapes_with_skip(
        seqs: &[&[Letter]],
        shapes: &[Shape],
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: Loc,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Vec<WorkerPartitionCounts> {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        use rayon::prelude::*;

        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        let mask = seed::seedp_mask(seedp_bits);
        let worker_count = rayon::current_num_threads().min(seqs.len().max(1));
        let worker_range = |worker: usize| {
            let begin = worker * seqs.len() / worker_count;
            let end = (worker + 1) * seqs.len() / worker_count;
            begin..end
        };
        let by_worker: Vec<Vec<Vec<usize>>> = (0..worker_count)
            .into_par_iter()
            .map(|worker| {
                let mut counts = vec![vec![0usize; num_partitions]; shapes.len()];
                let mut reduced = Vec::new();
                for seq_id in worker_range(worker) {
                    if query_is_skipped(query_skip, query_contexts, seq_id) {
                        continue;
                    }
                    let seq = &seqs[seq_id];
                    reduce_seed_sequence_into(seq, reduction, &mut reduced);
                    for (shape_id, shape) in shapes.iter().enumerate() {
                        if query_is_too_short(seqs, query_contexts, min_query_len, seq_id)
                            || seq.len() < shape.length as usize
                        {
                            continue;
                        }
                        let last = seq.len() - shape.length as usize;
                        for pos in 0..=last {
                            if let Some(value) = shape.set_seed_reduced(
                                &reduced[pos..pos + shape.length as usize],
                                reduction,
                            ) {
                                counts[shape_id][seed::seed_partition(value, mask) as usize] += 1;
                            }
                        }
                    }
                }
                counts
            })
            .collect();

        (0..shapes.len())
            .map(|shape_id| WorkerPartitionCounts {
                worker_counts: by_worker
                    .iter()
                    .map(|worker| worker[shape_id].clone())
                    .collect(),
                sequence_count: seqs.len(),
                num_partitions,
            })
            .collect()
    }

    #[inline]
    pub fn seq_pos(&self, entry: SeedEntry) -> (u32, u32) {
        decode_seq_pos(&self.seq_offsets, entry)
    }

    pub fn seq_offsets(&self) -> &[u32] {
        &self.seq_offsets
    }

    /// Build a partitioned seed array from sequences.
    ///
    /// Two-pass approach matching C++ SeedArray:
    /// 1. Count seeds per partition (histogram)
    /// 2. Allocate and fill
    pub fn build(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
    ) -> Self {
        Self::build_with_complexity_cut(seqs, shape, reduction, seedp_bits, 0.0)
    }

    /// Build a seed index, optionally filtering out seeds whose unreduced
    /// composition has entropy below `complexity_cut`. This mirrors
    /// C++ DIAMOND's behavior, which masks low-complexity seeds during the
    /// seed-index construction (per-sensitivity `seed_cut` in
    /// `search/setup.cpp` * ln(2) * shape.weight).
    ///
    /// Parallel across input sequences. Each worker emits seeds into its own
    /// per-partition `Vec<SeedEntry>`; after the parallel phase the per-worker
    /// partitions are concatenated into the final flat array. This matches
    /// C++ DIAMOND's `OnePassBufferedWriter` model and removes the serial
    /// two-pass enumeration that previously dominated `blastp`'s wall time.
    pub fn build_with_complexity_cut(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
    ) -> Self {
        Self::build_with_complexity_cut_and_min_query_len(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            0,
        )
    }

    pub fn build_with_complexity_cut_and_min_query_len(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: usize,
    ) -> Self {
        Self::build_with_complexity_cut_and_min_query_len_partition_range(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            min_query_len,
            0,
            seed::seedp_count(seedp_bits) as usize,
        )
    }

    /// Build the per-sequence bottom-hash sketch used by `--faster`.
    /// Upstream reduces each complete sequence first, selects at most
    /// `sketch_size` seeds by Murmur hash, and only then partitions them.
    pub fn build_sketch_with_min_query_len(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        sketch_size: usize,
        min_query_len: usize,
    ) -> Self {
        Self::build_sketch_with_min_query_len_partition_range(
            seqs,
            shape,
            reduction,
            seedp_bits,
            sketch_size,
            min_query_len,
            0,
            seed::seedp_count(seedp_bits) as usize,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn build_sketch_with_min_query_len_partition_range(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        sketch_size: usize,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
    ) -> Self {
        Self::build_sketch_with_min_query_len_partition_range_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            sketch_size,
            min_query_len.min(Loc::MAX as usize) as Loc,
            partition_begin,
            partition_end,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn build_sketch_with_min_query_len_partition_range_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        sketch_size: usize,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        use rayon::prelude::*;

        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        debug_assert!(partition_begin <= partition_end);
        debug_assert!(partition_end <= num_partitions);
        let mask = seed::seedp_mask(seedp_bits);
        let seq_offsets = Self::sequence_offsets(seqs);
        let buckets = seqs
            .par_iter()
            .enumerate()
            .fold(
                || (0..num_partitions).map(|_| Vec::new()).collect::<Vec<_>>(),
                |mut buckets, (seq_id, seq)| {
                    if query_is_skipped(query_skip, query_contexts, seq_id) {
                        return buckets;
                    }
                    if query_is_too_short(seqs, query_contexts, min_query_len, seq_id)
                        || seq.len() < shape.length as usize
                    {
                        return buckets;
                    }
                    let reduced = reduction.reduce_seq(seq);
                    let mut iterator = SketchIterator::new(
                        &reduced,
                        shape,
                        sketch_size.min(i32::MAX as usize) as i32,
                        reduction,
                    );
                    while iterator.good() {
                        let packed = iterator.get();
                        let partition = seed::seed_partition(packed, mask) as usize;
                        if partition >= partition_begin && partition < partition_end {
                            buckets[partition].push(SeedEntry {
                                key: seed::seed_partition_offset(packed, seedp_bits as u64) as u32,
                                loc: seq_offsets[seq_id] + iterator.pos() as u32,
                            });
                        }
                        iterator.increment();
                    }
                    buckets
                },
            )
            .reduce(
                || (0..num_partitions).map(|_| Vec::new()).collect::<Vec<_>>(),
                |mut left, right| {
                    for (left, right) in left.iter_mut().zip(right) {
                        left.extend(right);
                    }
                    left
                },
            );

        let mut offsets = Vec::with_capacity(num_partitions + 1);
        offsets.push(0);
        for bucket in &buckets {
            offsets.push(offsets.last().copied().unwrap() + bucket.len());
        }
        let mut data = Vec::with_capacity(*offsets.last().unwrap());
        for bucket in buckets {
            data.extend(bucket);
        }
        Self {
            data,
            offsets,
            seq_offsets,
            seedp_bits,
        }
    }

    pub fn build_with_complexity_cut_and_min_query_len_partition_range(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
    ) -> Self {
        Self::build_with_complexity_cut_and_min_query_len_partition_range_reuse(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            min_query_len,
            partition_begin,
            partition_end,
            Vec::new(),
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn build_with_complexity_cut_and_min_query_len_partition_range_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        Self::build_with_complexity_cut_and_min_query_len_partition_range_reuse_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            min_query_len,
            partition_begin,
            partition_end,
            Vec::new(),
            query_skip,
            query_contexts,
        )
    }

    pub fn build_with_complexity_cut_and_min_query_len_partition_range_reuse(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
        data: Vec<SeedEntry>,
    ) -> Self {
        Self::build_with_complexity_cut_and_min_query_len_partition_range_reuse_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            min_query_len.min(Loc::MAX as usize) as Loc,
            partition_begin,
            partition_end,
            data,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn build_with_complexity_cut_and_min_query_len_partition_range_reuse_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        mut data: Vec<SeedEntry>,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};

        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        debug_assert!(partition_begin <= partition_end);
        debug_assert!(partition_end <= num_partitions);
        let filter_partitions = partition_begin != 0 || partition_end != num_partitions;
        let mask = seed::seedp_mask(seedp_bits);
        let shape_length = shape.length as usize;
        let seq_offsets = Self::sequence_offsets(seqs);

        if rayon::current_num_threads() == 1 {
            let mut counts = vec![0usize; num_partitions];
            let mut reduced = Vec::new();
            for (seq_id, seq) in seqs.iter().enumerate() {
                if query_is_skipped(query_skip, query_contexts, seq_id) {
                    continue;
                }
                let slen = seq.len();
                if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                    continue;
                }
                if slen < shape_length {
                    continue;
                }
                if complexity_cut <= 0.0 {
                    reduce_seed_sequence_into(seq, reduction, &mut reduced);
                }
                let seed_seq = if complexity_cut > 0.0 {
                    *seq
                } else {
                    reduced.as_slice()
                };
                let last = slen - shape_length;
                for pos in 0..=last {
                    let window = &seed_seq[pos..pos + shape_length];
                    let seed = if complexity_cut > 0.0 {
                        shape.set_seed_with_complexity(window, reduction, complexity_cut)
                    } else {
                        shape.set_seed_reduced(window, reduction)
                    };
                    if let Some(s) = seed {
                        let p = seed::seed_partition(s, mask) as usize;
                        if filter_partitions && (p < partition_begin || p >= partition_end) {
                            continue;
                        }
                        counts[p] += 1;
                    }
                }
            }

            let mut offsets = vec![0usize; num_partitions + 1];
            for p in 0..num_partitions {
                offsets[p + 1] = offsets[p]
                    .checked_add(counts[p])
                    .expect("seed array partition size overflow");
            }
            let total = offsets[num_partitions];
            let mut cursors = offsets[..num_partitions].to_vec();
            data.clear();
            if data.capacity() < total {
                data.reserve_exact(total);
            }
            let data_ptr = data.as_mut_ptr();
            for (seq_id, seq) in seqs.iter().enumerate() {
                if query_is_skipped(query_skip, query_contexts, seq_id) {
                    continue;
                }
                let slen = seq.len();
                if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                    continue;
                }
                if slen < shape_length {
                    continue;
                }
                if complexity_cut <= 0.0 {
                    reduce_seed_sequence_into(seq, reduction, &mut reduced);
                }
                let seed_seq = if complexity_cut > 0.0 {
                    *seq
                } else {
                    reduced.as_slice()
                };
                let last = slen - shape_length;
                for pos in 0..=last {
                    let window = &seed_seq[pos..pos + shape_length];
                    let seed = if complexity_cut > 0.0 {
                        shape.set_seed_with_complexity(window, reduction, complexity_cut)
                    } else {
                        shape.set_seed_reduced(window, reduction)
                    };
                    if let Some(s) = seed {
                        let p = seed::seed_partition(s, mask) as usize;
                        if filter_partitions && (p < partition_begin || p >= partition_end) {
                            continue;
                        }
                        let key = seed::seed_partition_offset(s, seedp_bits as u64) as u32;
                        let idx = cursors[p];
                        cursors[p] += 1;
                        // SAFETY: pass 1 counted the exact number of entries
                        // for every partition, and `idx` advances within the
                        // reserved range `[offsets[p], offsets[p + 1])`.
                        unsafe {
                            std::ptr::write(
                                data_ptr.add(idx),
                                SeedEntry {
                                    key,
                                    loc: seq_offsets[seq_id] + pos as u32,
                                },
                            );
                        }
                    }
                }
            }

            for p in 0..num_partitions {
                assert_eq!(cursors[p], offsets[p + 1]);
            }
            // SAFETY: the cursor checks above confirm that every slot in
            // `0..total` was initialized exactly once.
            unsafe {
                data.set_len(total);
            }
            return SeedArray {
                data,
                offsets,
                seq_offsets,
                seedp_bits,
            };
        }

        // Two-pass build matching C++'s `SeedArray::SeedArray(...with histogram)`:
        //   pass 1: scan all sequences in parallel, count seeds per partition
        //   pass 2: allocate one contiguous Vec sized to the total, then give
        //           every worker an exact, disjoint slice of each partition
        // This avoids the gigabyte-scale intermediate `Vec<Raw>` and the
        // sequential bucket-sort copy that the prior implementation needed,
        // without a locked atomic increment for every emitted seed.

        let worker_count = rayon::current_num_threads().min(seqs.len().max(1));
        let worker_range = |worker: usize| {
            let begin = worker * seqs.len() / worker_count;
            let end = (worker + 1) * seqs.len() / worker_count;
            begin..end
        };

        // Keep the small worker-by-partition histogram. Besides giving the
        // global counts, its prefix sums are the workers' non-overlapping
        // output ranges in pass 2.
        let worker_counts: Vec<Vec<usize>> = (0..worker_count)
            .into_par_iter()
            .map(|worker| {
                let mut counts = vec![0usize; num_partitions];
                let mut reduced = Vec::new();
                for seq_id in worker_range(worker) {
                    if query_is_skipped(query_skip, query_contexts, seq_id) {
                        continue;
                    }
                    let seq = &seqs[seq_id];
                    let slen = seq.len();
                    if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                        continue;
                    }
                    if slen < shape_length {
                        continue;
                    }
                    if complexity_cut <= 0.0 {
                        reduce_seed_sequence_into(seq, reduction, &mut reduced);
                    }
                    let seed_seq = if complexity_cut > 0.0 {
                        *seq
                    } else {
                        reduced.as_slice()
                    };
                    let last = slen - shape_length;
                    for pos in 0..=last {
                        let window = &seed_seq[pos..pos + shape_length];
                        let seed = if complexity_cut > 0.0 {
                            shape.set_seed_with_complexity(window, reduction, complexity_cut)
                        } else {
                            shape.set_seed_reduced(window, reduction)
                        };
                        if let Some(s) = seed {
                            let p = seed::seed_partition(s, mask) as usize;
                            if filter_partitions && (p < partition_begin || p >= partition_end) {
                                continue;
                            }
                            counts[p] += 1;
                        }
                    }
                }
                counts
            })
            .collect();

        let mut counts = vec![0usize; num_partitions];
        for local in &worker_counts {
            for (total, &count) in counts.iter_mut().zip(local) {
                *total = total
                    .checked_add(count)
                    .expect("seed array partition size overflow");
            }
        }

        let mut offsets = vec![0usize; num_partitions + 1];
        for p in 0..num_partitions {
            offsets[p + 1] = offsets[p]
                .checked_add(counts[p])
                .expect("seed array partition size overflow");
        }
        let total = offsets[num_partitions];

        let mut worker_cursors = Vec::with_capacity(worker_count);
        let mut next = offsets[..num_partitions].to_vec();
        for local in &worker_counts {
            worker_cursors.push(next.clone());
            for (cursor, &count) in next.iter_mut().zip(local) {
                *cursor += count;
            }
        }
        data.clear();
        if data.capacity() < total {
            data.reserve_exact(total);
        }
        let data_ptr = data.as_mut_ptr() as usize; // smuggle pointer across threads

        let final_cursors: Vec<Vec<usize>> = worker_cursors
            .into_par_iter()
            .enumerate()
            .map(|(worker, mut cursors)| {
                let mut reduced = Vec::new();
                for seq_id in worker_range(worker) {
                    if query_is_skipped(query_skip, query_contexts, seq_id) {
                        continue;
                    }
                    let seq = seqs[seq_id];
                    let slen = seq.len();
                    if (query_is_too_short(seqs, query_contexts, min_query_len, seq_id))
                        || slen < shape_length
                    {
                        continue;
                    }
                    if complexity_cut <= 0.0 {
                        reduce_seed_sequence_into(seq, reduction, &mut reduced);
                    }
                    let seed_seq = if complexity_cut > 0.0 {
                        seq
                    } else {
                        reduced.as_slice()
                    };
                    let last = slen - shape_length;
                    for pos in 0..=last {
                        let window = &seed_seq[pos..pos + shape_length];
                        let seed = if complexity_cut > 0.0 {
                            shape.set_seed_with_complexity(window, reduction, complexity_cut)
                        } else {
                            shape.set_seed_reduced(window, reduction)
                        };
                        if let Some(s) = seed {
                            let p = seed::seed_partition(s, mask) as usize;
                            if filter_partitions && (p < partition_begin || p >= partition_end) {
                                continue;
                            }
                            let key = seed::seed_partition_offset(s, seedp_bits as u64) as u32;
                            let idx = cursors[p];
                            cursors[p] += 1;
                            // SAFETY: pass 1 assigned this worker an exact
                            // disjoint subrange of partition `p`; `idx`
                            // advances only inside that range.
                            unsafe {
                                let ptr = (data_ptr as *mut SeedEntry).add(idx);
                                std::ptr::write(
                                    ptr,
                                    SeedEntry {
                                        key,
                                        loc: seq_offsets[seq_id] + pos as u32,
                                    },
                                );
                            }
                        }
                    }
                }
                cursors
            })
            .collect();

        for p in 0..num_partitions {
            assert_eq!(
                final_cursors
                    .last()
                    .map_or(offsets[p], |cursors| cursors[p]),
                offsets[p + 1],
                "seed array partition {p} was not fully initialized"
            );
        }
        // SAFETY: The pass-1 counts determined `offsets`, each write above used
        // a unique cursor slot in `offsets[p]..offsets[p+1]`, and the cursor
        // check confirms every slot in `0..total` was initialized before the
        // vector length becomes visible to safe Rust.
        unsafe {
            data.set_len(total);
        }

        SeedArray {
            data,
            offsets,
            seq_offsets,
            seedp_bits,
        }
    }

    pub fn build_partition_range_one_pass(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
    ) -> Self {
        Self::build_partition_range_one_pass_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            min_query_len.min(Loc::MAX as usize) as Loc,
            partition_begin,
            partition_end,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn build_partition_range_one_pass_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        debug_assert!(partition_begin <= partition_end);
        debug_assert!(partition_end <= num_partitions);
        let mask = seed::seedp_mask(seedp_bits);
        let shape_length = shape.length as usize;
        let seq_offsets = Self::sequence_offsets(seqs);
        let range_len = partition_end - partition_begin;
        let mut buckets: Vec<Vec<SeedEntry>> = (0..range_len).map(|_| Vec::new()).collect();

        for (seq_id, seq) in seqs.iter().enumerate() {
            if query_is_skipped(query_skip, query_contexts, seq_id) {
                continue;
            }
            let slen = seq.len();
            if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                continue;
            }
            if slen < shape_length {
                continue;
            }
            let last = slen - shape_length;
            let seq_offset = seq_offsets[seq_id];
            for pos in 0..=last {
                let window = &seq[pos..pos + shape_length];
                if let Some(s) = shape.set_seed(window, reduction) {
                    let p = seed::seed_partition(s, mask) as usize;
                    if p < partition_begin || p >= partition_end {
                        continue;
                    }
                    let key = seed::seed_partition_offset(s, seedp_bits as u64) as u32;
                    buckets[p - partition_begin].push(SeedEntry {
                        key,
                        loc: seq_offset + pos as u32,
                    });
                }
            }
        }

        let mut offsets = vec![0usize; num_partitions + 1];
        let mut total = 0usize;
        for p in 0..num_partitions {
            if p >= partition_begin && p < partition_end {
                total = total
                    .checked_add(buckets[p - partition_begin].len())
                    .expect("seed array partition size overflow");
            }
            offsets[p + 1] = total;
        }

        let mut data = Vec::with_capacity(total);
        for bucket in buckets {
            data.extend(bucket);
        }

        SeedArray {
            data,
            offsets,
            seq_offsets,
            seedp_bits,
        }
    }

    pub fn count_partitions(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: usize,
    ) -> Vec<usize> {
        Self::count_partitions_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            complexity_cut,
            min_query_len.min(Loc::MAX as usize) as Loc,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn count_partitions_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        complexity_cut: f64,
        min_query_len: Loc,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Vec<usize> {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        let mask = seed::seedp_mask(seedp_bits);
        let shape_length = shape.length as usize;
        let raw_weight12 = shape.weight == 12 && reduction.size() == 10;
        let mut counts = vec![0usize; num_partitions];
        let mut reduced = Vec::new();
        for (seq_id, seq) in seqs.iter().enumerate() {
            if query_is_skipped(query_skip, query_contexts, seq_id) {
                continue;
            }
            let slen = seq.len();
            if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                continue;
            }
            if slen < shape_length {
                continue;
            }
            if complexity_cut <= 0.0 {
                reduce_seed_sequence_into(seq, reduction, &mut reduced);
            }
            let seed_seq = if complexity_cut > 0.0 {
                *seq
            } else {
                reduced.as_slice()
            };
            let last = slen - shape_length;
            for pos in 0..=last {
                let seed = if complexity_cut > 0.0 {
                    let window = &seed_seq[pos..pos + shape_length];
                    shape.set_seed_with_complexity(window, reduction, complexity_cut)
                } else if raw_weight12 {
                    // SAFETY: `slen >= shape_length`, `pos <= last`, and the
                    // reduced buffer has exactly `slen` entries. Shape's
                    // selected positions are all below `shape_length`.
                    unsafe { shape.set_seed_reduced_12_unchecked(seed_seq.as_ptr().add(pos)) }
                } else {
                    let window = &seed_seq[pos..pos + shape_length];
                    shape.set_seed_reduced(window, reduction)
                };
                if let Some(seed) = seed {
                    counts[seed::seed_partition(seed, mask) as usize] += 1;
                }
            }
        }
        counts
    }

    pub fn build_partition_range_from_counts_reuse(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
        counts: &[usize],
        data: Vec<SeedEntry>,
    ) -> Self {
        Self::build_partition_range_from_counts_reuse_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            min_query_len.min(Loc::MAX as usize) as Loc,
            partition_begin,
            partition_end,
            counts,
            data,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn build_partition_range_from_counts_reuse_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        counts: &[usize],
        mut data: Vec<SeedEntry>,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        debug_assert_eq!(counts.len(), num_partitions);
        debug_assert!(partition_begin <= partition_end);
        debug_assert!(partition_end <= num_partitions);
        let mask = seed::seedp_mask(seedp_bits);
        let shape_length = shape.length as usize;
        let raw_weight12 = shape.weight == 12 && reduction.size() == 10;
        let seq_offsets = Self::sequence_offsets(seqs);

        let mut offsets = vec![0usize; num_partitions + 1];
        let mut total = 0usize;
        for p in 0..num_partitions {
            if p >= partition_begin && p < partition_end {
                total = total
                    .checked_add(counts[p])
                    .expect("seed array partition size overflow");
            }
            offsets[p + 1] = total;
        }

        data.clear();
        if data.capacity() < total {
            data.reserve_exact(total);
        }

        let mut cursors = offsets[..num_partitions].to_vec();
        let data_ptr = data.as_mut_ptr();
        let mut reduced = Vec::new();

        for (seq_id, seq) in seqs.iter().enumerate() {
            if query_is_skipped(query_skip, query_contexts, seq_id) {
                continue;
            }
            let slen = seq.len();
            if query_is_too_short(seqs, query_contexts, min_query_len, seq_id) {
                continue;
            }
            if slen < shape_length {
                continue;
            }
            reduce_seed_sequence_into(seq, reduction, &mut reduced);
            let last = slen - shape_length;
            let seq_offset = seq_offsets[seq_id];
            for pos in 0..=last {
                let seed = if raw_weight12 {
                    // SAFETY: `slen >= shape_length`, `pos <= last`, and the
                    // reduced buffer has exactly `slen` entries. Shape's
                    // selected positions are all below `shape_length`.
                    unsafe { shape.set_seed_reduced_12_unchecked(reduced.as_ptr().add(pos)) }
                } else {
                    let window = &reduced[pos..pos + shape_length];
                    shape.set_seed_reduced(window, reduction)
                };
                if let Some(seed) = seed {
                    let partition = seed::seed_partition(seed, mask) as usize;
                    if partition < partition_begin || partition >= partition_end {
                        continue;
                    }
                    let key = seed::seed_partition_offset(seed, seedp_bits as u64) as u32;
                    let index = cursors[partition];
                    cursors[partition] += 1;
                    // Counts come from the caller; never write past this
                    // partition's slots even if they were computed with
                    // different parameters (one predictable compare per seed).
                    if index >= offsets[partition + 1] {
                        seed_count_mismatch();
                    }
                    unsafe {
                        std::ptr::write(
                            data_ptr.add(index),
                            SeedEntry {
                                key,
                                loc: seq_offset + pos as u32,
                            },
                        );
                    }
                }
            }
        }

        for p in partition_begin..partition_end {
            assert_eq!(cursors[p], offsets[p + 1]);
        }
        unsafe {
            data.set_len(total);
        }

        SeedArray {
            data,
            offsets,
            seq_offsets,
            seedp_bits,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn build_partition_range_from_worker_counts_reuse(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: usize,
        partition_begin: usize,
        partition_end: usize,
        histogram: &WorkerPartitionCounts,
        data: Vec<SeedEntry>,
    ) -> Self {
        Self::build_partition_range_from_worker_counts_reuse_with_skip(
            seqs,
            shape,
            reduction,
            seedp_bits,
            min_query_len.min(Loc::MAX as usize) as Loc,
            partition_begin,
            partition_end,
            histogram,
            data,
            None,
            1,
        )
    }

    /// Enumerate unaligned SOURCE queries without changing context IDs or offsets.
    #[allow(clippy::too_many_arguments)]
    pub fn build_partition_range_from_worker_counts_reuse_with_skip(
        seqs: &[&[Letter]],
        shape: &Shape,
        reduction: &Reduction,
        seedp_bits: i32,
        min_query_len: Loc,
        partition_begin: usize,
        partition_end: usize,
        histogram: &WorkerPartitionCounts,
        mut data: Vec<SeedEntry>,
        query_skip: Option<&BitVector>,
        query_contexts: usize,
    ) -> Self {
        validate_query_skip(query_skip, query_contexts, seqs.len());
        use rayon::prelude::*;

        let num_partitions = seed::seedp_count(seedp_bits) as usize;
        assert_eq!(histogram.sequence_count, seqs.len());
        assert_eq!(histogram.num_partitions, num_partitions);
        let worker_count = histogram.worker_counts.len();
        assert_eq!(
            worker_count,
            rayon::current_num_threads().min(seqs.len().max(1)),
            "seed histogram worker partition changed before fill"
        );
        let worker_range = |worker: usize| {
            let begin = worker * seqs.len() / worker_count;
            let end = (worker + 1) * seqs.len() / worker_count;
            begin..end
        };
        let mask = seed::seedp_mask(seedp_bits);
        let shape_length = shape.length as usize;
        let raw_weight12 = shape.weight == 12 && reduction.size() == 10;
        let seq_offsets = Self::sequence_offsets(seqs);

        let mut totals = vec![0usize; num_partitions];
        for worker in &histogram.worker_counts {
            for (total, &count) in totals.iter_mut().zip(worker) {
                *total = total
                    .checked_add(count)
                    .expect("seed array partition size overflow");
            }
        }
        let mut offsets = vec![0usize; num_partitions + 1];
        let mut total = 0usize;
        for partition in 0..num_partitions {
            if partition >= partition_begin && partition < partition_end {
                total = total
                    .checked_add(totals[partition])
                    .expect("seed array partition size overflow");
            }
            offsets[partition + 1] = total;
        }

        // Prefix each worker by all preceding workers in the same partition,
        // exactly like upstream `build_iterators`. Filling workers in parallel
        // therefore retains sequence order without atomics or a merge copy.
        let mut worker_cursors = Vec::with_capacity(worker_count);
        let mut next = offsets[..num_partitions].to_vec();
        for counts in &histogram.worker_counts {
            worker_cursors.push(next.clone());
            for partition in partition_begin..partition_end {
                next[partition] += counts[partition];
            }
        }
        // Exclusive end of every worker's range, so a worker can never write
        // into a neighbour's slots (a data race) or past the allocation.
        let mut worker_ends: Vec<Vec<usize>> = worker_cursors.iter().skip(1).cloned().collect();
        worker_ends.push(offsets[1..].to_vec());
        for (begin, end) in worker_cursors.iter().zip(&worker_ends) {
            for partition in partition_begin..partition_end {
                assert!(begin[partition] <= end[partition] && end[partition] <= total);
            }
        }
        data.clear();
        if data.capacity() < total {
            data.reserve_exact(total);
        }
        let data_ptr = data.as_mut_ptr() as usize;
        let final_cursors: Vec<Vec<usize>> = worker_cursors
            .into_par_iter()
            .zip(worker_ends.par_iter())
            .enumerate()
            .map(|(worker, (mut cursors, ends))| {
                let mut reduced = Vec::new();
                for seq_id in worker_range(worker) {
                    if query_is_skipped(query_skip, query_contexts, seq_id) {
                        continue;
                    }
                    let seq = seqs[seq_id];
                    if query_is_too_short(seqs, query_contexts, min_query_len, seq_id)
                        || seq.len() < shape_length
                    {
                        continue;
                    }
                    reduce_seed_sequence_into(seq, reduction, &mut reduced);
                    let last = seq.len() - shape_length;
                    for pos in 0..=last {
                        let seed = if raw_weight12 {
                            // SAFETY: `pos..pos+shape_length` is in `reduced`.
                            unsafe {
                                shape.set_seed_reduced_12_unchecked(reduced.as_ptr().add(pos))
                            }
                        } else {
                            shape.set_seed_reduced(&reduced[pos..pos + shape_length], reduction)
                        };
                        if let Some(seed) = seed {
                            let partition = seed::seed_partition(seed, mask) as usize;
                            if partition < partition_begin || partition >= partition_end {
                                continue;
                            }
                            let index = cursors[partition];
                            cursors[partition] += 1;
                            if index >= ends[partition] {
                                seed_count_mismatch();
                            }
                            // SAFETY: the check above keeps every worker
                            // inside its disjoint range within the allocation.
                            unsafe {
                                std::ptr::write(
                                    (data_ptr as *mut SeedEntry).add(index),
                                    SeedEntry {
                                        key: seed::seed_partition_offset(seed, seedp_bits as u64)
                                            as u32,
                                        loc: seq_offsets[seq_id] + pos as u32,
                                    },
                                );
                            }
                        }
                    }
                }
                cursors
            })
            .collect();
        // Every worker must have filled its whole range before set_len.
        for (cursors, ends) in final_cursors.iter().zip(&worker_ends) {
            for partition in partition_begin..partition_end {
                assert_eq!(cursors[partition], ends[partition]);
            }
        }
        // SAFETY: exact per-worker cursor checks above prove every slot written.
        unsafe { data.set_len(total) };
        Self {
            data,
            offsets,
            seq_offsets,
            seedp_bits,
        }
    }

    /// Get the entries for a given partition.
    #[inline]
    pub fn partition(&self, p: SeedPartition) -> &[SeedEntry] {
        let p = p as usize;
        &self.data[self.offsets[p]..self.offsets[p + 1]]
    }

    /// Get mutable entries for a given partition (for sorting).
    #[inline]
    pub fn partition_mut(&mut self, p: SeedPartition) -> &mut [SeedEntry] {
        let p = p as usize;
        let start = self.offsets[p];
        let end = self.offsets[p + 1];
        &mut self.data[start..end]
    }

    /// Borrow the underlying flat buffer mutably; the caller can use
    /// `split_at_mut` walks plus `partition_offset` to obtain disjoint
    /// per-partition mutable slices without copying.
    #[inline]
    pub fn data_mut(&mut self) -> &mut [SeedEntry] {
        &mut self.data
    }

    /// Start offset of partition `p` in the flat buffer. `partition_offset(n)`
    /// equals the total entry count.
    #[inline]
    pub fn partition_offset(&self, p: usize) -> usize {
        self.offsets[p]
    }

    /// Number of partitions.
    pub fn num_partitions(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Total number of entries.
    pub fn total_entries(&self) -> usize {
        self.data.len()
    }

    pub fn into_data(self) -> Vec<SeedEntry> {
        self.data
    }
}

#[inline]
pub fn decode_seq_pos(seq_offsets: &[u32], entry: SeedEntry) -> (u32, u32) {
    let loc = entry.loc;
    let i = seq_offsets.partition_point(|&x| x <= loc) - 1;
    (i as u32, loc - seq_offsets[i])
}

/// Compact accelerator for repeatedly resolving seed-array locations.
///
/// `SeedEntry::loc` is an absolute position in the padded sequence backing. The
/// straightforward decoder above therefore has to binary-search the record
/// offsets for every seed occurrence.  Stage 1 does that for both sides of
/// every joined key before the Hamming filter, while upstream can address its
/// packed locations directly.  Remembering the record that contains each
/// 64-letter boundary turns the hot lookup into one indexed load followed by
/// only the record boundaries crossed inside that small interval.  The table
/// is four bytes per 64 input letters, rather than a per-letter duplicate of
/// the sequence metadata.
pub(crate) struct SeqOffsetLocator<'a> {
    offsets: &'a [u32],
    block_seq: Vec<u32>,
}

impl<'a> SeqOffsetLocator<'a> {
    const BLOCK_SHIFT: u32 = 6;

    pub(crate) fn new(offsets: &'a [u32]) -> Self {
        debug_assert!(!offsets.is_empty());
        debug_assert!(offsets.windows(2).all(|pair| pair[0] <= pair[1]));
        let total = offsets.last().copied().unwrap_or(0) as usize;
        let block_count = total.div_ceil(1usize << Self::BLOCK_SHIFT);
        let mut block_seq = Vec::with_capacity(block_count);
        for block in 0..block_count {
            let loc = (block << Self::BLOCK_SHIFT) as u32;
            let seq = offsets
                .partition_point(|&offset| offset <= loc)
                .saturating_sub(1);
            block_seq.push(seq as u32);
        }
        Self { offsets, block_seq }
    }

    #[inline(always)]
    pub(crate) fn decode(&self, entry: SeedEntry) -> (u32, u32) {
        let loc = entry.loc;
        debug_assert!(self.offsets.last().is_some_and(|&total| loc < total));
        let mut seq = unsafe {
            *self
                .block_seq
                .get_unchecked((loc >> Self::BLOCK_SHIFT) as usize)
        } as usize;
        // Empty records and short records can share a 64-letter block.  Move
        // forward to exactly the last offset not greater than `loc`, matching
        // `partition_point` (including duplicate offsets) byte-for-byte.
        while unsafe { *self.offsets.get_unchecked(seq + 1) } <= loc {
            seq += 1;
        }
        (
            seq as u32,
            loc - unsafe { *self.offsets.get_unchecked(seq) },
        )
    }
}

/// Result of joining one partition: matched (query_loc, ref_loc) pairs.
pub struct JoinResult {
    pub query_locs: Vec<(u32, u32)>, // (seq_id, pos)
    pub ref_locs: Vec<(u32, u32)>,   // (seq_id, pos)
}

/// Per-partition matched-key information used to compute frequent-seed
/// statistics. Each entry records the start index and count of matching
/// entries on the query and ref sides for one shared key, into the
/// already-sorted partition slices.
pub struct PartitionBlocks {
    pub blocks: Vec<MatchBlock>,
}

#[derive(Clone, Copy)]
pub struct MatchBlock {
    pub q_start: u32,
    pub q_count: u32,
    pub r_start: u32,
    pub r_count: u32,
}

/// Upstream sorts seed partitions with a stable radix sorter. Seed-array
/// emission is already in increasing global-location order, so a stable sort
/// by the 32-bit partition key produces the required `(key, loc)` order without
/// an `O(n log n)` comparison sort. Tiny or externally-constructed partitions
/// retain the standard sorter, where radix setup would dominate.
fn sort_seed_partition(entries: &mut [SeedEntry]) {
    if entries.len() < 96 || !entries.windows(2).all(|pair| pair[0].loc <= pair[1].loc) {
        entries.sort_unstable_by_key(|entry| ((entry.key as u64) << 32) | entry.loc as u64);
        return;
    }

    let max_key = entries.iter().map(|entry| entry.key).max().unwrap_or(0);
    let passes = if max_key < (1 << 8) {
        1
    } else if max_key < (1 << 16) {
        2
    } else if max_key < (1 << 24) {
        3
    } else {
        4
    };
    let mut scratch = vec![entries[0]; entries.len()];
    for pass in 0..passes {
        let shift = pass * 8;
        let mut counts = [0usize; 256];
        let source: &[SeedEntry] = if pass & 1 == 0 { entries } else { &scratch };
        for entry in source {
            counts[((entry.key >> shift) & 0xff) as usize] += 1;
        }
        let mut next = [0usize; 256];
        let mut offset = 0usize;
        for (slot, count) in next.iter_mut().zip(counts) {
            *slot = offset;
            offset += count;
        }
        if pass & 1 == 0 {
            for &entry in entries.iter() {
                let bucket = ((entry.key >> shift) & 0xff) as usize;
                scratch[next[bucket]] = entry;
                next[bucket] += 1;
            }
        } else {
            for &entry in &scratch {
                let bucket = ((entry.key >> shift) & 0xff) as usize;
                entries[next[bucket]] = entry;
                next[bucket] += 1;
            }
        }
    }
    if passes & 1 != 0 {
        entries.copy_from_slice(&scratch);
    }
}

/// Sort the partitions and find every block of matching keys. Returns the
/// blocks (one per shared key) suitable for accumulating frequent-seed stats
/// and then emitting the join with a threshold filter. The partitions are
/// modified in place — they are left sorted by key.
pub fn match_blocks(query_part: &mut [SeedEntry], ref_part: &mut [SeedEntry]) -> PartitionBlocks {
    if query_part.is_empty() || ref_part.is_empty() {
        return PartitionBlocks { blocks: Vec::new() };
    }
    // C++ radix sort is stable over entries emitted in sequence/position
    // order. The Rust seed-array builder fills partitions in parallel, so an
    // unstable sort by the full logical order is both deterministic and closer
    // to C++ than preserving atomic insertion order for equal keys.
    sort_seed_partition(query_part);
    sort_seed_partition(ref_part);
    let mut blocks = Vec::new();
    let mut qi = 0usize;
    let mut ri = 0usize;
    while qi < query_part.len() && ri < ref_part.len() {
        let qk = query_part[qi].key;
        let rk = ref_part[ri].key;
        if qk < rk {
            qi += 1;
        } else if qk > rk {
            ri += 1;
        } else {
            let qi_start = qi;
            while qi < query_part.len() && query_part[qi].key == qk {
                qi += 1;
            }
            let ri_start = ri;
            while ri < ref_part.len() && ref_part[ri].key == rk {
                ri += 1;
            }
            blocks.push(MatchBlock {
                q_start: qi_start as u32,
                q_count: (qi - qi_start) as u32,
                r_start: ri_start as u32,
                r_count: (ri - ri_start) as u32,
            });
        }
    }
    PartitionBlocks { blocks }
}

/// Emit the join result for an already-sorted partition, skipping blocks
/// whose query or ref count exceeds the given thresholds. Mirrors the
/// frequent-seed mask in `diamond/src/data/frequent_seeds.cpp`.
pub fn emit_join_filtered(
    query_part: &[SeedEntry],
    ref_part: &[SeedEntry],
    query_offsets: &[u32],
    ref_offsets: &[u32],
    blocks: &PartitionBlocks,
    q_max: u32,
    r_max: u32,
) -> JoinResult {
    let mut query_locs = Vec::new();
    let mut ref_locs = Vec::new();
    for b in &blocks.blocks {
        if b.q_count > q_max || b.r_count > r_max {
            continue;
        }
        for q in b.q_start..b.q_start + b.q_count {
            for r in b.r_start..b.r_start + b.r_count {
                query_locs.push(decode_seq_pos(query_offsets, query_part[q as usize]));
                ref_locs.push(decode_seq_pos(ref_offsets, ref_part[r as usize]));
            }
        }
    }
    JoinResult {
        query_locs,
        ref_locs,
    }
}

/// Emit `SeedMatch` values directly for an already-sorted partition, skipping
/// frequent-seed blocks. This preserves the same pair order as
/// `emit_join_filtered` without materializing two intermediate location
/// vectors.
pub fn emit_seed_matches_filtered(
    query_part: &[SeedEntry],
    ref_part: &[SeedEntry],
    query_offsets: &[u32],
    ref_offsets: &[u32],
    blocks: &PartitionBlocks,
    q_max: u32,
    r_max: u32,
    partition: u32,
    seedp_bits: i32,
) -> Vec<SeedMatch> {
    let capacity = blocks
        .blocks
        .iter()
        .filter(|b| b.q_count <= q_max && b.r_count <= r_max)
        .map(|b| b.q_count as usize * b.r_count as usize)
        .sum();
    let mut matches = Vec::with_capacity(capacity);
    for b in &blocks.blocks {
        if b.q_count > q_max || b.r_count > r_max {
            continue;
        }
        let key = query_part[b.q_start as usize].key;
        let seed = ((key as PackedSeed) << seedp_bits) | partition as PackedSeed;
        for q in b.q_start..b.q_start + b.q_count {
            let q_entry = query_part[q as usize];
            let (query_id, query_pos) = decode_seq_pos(query_offsets, q_entry);
            for r in b.r_start..b.r_start + b.r_count {
                let r_entry = ref_part[r as usize];
                let (ref_id, ref_pos) = decode_seq_pos(ref_offsets, r_entry);
                matches.push(SeedMatch {
                    query_id,
                    query_pos,
                    ref_id,
                    ref_pos,
                    seed,
                    shape_id: 0,
                });
            }
        }
    }
    matches
}

/// Sort and emit `SeedMatch` values directly, without materializing
/// `MatchBlock`s. This is the normal C++ path when frequent-seed masking is
/// disabled: the hash join streams matching key groups straight to hits.
pub fn sort_merge_seed_matches(
    query_part: &mut [SeedEntry],
    ref_part: &mut [SeedEntry],
    query_offsets: &[u32],
    ref_offsets: &[u32],
    partition: u32,
    seedp_bits: i32,
) -> Vec<SeedMatch> {
    sort_merge_seed_matches_with_complexity(
        query_part,
        ref_part,
        query_offsets,
        ref_offsets,
        partition,
        seedp_bits,
        |_, _, _| true,
    )
}

/// Sort and emit `SeedMatch` values directly, allowing the caller to skip a
/// whole joined key block. The predicate receives all query entries for the
/// block, the decoded first query location, and the matching seed key. Passing
/// the whole block lets stage 0 preserve C++'s low-complexity marker bits on
/// every query occurrence of a rejected joined seed.
pub fn sort_merge_seed_matches_with_complexity<F>(
    query_part: &mut [SeedEntry],
    ref_part: &mut [SeedEntry],
    query_offsets: &[u32],
    ref_offsets: &[u32],
    partition: u32,
    seedp_bits: i32,
    mut keep_query_block: F,
) -> Vec<SeedMatch>
where
    F: FnMut(&[SeedEntry], (u32, u32), u32) -> bool,
{
    if query_part.is_empty() || ref_part.is_empty() {
        return Vec::new();
    }

    query_part.sort_unstable_by_key(|e| (e.key, e.loc));
    ref_part.sort_unstable_by_key(|e| (e.key, e.loc));

    let mut matches = Vec::new();
    let mut qi = 0usize;
    let mut ri = 0usize;
    while qi < query_part.len() && ri < ref_part.len() {
        let qk = query_part[qi].key;
        let rk = ref_part[ri].key;
        if qk < rk {
            qi += 1;
        } else if qk > rk {
            ri += 1;
        } else {
            let qi_start = qi;
            while qi < query_part.len() && query_part[qi].key == qk {
                qi += 1;
            }
            let ri_start = ri;
            while ri < ref_part.len() && ref_part[ri].key == rk {
                ri += 1;
            }
            if !keep_query_block(
                &query_part[qi_start..qi],
                decode_seq_pos(query_offsets, query_part[qi_start]),
                qk,
            ) {
                continue;
            }
            let seed = ((qk as PackedSeed) << seedp_bits) | partition as PackedSeed;
            matches.reserve((qi - qi_start) * (ri - ri_start));
            for q_entry in &query_part[qi_start..qi] {
                let (query_id, query_pos) = decode_seq_pos(query_offsets, *q_entry);
                for r_entry in &ref_part[ri_start..ri] {
                    let (ref_id, ref_pos) = decode_seq_pos(ref_offsets, *r_entry);
                    matches.push(SeedMatch {
                        query_id,
                        query_pos,
                        ref_id,
                        ref_pos,
                        seed,
                        shape_id: 0,
                    });
                }
            }
        }
    }
    matches
}

/// Sort-merge join on one partition.
///
/// Sort both sides by key, then walk through matching keys.
/// For each matching key, emit the cross product of query and ref locations.
pub fn sort_merge_join(
    query_part: &mut [SeedEntry],
    ref_part: &mut [SeedEntry],
    query_offsets: &[u32],
    ref_offsets: &[u32],
) -> JoinResult {
    if query_part.is_empty() || ref_part.is_empty() {
        return JoinResult {
            query_locs: Vec::new(),
            ref_locs: Vec::new(),
        };
    }

    // Sort both by key and C++ logical emission order. See `match_blocks`.
    query_part.sort_unstable_by_key(|e| (e.key, e.loc));
    ref_part.sort_unstable_by_key(|e| (e.key, e.loc));

    let mut query_locs = Vec::new();
    let mut ref_locs = Vec::new();

    let mut qi = 0usize;
    let mut ri = 0usize;

    while qi < query_part.len() && ri < ref_part.len() {
        let qk = query_part[qi].key;
        let rk = ref_part[ri].key;

        if qk < rk {
            qi += 1;
        } else if qk > rk {
            ri += 1;
        } else {
            // Keys match — find the extent of equal keys on both sides
            let qi_start = qi;
            while qi < query_part.len() && query_part[qi].key == qk {
                qi += 1;
            }
            let ri_start = ri;
            while ri < ref_part.len() && ref_part[ri].key == rk {
                ri += 1;
            }

            // Emit cross product
            for q in qi_start..qi {
                for r in ri_start..ri {
                    query_locs.push(decode_seq_pos(query_offsets, query_part[q]));
                    ref_locs.push(decode_seq_pos(ref_offsets, ref_part[r]));
                }
            }
        }
    }

    JoinResult {
        query_locs,
        ref_locs,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stable_radix_seed_sort_matches_logical_order() {
        let mut entries: Vec<SeedEntry> = (0..4096u32)
            .map(|loc| SeedEntry {
                key: loc.wrapping_mul(2_654_435_761) & 0x00ff_ffff,
                loc,
            })
            .collect();
        let mut expected = entries.clone();
        expected.sort_unstable_by_key(|entry| ((entry.key as u64) << 32) | entry.loc as u64);
        sort_seed_partition(&mut entries);
        assert!(entries
            .iter()
            .zip(expected)
            .all(|(actual, expected)| actual.key == expected.key && actual.loc == expected.loc));
    }

    #[test]
    fn test_seed_array_build() {
        let reduction = Reduction::default_reduction();
        let shape = Shape::from_code("111", &reduction);
        let seq: Vec<Letter> = (0..20).map(|i| (i % 20) as Letter).collect();
        let seqs: Vec<&[Letter]> = vec![&seq];

        let sa = SeedArray::build(&seqs, &shape, &reduction, 4);
        assert_eq!(sa.num_partitions(), 16);
        // Total entries should equal number of valid seed positions
        assert_eq!(sa.total_entries(), 18); // 20 - 3 + 1 = 18
    }

    #[test]
    fn test_seed_array_parallel_build_matches_serial_enumeration() {
        let reduction = Reduction::default_reduction();
        let shape = Shape::from_code("1111", &reduction);
        let seedp_bits = 4;
        let mask = seed::seedp_mask(seedp_bits);
        let seqs_owned: Vec<Vec<Letter>> = (0..96)
            .map(|sid| {
                (0..24)
                    .map(|pos| ((sid + pos * 7) % 20) as Letter)
                    .collect()
            })
            .collect();
        let seqs: Vec<&[Letter]> = seqs_owned.iter().map(Vec::as_slice).collect();

        let sa = SeedArray::build(&seqs, &shape, &reduction, seedp_bits as i32);

        let mut expected = Vec::new();
        for (seq_id, seq) in seqs.iter().enumerate() {
            for pos in 0..=seq.len() - shape.length as usize {
                let window = &seq[pos..pos + shape.length as usize];
                if let Some(packed) = shape.set_seed(window, &reduction) {
                    expected.push((
                        seed::seed_partition(packed, mask) as usize,
                        seed::seed_partition_offset(packed, seedp_bits as u64) as u32,
                        seq_id as u32,
                        pos as u32,
                    ));
                }
            }
        }
        expected.sort_unstable();

        let mut actual = Vec::new();
        for p in 0..sa.num_partitions() {
            for entry in sa.partition(p as SeedPartition) {
                let (seq_id, pos) = sa.seq_pos(*entry);
                actual.push((p, entry.key, seq_id, pos));
            }
        }
        actual.sort_unstable();

        assert_eq!(actual, expected);
    }

    #[test]
    fn production_shape_reduced_build_matches_direct_mask_semantics() {
        let reduction = Reduction::default_reduction();
        let shape = Shape::from_code("111101110111", &reduction);
        let seedp_bits = 10;
        let mask = seed::seedp_mask(seedp_bits);
        let mut seqs_owned: Vec<Vec<Letter>> = (0..48)
            .map(|sid| {
                (0..73)
                    .map(|pos| ((sid * 11 + pos * 7) % 20) as Letter)
                    .collect()
            })
            .collect();
        seqs_owned[3][17] = MASK_LETTER;
        seqs_owned[11][29] |= SEED_MASK;
        seqs_owned[31][42] = crate::basic::value::STOP_LETTER;
        let seqs: Vec<&[Letter]> = seqs_owned.iter().map(Vec::as_slice).collect();

        let array = SeedArray::build(&seqs, &shape, &reduction, seedp_bits);
        let mut expected = Vec::new();
        for (seq_id, seq) in seqs.iter().enumerate() {
            for pos in 0..=seq.len() - shape.length as usize {
                if let Some(packed) = shape.set_seed(&seq[pos..], &reduction) {
                    expected.push((
                        seed::seed_partition(packed, mask) as usize,
                        seed::seed_partition_offset(packed, seedp_bits as u64) as u32,
                        seq_id as u32,
                        pos as u32,
                    ));
                }
            }
        }
        expected.sort_unstable();

        let mut actual = Vec::new();
        for partition in 0..array.num_partitions() {
            for &entry in array.partition(partition as SeedPartition) {
                let (seq_id, pos) = array.seq_pos(entry);
                actual.push((partition, entry.key, seq_id, pos));
            }
        }
        actual.sort_unstable();
        assert_eq!(actual, expected);
    }

    #[test]
    fn sketch_build_matches_per_sequence_bottom_hash_selection() {
        let reduction = Reduction::default_reduction();
        let shape = Shape::from_code("1111", &reduction);
        let seedp_bits = 4;
        let mask = seed::seedp_mask(seedp_bits);
        let seqs_owned: Vec<Vec<Letter>> = vec![
            (0..28).map(|i| ((i * 3 + 1) % 20) as Letter).collect(),
            (0..31).map(|i| ((i * 7 + 2) % 20) as Letter).collect(),
            // This sequence is deliberately shorter than min_query_len.
            (0..9).map(|i| ((i * 11 + 4) % 20) as Letter).collect(),
        ];
        let seqs: Vec<&[Letter]> = seqs_owned.iter().map(Vec::as_slice).collect();

        let actual = SeedArray::build_sketch_with_min_query_len(
            &seqs, &shape, &reduction, seedp_bits, 5, 10,
        );

        let mut expected = Vec::new();
        for (seq_id, seq) in seqs.iter().take(2).enumerate() {
            let reduced = reduction.reduce_seq(seq);
            let mut iterator = SketchIterator::new(&reduced, &shape, 5, &reduction);
            while iterator.good() {
                let packed = iterator.get();
                expected.push((
                    seed::seed_partition(packed, mask) as usize,
                    seed::seed_partition_offset(packed, seedp_bits as u64) as u32,
                    seq_id as u32,
                    iterator.pos() as u32,
                ));
                iterator.increment();
            }
        }
        expected.sort_unstable();

        let mut observed = Vec::new();
        for partition in 0..actual.num_partitions() {
            for entry in actual.partition(partition as SeedPartition) {
                let (seq_id, pos) = actual.seq_pos(*entry);
                observed.push((partition, entry.key, seq_id, pos));
            }
        }
        observed.sort_unstable();

        assert_eq!(observed, expected);
        assert_eq!(observed.len(), 10);
        assert!(observed.iter().all(|entry| entry.2 < 2));
    }

    #[test]
    fn test_sort_merge_join() {
        // Create two small partitions with some matching keys
        let mut query = vec![
            SeedEntry { key: 5, loc: 10 },
            SeedEntry { key: 3, loc: 20 },
            SeedEntry { key: 5, loc: 130 },
        ];
        let mut refs = vec![
            SeedEntry { key: 5, loc: 100 },
            SeedEntry { key: 7, loc: 200 },
            SeedEntry { key: 3, loc: 1300 },
        ];

        let result = sort_merge_join(&mut query, &mut refs, &[0, 100], &[0, 1000]);
        // key=3: 1 query × 1 ref = 1 pair
        // key=5: 2 query × 1 ref = 2 pairs
        // key=7: no query match
        assert_eq!(result.query_locs.len(), 3);
        assert_eq!(result.ref_locs.len(), 3);
    }

    #[test]
    fn coarse_seq_offset_locator_matches_binary_search_with_empty_records() {
        let lengths = [0u32, 1, 2, 61, 0, 1, 63, 64, 65, 0, 129, 7];
        let mut offsets = Vec::with_capacity(lengths.len() + 1);
        offsets.push(0u32);
        for length in lengths {
            offsets.push(offsets.last().copied().unwrap() + length);
        }
        let locator = SeqOffsetLocator::new(&offsets);
        for loc in 0..*offsets.last().unwrap() {
            let entry = SeedEntry { key: 0, loc };
            assert_eq!(locator.decode(entry), decode_seq_pos(&offsets, entry));
        }
    }

    #[test]
    fn all_shape_worker_histogram_preserves_chunk_fill_order() {
        let reduction = Reduction::default_reduction();
        let shapes = [
            Shape::from_code("111", &reduction),
            Shape::from_code("1101", &reduction),
        ];
        let records = [
            (0..91).map(|i| (i * 7 % 20) as Letter).collect::<Vec<_>>(),
            (0..67)
                .map(|i| ((i * 11 + 3) % 20) as Letter)
                .collect::<Vec<_>>(),
            (0..103)
                .map(|i| ((i * 13 + 5) % 20) as Letter)
                .collect::<Vec<_>>(),
        ];
        let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let histograms =
            SeedArray::count_partitions_by_worker_all_shapes(&seqs, &shapes, &reduction, 4, 0);

        for (shape_id, shape) in shapes.iter().enumerate() {
            for (begin, end) in [(0, 8), (8, 16)] {
                let expected =
                    SeedArray::build_with_complexity_cut_and_min_query_len_partition_range(
                        &seqs, shape, &reduction, 4, 0.0, 0, begin, end,
                    );
                let actual = SeedArray::build_partition_range_from_worker_counts_reuse(
                    &seqs,
                    shape,
                    &reduction,
                    4,
                    0,
                    begin,
                    end,
                    &histograms[shape_id],
                    Vec::new(),
                );
                for partition in 0..16 {
                    let expected = expected
                        .partition(partition)
                        .iter()
                        .map(|entry| (entry.key, entry.loc))
                        .collect::<Vec<_>>();
                    let actual = actual
                        .partition(partition)
                        .iter()
                        .map(|entry| (entry.key, entry.loc))
                        .collect::<Vec<_>>();
                    assert_eq!(actual, expected, "shape={shape_id} partition={partition}");
                }
            }
        }
    }
}

#[cold]
#[inline(never)]
fn seed_count_mismatch() -> ! {
    panic!("seed array fill does not match its partition counts");
}
