//! Partitioned seed storage translated from `data/seed_array.cpp` and
//! `data/seed_array.h`.

use crate::basic::packed_loc::PackedLoc;
use crate::basic::seed::{
    seed_partition, seed_partition_offset, seedp_mask, PackedSeed, SeedOffset,
};
use crate::data::block::Block;
use crate::data::enum_seeds::{enum_seeds_block, EnumSeedsCallback, EnumSeedsContext};
use crate::data::flags::{EnumCfg, NoFilter, PackedLocId, SeedEncoding};
use crate::data::seed_histogram::{partition_size, SeedPartitionRange, ShapeHistogram};
use crate::data::seed_set::{HashedSeedSet, SeedSet};
use crate::search::seed_complexity::SeedStats;
use crate::util::algo::{HashJoinRecord, HashJoinValue};

pub trait SeedLocation: Copy + Default + Eq + Send + Sync {
    fn make_seed_loc(pos: PackedLoc, block_id: u32) -> Self;
}

impl SeedLocation for PackedLoc {
    fn make_seed_loc(pos: PackedLoc, _block_id: u32) -> Self {
        pos
    }
}

impl SeedLocation for PackedLocId {
    fn make_seed_loc(pos: PackedLoc, block_id: u32) -> Self {
        PackedLocId::with_block_id(pos, block_id)
    }
}

#[repr(C, packed)]
#[derive(Clone, Copy, Eq)]
pub struct SeedArrayEntry<SeedLoc: SeedLocation> {
    pub key: SeedOffset,
    pub value: SeedLoc,
}

impl<SeedLoc: SeedLocation> SeedArrayEntry<SeedLoc> {
    pub fn new(key: SeedOffset, value: SeedLoc) -> Self {
        Self { key, value }
    }

    pub fn with_block_id(key: SeedOffset, pos: PackedLoc, block_id: u32) -> Self {
        Self {
            key,
            value: SeedLoc::make_seed_loc(pos, block_id),
        }
    }

    pub fn get_key(&self) -> u32 {
        self.key
    }
}

impl HashJoinValue for PackedLoc {
    fn write_ne_bytes(self, out: &mut Vec<u8>) {
        out.push(self.high);
        out.extend_from_slice(&self.low.to_ne_bytes());
    }
}

impl HashJoinValue for PackedLocId {
    fn write_ne_bytes(self, out: &mut Vec<u8>) {
        let pos = self.pos;
        pos.write_ne_bytes(out);
        let block_id = self.block_id;
        out.extend_from_slice(&block_id.to_ne_bytes());
    }
}

impl<SeedLoc> HashJoinRecord for SeedArrayEntry<SeedLoc>
where
    SeedLoc: SeedLocation + HashJoinValue,
{
    type Key = SeedOffset;
    type Value = SeedLoc;

    fn key(&self) -> Self::Key {
        self.key
    }

    fn value(&self) -> Self::Value {
        self.value
    }
}

impl<SeedLoc: SeedLocation> Default for SeedArrayEntry<SeedLoc> {
    fn default() -> Self {
        Self {
            key: 0,
            value: SeedLoc::default(),
        }
    }
}

impl<SeedLoc: SeedLocation> PartialEq for SeedArrayEntry<SeedLoc> {
    fn eq(&self, rhs: &Self) -> bool {
        let key = self.key;
        let value = self.value;
        let rhs_key = rhs.key;
        let rhs_value = rhs.value;
        key == rhs_key && value == rhs_value
    }
}

impl<SeedLoc: SeedLocation + std::fmt::Debug> std::fmt::Debug for SeedArrayEntry<SeedLoc> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let key = self.key;
        let value = self.value;
        f.debug_struct("SeedArrayEntry")
            .field("key", &key)
            .field("value", &value)
            .finish()
    }
}

impl<SeedLoc: SeedLocation> PartialOrd for SeedArrayEntry<SeedLoc> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<SeedLoc: SeedLocation> Ord for SeedArrayEntry<SeedLoc> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let key = self.key;
        let other_key = other.key;
        key.cmp(&other_key)
    }
}

#[derive(Debug, Clone)]
pub struct SeedArray<SeedLoc: SeedLocation> {
    key_bits: i32,
    data: Option<Vec<SeedArrayEntry<SeedLoc>>>,
    begin: Vec<i64>,
    entries: Vec<Vec<SeedArrayEntry<SeedLoc>>>,
    stats: SeedStats,
}

impl<SeedLoc: SeedLocation> SeedArray<SeedLoc> {
    pub fn alloc_buffer(
        hst: &crate::data::seed_histogram::SeedHistogram,
        index_chunks: i32,
    ) -> usize {
        std::mem::size_of::<SeedArrayEntry<SeedLoc>>() * hst.max_chunk_size(index_chunks)
    }

    pub fn from_histogram<Filter>(
        seqs: &mut Block,
        hst: &ShapeHistogram,
        range: &SeedPartitionRange,
        seedp_bits: i32,
        filter: &Filter,
        enum_cfg: &EnumCfg<'_>,
        ctx: &EnumSeedsContext<'_>,
    ) -> Result<Self, String>
    where
        Filter: crate::data::enum_seeds::EnumSeedsFilter,
    {
        if enum_cfg.shape_end - enum_cfg.shape_begin > 1 {
            return Err("SeedArray construction for >1 shape.".to_string());
        }
        let key_bits = seed_bits(enum_cfg.code, seedp_bits, ctx)?;
        let mut begin = Vec::with_capacity(range.size() as usize + 1);
        begin.push(0);
        for i in range.begin()..range.end() {
            let next = *begin.last().unwrap() + partition_size(hst, i as usize) as i64;
            begin.push(next);
        }

        let mut data = vec![SeedArrayEntry::default(); *begin.last().unwrap() as usize];
        let iterators = build_iterators(&begin, hst, range);
        let partition = enum_cfg
            .partition
            .ok_or_else(|| "EnumCfg::partition is required.".to_string())?;
        if partition.len() < 2 {
            return Err("EnumCfg::partition must contain at least two boundaries.".to_string());
        }
        if hst.len() != partition.len() - 1 {
            return Err(
                "Shape histogram row count must match sequence partition count.".to_string(),
            );
        }
        // Upstream writes each sequence partition directly into its disjoint
        // slice of the pre-sized seed-array buffer.  Keep that ownership
        // model here: the previous Rust adapter first accumulated a second
        // complete Vec-of-Vecs and then copied it into `data`, doubling the
        // live reference-seed footprint (about 21 MiB for the indexed-search
        // validation fixture).
        let data_ptr = data.as_mut_ptr();
        let mut callbacks: Vec<BuildCallback<SeedLoc>> = (0..partition.len() - 1)
            .map(|sequence_partition| {
                let ends = (range.begin()..range.end())
                    .enumerate()
                    .map(|(relative_partition, absolute_partition)| {
                        iterators[sequence_partition][relative_partition]
                            + hst[sequence_partition][absolute_partition as usize] as usize
                    })
                    .collect();
                BuildCallback::new(
                    *range,
                    seedp_bits,
                    data_ptr,
                    iterators[sequence_partition].clone(),
                    ends,
                )
            })
            .collect();
        let stats = enum_seeds_block(seqs, &mut callbacks, filter, enum_cfg, ctx)?;

        Ok(Self {
            key_bits,
            data: Some(data),
            begin,
            entries: Vec::new(),
            stats,
        })
    }

    pub fn one_pass<Filter>(
        seqs: &mut Block,
        range: &SeedPartitionRange,
        seedp_bits: i32,
        filter: &Filter,
        enum_cfg: &EnumCfg<'_>,
        ctx: &EnumSeedsContext<'_>,
        n_parts: u32,
    ) -> Result<Self, String>
    where
        Filter: crate::data::enum_seeds::EnumSeedsFilter,
    {
        if enum_cfg.shape_end - enum_cfg.shape_begin > 1 {
            return Err("SeedArray construction for >1 shape.".to_string());
        }
        let key_bits = seed_bits(enum_cfg.code, seedp_bits, ctx)?;
        let seq_partition = seqs.seqs().partition(n_parts.max(1), false, false);
        let cfg = EnumCfg {
            partition: Some(&seq_partition),
            shape_begin: enum_cfg.shape_begin,
            shape_end: enum_cfg.shape_end,
            code: enum_cfg.code,
            skip: enum_cfg.skip,
            filter_masked_seeds: enum_cfg.filter_masked_seeds,
            mask_seeds: enum_cfg.mask_seeds,
            seed_cut: enum_cfg.seed_cut,
            soft_masking: enum_cfg.soft_masking,
            minimizer_window: enum_cfg.minimizer_window,
            filter_low_complexity_seeds: enum_cfg.filter_low_complexity_seeds,
            mask_low_complexity_seeds: enum_cfg.mask_low_complexity_seeds,
            sketch_size: enum_cfg.sketch_size,
        };
        let mut callbacks: Vec<OnePassBuildCallback<SeedLoc>> = (0..seq_partition.len() - 1)
            .map(|_| OnePassBuildCallback::new(*range, seedp_bits))
            .collect();
        let stats = enum_seeds_block(seqs, &mut callbacks, filter, &cfg, ctx)?;

        let mut counts = vec![0usize; range.size() as usize];
        for cb in &callbacks {
            for i in 0..range.size() as usize {
                counts[i] += cb.it.out[i].len();
            }
        }

        let mut entries = Vec::with_capacity(range.size() as usize);
        for i in 0..range.size() as usize {
            let mut dst = Vec::with_capacity(counts[i]);
            for cb in &mut callbacks {
                dst.append(&mut cb.it.out[i]);
            }
            entries.push(dst);
        }

        Ok(Self {
            key_bits,
            data: None,
            begin: Vec::new(),
            entries,
            stats,
        })
    }

    pub fn begin(&self, i: usize) -> &[SeedArrayEntry<SeedLoc>] {
        if let Some(data) = &self.data {
            &data[self.begin[i] as usize..self.begin[i + 1] as usize]
        } else {
            &self.entries[i]
        }
    }

    pub fn begin_mut(&mut self, i: usize) -> &mut [SeedArrayEntry<SeedLoc>] {
        if let Some(data) = &mut self.data {
            &mut data[self.begin[i] as usize..self.begin[i + 1] as usize]
        } else {
            &mut self.entries[i]
        }
    }

    pub fn size_partition(&self, i: usize) -> usize {
        if self.data.is_some() {
            (self.begin[i + 1] - self.begin[i]) as usize
        } else {
            self.entries[i].len()
        }
    }

    pub fn size(&self) -> usize {
        if self.data.is_some() {
            *self.begin.last().unwrap_or(&0) as usize
        } else {
            self.entries.iter().map(Vec::len).sum()
        }
    }

    pub fn stats(&self) -> &SeedStats {
        &self.stats
    }

    /// Give up the entry storage: per relative partition, the shared buffer
    /// that holds it and its byte range. The join then overwrites each
    /// partition with its own output, as upstream's `hash_join` does.
    pub fn into_shared_partitions(
        self,
    ) -> Vec<(
        std::sync::Arc<crate::util::data_structures::SharedBytes>,
        usize,
        usize,
    )>
    where
        SeedLoc: 'static,
    {
        use crate::util::data_structures::SharedBytes;
        use std::sync::Arc;
        let entry = std::mem::size_of::<SeedArrayEntry<SeedLoc>>();
        if let Some(data) = self.data {
            // SAFETY: `SeedArrayEntry` is `repr(C, packed)` over packed
            // integer fields: no padding and every byte pattern is valid.
            let buf = Arc::new(unsafe { SharedBytes::from_pod_vec(data) });
            self.begin
                .windows(2)
                .map(|w| (buf.clone(), w[0] as usize * entry, (w[1] - w[0]) as usize * entry))
                .collect()
        } else {
            self.entries
                .into_iter()
                .map(|part| {
                    let len = part.len() * entry;
                    // SAFETY: as above.
                    (Arc::new(unsafe { SharedBytes::from_pod_vec(part) }), 0, len)
                })
                .collect()
        }
    }

    pub fn key_bits(&self) -> i32 {
        self.key_bits
    }
}

pub fn seed_bits(
    code: SeedEncoding,
    seedp_bits: i32,
    ctx: &EnumSeedsContext<'_>,
) -> Result<i32, String> {
    match code {
        SeedEncoding::Hashed => Ok((std::mem::size_of::<SeedOffset>() * 8) as i32),
        SeedEncoding::SpacedFactor => Ok((ctx.shapes.get(0).weight as f64
            * ctx.reduction.bit_size_exact())
        .ceil() as i32
            - seedp_bits),
        SeedEncoding::Contiguous => {
            Ok(ctx.shapes.get(0).length * ctx.reduction.bit_size() - seedp_bits)
        }
    }
}

fn build_iterators(
    begin: &[i64],
    hst: &ShapeHistogram,
    range: &SeedPartitionRange,
) -> Vec<Vec<usize>> {
    let mut iterators = vec![Vec::with_capacity(range.size() as usize); hst.len()];
    for i in 0..range.size() as usize {
        iterators[0].push(begin[i] as usize);
    }
    for i in 1..hst.len() {
        for j in range.begin()..range.end() {
            let d = (j - range.begin()) as usize;
            let prev = iterators[i - 1][d];
            iterators[i].push(prev + hst[i - 1][j as usize] as usize);
        }
    }
    iterators
}

const BUILD_BUFFER_SIZE: usize = 16;

struct BuildCallback<SeedLoc: SeedLocation> {
    seedp_mask: PackedSeed,
    seedp_bits: i32,
    range: SeedPartitionRange,
    data: *mut SeedArrayEntry<SeedLoc>,
    cursors: Vec<usize>,
    ends: Vec<usize>,
    buffers: Vec<[SeedArrayEntry<SeedLoc>; BUILD_BUFFER_SIZE]>,
    buffered: Vec<u8>,
}

// SAFETY: `data` is the only non-Send field. Every callback writes only
// inside its own histogram-derived cursor..end ranges of the SeedArray
// allocation (disjoint across sequence partitions; bounds asserted in
// `flush`), and the allocation outlives `enum_seeds_block`, which joins all
// workers before returning.
unsafe impl<SeedLoc: SeedLocation> Send for BuildCallback<SeedLoc> {}

impl<SeedLoc: SeedLocation> BuildCallback<SeedLoc> {
    fn new(
        range: SeedPartitionRange,
        seedp_bits: i32,
        data: *mut SeedArrayEntry<SeedLoc>,
        cursors: Vec<usize>,
        ends: Vec<usize>,
    ) -> Self {
        Self {
            seedp_mask: seedp_mask(seedp_bits),
            seedp_bits,
            range,
            data,
            cursors,
            ends,
            buffers: vec![[SeedArrayEntry::default(); BUILD_BUFFER_SIZE]; range.size() as usize],
            buffered: vec![0; range.size() as usize],
        }
    }

    #[inline(never)]
    fn flush(&mut self, relative_partition: usize) {
        let count = self.buffered[relative_partition] as usize;
        if count == 0 {
            return;
        }
        let cursor = self.cursors[relative_partition];
        assert!(
            cursor + count <= self.ends[relative_partition],
            "seed histogram undercount"
        );
        // SAFETY: `data` points into the fixed-size allocation owned by the
        // SeedArray constructor. Each callback receives non-overlapping
        // histogram-derived ranges, the destination bound is checked above,
        // and both source and destination hold initialized Copy entries.
        unsafe {
            std::ptr::copy_nonoverlapping(
                self.buffers[relative_partition].as_ptr(),
                self.data.add(cursor),
                count,
            );
        }
        self.cursors[relative_partition] = cursor + count;
        self.buffered[relative_partition] = 0;
    }
}

impl<SeedLoc: SeedLocation> EnumSeedsCallback for BuildCallback<SeedLoc> {
    fn call(&mut self, seed: u64, pos: usize, block_id: usize, _shape: i32) -> bool {
        let partition = seed_partition(seed, self.seedp_mask);
        if !self.range.contains(partition) {
            return true;
        }
        let relative_partition = (partition - self.range.begin()) as usize;
        let buffered = self.buffered[relative_partition] as usize;
        self.buffers[relative_partition][buffered] = SeedArrayEntry::with_block_id(
            seed_partition_offset(seed, self.seedp_bits as u64),
            PackedLoc::new(pos as u64),
            block_id as u32,
        );
        self.buffered[relative_partition] += 1;
        if buffered + 1 == BUILD_BUFFER_SIZE {
            self.flush(relative_partition);
        }
        true
    }

    fn finish(&mut self) {
        for relative_partition in 0..self.buffered.len() {
            self.flush(relative_partition);
        }
        assert_eq!(self.cursors, self.ends, "seed histogram overcount");
    }
}

struct OnePassBufferedWriter<SeedLoc: SeedLocation> {
    seedp_bits: i32,
    out: Vec<Vec<SeedArrayEntry<SeedLoc>>>,
    range: SeedPartitionRange,
}

impl<SeedLoc: SeedLocation> OnePassBufferedWriter<SeedLoc> {
    fn new(range: SeedPartitionRange, seedp_bits: i32) -> Self {
        Self {
            seedp_bits,
            out: vec![Vec::new(); range.size() as usize],
            range,
        }
    }

    // Upstream (seed_array.cpp:206-216) drops the block id here and stores
    // 0, so retained-id entries (`PackedLocId`: -g, --lin-combo with
    // --target-indexed) all name query 0 (UPSTREAM_BUGS.md DIAMOND-B122, IR-1). Store the
    // real id as the histogram builder does; `PackedLoc` ignores it.
    fn push(&mut self, key: PackedSeed, value: usize, block_id: usize) {
        let p = seed_partition(key, seedp_mask(self.seedp_bits));
        if self.range.contains(p) {
            let d = (p - self.range.begin()) as usize;
            self.out[d].push(SeedArrayEntry::with_block_id(
                seed_partition_offset(key, self.seedp_bits as u64),
                PackedLoc::new(value as u64),
                block_id as u32,
            ));
        }
    }
}

struct OnePassBuildCallback<SeedLoc: SeedLocation> {
    it: OnePassBufferedWriter<SeedLoc>,
}

impl<SeedLoc: SeedLocation> OnePassBuildCallback<SeedLoc> {
    fn new(range: SeedPartitionRange, seedp_bits: i32) -> Self {
        Self {
            it: OnePassBufferedWriter::new(range, seedp_bits),
        }
    }
}

impl<SeedLoc: SeedLocation> EnumSeedsCallback for OnePassBuildCallback<SeedLoc> {
    fn call(&mut self, seed: u64, pos: usize, block_id: usize, _shape: i32) -> bool {
        self.it.push(seed, pos, block_id);
        true
    }
}

impl crate::data::enum_seeds::EnumSeedsFilter for SeedSet {
    fn contains(&self, key: u64, shape_id: i32) -> bool {
        self.contains(key, shape_id as u64)
    }
}

impl crate::data::enum_seeds::EnumSeedsFilter for HashedSeedSet {
    fn contains(&self, key: u64, shape_id: i32) -> bool {
        self.contains(key, shape_id as u64)
    }
}

impl crate::data::enum_seeds::EnumSeedsFilter for &NoFilter {
    fn contains(&self, key: u64, shape_id: i32) -> bool {
        (*self).contains(key, shape_id as u64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::reduction::Reduction;
    use crate::basic::shape_config::ShapeConfig;
    use crate::basic::value::SequenceType;
    use crate::data::flags::NO_FILTER;
    use crate::data::seed_histogram::{SeedHistogram, SeedPartitionRange};
    use crate::masking::MaskingAlgo;

    fn enum_cfg<'a>(partition: Option<&'a Vec<u32>>, code: SeedEncoding) -> EnumCfg<'a> {
        EnumCfg {
            partition,
            shape_begin: 0,
            shape_end: 1,
            code,
            skip: None,
            filter_masked_seeds: false,
            mask_seeds: false,
            seed_cut: 0.0,
            soft_masking: MaskingAlgo::None,
            minimizer_window: 0,
            filter_low_complexity_seeds: false,
            mask_low_complexity_seeds: false,
            sketch_size: 0,
        }
    }

    fn block() -> Block {
        let mut block = Block::new();
        block
            .push_back(
                &[0, 1, 2, 3],
                Some("q0"),
                None,
                0,
                SequenceType::AminoAcid,
                0,
                false,
            )
            .unwrap();
        block
            .push_back(
                &[4, 5, 6],
                Some("q1"),
                None,
                1,
                SequenceType::AminoAcid,
                0,
                false,
            )
            .unwrap();
        block
    }

    #[test]
    fn test_seed_array_entry_layout_make_loc_and_order() {
        assert_eq!(
            std::mem::size_of::<SeedArrayEntry<PackedLoc>>(),
            std::mem::size_of::<SeedOffset>() + std::mem::size_of::<PackedLoc>()
        );
        assert_eq!(
            std::mem::size_of::<SeedArrayEntry<PackedLocId>>(),
            std::mem::size_of::<SeedOffset>() + std::mem::size_of::<PackedLocId>()
        );
        let a = SeedArrayEntry::<PackedLoc>::with_block_id(2, PackedLoc::new(10), 99);
        assert_eq!(a.get_key(), 2);
        assert_eq!(a.value.as_u64(), 10);
        let b = SeedArrayEntry::<PackedLocId>::with_block_id(1, PackedLoc::new(7), 42);
        let b_value = b.value;
        let b_block_id = b_value.block_id;
        assert_eq!(b_value.as_u64(), 7);
        assert_eq!(b_block_id, 42);
        assert!(b < SeedArrayEntry::<PackedLocId>::with_block_id(2, PackedLoc::new(0), 0));
    }

    #[test]
    fn test_seed_bits_matches_cpp_cases() {
        let reduction = Reduction::default_reduction();
        let shapes = ShapeConfig::from_codes(&["101".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        assert_eq!(seed_bits(SeedEncoding::Hashed, 4, &ctx).unwrap(), 32);
        assert_eq!(seed_bits(SeedEncoding::SpacedFactor, 1, &ctx).unwrap(), 6);
        assert_eq!(seed_bits(SeedEncoding::Contiguous, 1, &ctx).unwrap(), 11);
    }

    #[test]
    fn test_seed_array_one_pass_builds_partitioned_entries() {
        let reduction = Reduction::default_reduction();
        let shapes = ShapeConfig::from_codes(&["11".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        let mut block = block();
        let range = SeedPartitionRange::with_bounds(0, 4);
        let cfg = enum_cfg(None, SeedEncoding::SpacedFactor);
        let sa = SeedArray::<PackedLoc>::one_pass(&mut block, &range, 2, &NO_FILTER, &cfg, &ctx, 2)
            .unwrap();
        assert_eq!(sa.key_bits(), 5);
        assert_eq!(sa.size(), 5);
        let total: usize = (0..range.size() as usize)
            .map(|i| sa.size_partition(i))
            .sum();
        assert_eq!(total, sa.size());
        assert_eq!(sa.stats(), &SeedStats::default());
    }

    #[test]
    fn test_seed_array_from_histogram_flat_storage() {
        let reduction = Reduction::default_reduction();
        let shapes = ShapeConfig::from_codes(&["11".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        let mut block = block();
        let range = SeedPartitionRange::with_bounds(0, 4);
        let histogram_cfg = enum_cfg(None, SeedEncoding::SpacedFactor);
        let histogram = SeedHistogram::from_block(
            &mut block,
            false,
            &NO_FILTER,
            &histogram_cfg,
            2,
            2,
            &shapes,
            &reduction,
            0,
            1,
        )
        .unwrap();
        let partition = histogram.partition().clone();
        let cfg = enum_cfg(Some(&partition), SeedEncoding::SpacedFactor);
        let hst = histogram.get(0).clone();
        let sa = SeedArray::<PackedLocId>::from_histogram(
            &mut block, &hst, &range, 2, &NO_FILTER, &cfg, &ctx,
        )
        .unwrap();
        assert_eq!(sa.size(), 5);
        assert_eq!(sa.size_partition(0), 2);
        assert_eq!(sa.begin(0).len(), 2);
        assert!(sa.begin(0).iter().any(|e| e.value.block_id == 0));
        assert!(sa.begin(0).iter().any(|e| e.value.block_id == 1));
    }

    #[test]
    fn two_pass_uses_sequence_partition_rows_for_nonzero_shape() {
        let reduction = Reduction::default_reduction();
        let shapes =
            ShapeConfig::from_codes(&["11".to_string(), "101".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        let mut block = block();
        let histogram_cfg = enum_cfg(None, SeedEncoding::SpacedFactor);
        let histogram = SeedHistogram::from_block(
            &mut block,
            false,
            &NO_FILTER,
            &histogram_cfg,
            0,
            2,
            &shapes,
            &reduction,
            0,
            1,
        )
        .unwrap();
        let partition = histogram.partition().clone();
        let mut cfg = enum_cfg(Some(&partition), SeedEncoding::SpacedFactor);
        cfg.shape_begin = 1;
        cfg.shape_end = 2;
        let range = SeedPartitionRange::with_bounds(0, 1);
        let sa = SeedArray::<PackedLocId>::from_histogram(
            &mut block,
            histogram.get(1),
            &range,
            0,
            &NO_FILTER,
            &cfg,
            &ctx,
        )
        .unwrap();

        assert_eq!(sa.size(), 3);
        let block_ids: Vec<u32> = sa
            .begin(0)
            .iter()
            .map(|entry| entry.value.block_id)
            .collect();
        assert_eq!(block_ids, vec![0, 0, 1]);
    }

    #[test]
    fn two_pass_rejects_histogram_partition_mismatch() {
        let reduction = Reduction::default_reduction();
        let shapes = ShapeConfig::from_codes(&["11".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        let mut block = block();
        let partition = vec![0, 1, 2];
        let cfg = enum_cfg(Some(&partition), SeedEncoding::SpacedFactor);
        let mismatched_histogram = vec![vec![0; 4]];
        let err = SeedArray::<PackedLoc>::from_histogram(
            &mut block,
            &mismatched_histogram,
            &SeedPartitionRange::with_bounds(0, 4),
            2,
            &NO_FILTER,
            &cfg,
            &ctx,
        )
        .unwrap_err();
        assert_eq!(
            err,
            "Shape histogram row count must match sequence partition count."
        );
    }

    #[test]
    fn test_seed_array_rejects_multiple_shapes() {
        let reduction = Reduction::default_reduction();
        let shapes =
            ShapeConfig::from_codes(&["11".to_string(), "101".to_string()], 0, &reduction).unwrap();
        let ctx = EnumSeedsContext {
            shapes: &shapes,
            reduction: &reduction,
            min_query_len: 0,
            query_contexts: 1,
        };
        let mut block = block();
        let range = SeedPartitionRange::with_bounds(0, 4);
        let partition = vec![0, 2];
        let mut cfg = enum_cfg(Some(&partition), SeedEncoding::SpacedFactor);
        cfg.shape_end = 2;
        let err = SeedArray::<PackedLoc>::from_histogram(
            &mut block,
            &vec![vec![0; 4], vec![0; 4]],
            &range,
            2,
            &NO_FILTER,
            &cfg,
            &ctx,
        )
        .unwrap_err();
        assert_eq!(err, "SeedArray construction for >1 shape.");
    }
}
