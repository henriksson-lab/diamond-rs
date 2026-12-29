//! Stage-1 hamming filter for seed matches.
//!
//! Ports C++ `search/hamming/kernel.h:all_vs_all`: for each seed hit, count
//! exact-letter matches over a 48-position window (16 letters before the seed
//! through 31 after). If the count is at least `hamming_filter_id` the hit
//! survives. The high bit (soft-mask) is stripped before comparing — this
//! mirrors C++'s `letter_mask` on the fingerprint load path.
//!
//! In the C++ pipeline this filter eliminates roughly 90% of seed hits before
//! ungapped extension and is the primary mechanism that keeps DIAMOND's
//! default-mode output as selective as it is.
use crate::basic::value::{Letter, DELIMITER_LETTER, LETTER_MASK};
use crate::search::hamming::FingerPrint;
use crate::search::hamming_all_vs_all::{self, AlignedFingerprint48};
use crate::search::seed_match::SeedMatch;
use crate::util::simd::level::{self, SimdKernel, SimdLevel};
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::cell::RefCell;

/// 48-letter fingerprint window matching C++ `FingerPrint::load`:
/// 16 letters before the seed anchor and 32 letters from the anchor onward.
const FP_BEFORE: usize = 16;
const FP_AFTER: usize = 32;
const FP_LEN: usize = FP_BEFORE + FP_AFTER;

type CachedFingerprint = ((u32, u32), [Letter; FP_LEN]);

#[derive(Default)]
struct FingerprintScratch {
    query: Vec<CachedFingerprint>,
    target: Vec<CachedFingerprint>,
}

/// C++ stores fingerprints as a separate `vector<array<char, 48>>`. Keeping
/// locations out of this hot array gives the same 48-byte stride (rather than
/// 56 bytes for `(location, fingerprint)`) and the alignment of its loads.
#[derive(Default)]
struct StreamingFingerprintScratch {
    query: Vec<AlignedFingerprint48>,
    target: Vec<AlignedFingerprint48>,
    pass_masks: Vec<u64>,
    pass_words: Vec<u64>,
}

thread_local! {
    // C++ keeps `vq`/`vs` in each worker's WorkSet. Do the same here so the
    // many small seed partitions do not allocate two vectors apiece.
    static FINGERPRINT_SCRATCH: RefCell<FingerprintScratch> =
        RefCell::new(FingerprintScratch::default());
    static STREAMING_FINGERPRINT_SCRATCH: RefCell<StreamingFingerprintScratch> =
        RefCell::new(StreamingFingerprintScratch::default());
}

#[inline]
fn fingerprint_equal_count(query: &[Letter; FP_LEN], target: &[Letter; FP_LEN]) -> u32 {
    #[cfg(target_arch = "x86_64")]
    if let Some(count) = hamming_all_vs_all::equal_count_avx512bw(query, target) {
        return count;
    }
    hamming_all_vs_all::equal_count(query, target)
}

/// Count exact-letter matches over the 48-position window around (q_pos, r_pos).
///
/// C++ `FingerPrint::load` (`search/hamming/finger_print.h:55-93`) unconditionally
/// reads 48 bytes via SIMD from `q-16` and `t-16` regardless of sequence
/// boundaries. C++ `SequenceSet` places one delimiter between records rather
/// than filling the whole SIMD overread with delimiters, so positions outside
/// both logical records must not be treated as synthetic identities.
#[inline]
fn fingerprint_match(query: &[Letter], target: &[Letter], q_pos: usize, r_pos: usize) -> u32 {
    let mut count = 0u32;
    let qlen = query.len() as isize;
    let tlen = target.len() as isize;
    for i in 0..FP_LEN {
        let q_idx = q_pos as isize + i as isize - FP_BEFORE as isize;
        let r_idx = r_pos as isize + i as isize - FP_BEFORE as isize;
        let q_oor = q_idx < 0 || q_idx >= qlen;
        let r_oor = r_idx < 0 || r_idx >= tlen;
        if q_oor || r_oor {
            continue;
        }
        let q_letter = query[q_idx as usize] & LETTER_MASK;
        let r_letter = target[r_idx as usize] & LETTER_MASK;
        if q_letter == r_letter {
            count += 1;
        }
    }
    count
}

/// Apply the stage-1 hamming filter in parallel. Returns the surviving matches.
///
/// The predicate is evaluated into a one-byte-per-hit keep mask, then the
/// input allocation is compacted in place.  In particular, do not express
/// this as `par_iter().filter_map(...).collect()`: `SeedMatch` is 32 bytes and
/// that formulation keeps a second, survivor-sized match allocation alive
/// alongside the raw join output at the seed stage's memory high-water mark.
/// `Vec::retain` is stable, so shape/partition join emission order is kept.
pub fn apply_hamming_filter(
    mut matches: Vec<SeedMatch>,
    query_seqs: &[&[Letter]],
    ref_seqs: &[&[Letter]],
    hamming_filter_id: u32,
) -> Vec<SeedMatch> {
    let keep: Vec<u8> = matches
        .par_iter()
        .map(|m| {
            let q = query_seqs[m.query_id as usize];
            let t = ref_seqs[m.ref_id as usize];
            u8::from(
                fingerprint_match(q, t, m.query_pos as usize, m.ref_pos as usize)
                    >= hamming_filter_id,
            )
        })
        .collect();

    let mut i = 0usize;
    matches.retain(|_| {
        let retain = keep[i] != 0;
        i += 1;
        retain
    });
    matches
}

#[inline]
fn sequence_set_letter(seqs: &[&[Letter]], mut seq_id: usize, mut pos: isize) -> Letter {
    loop {
        let len = seqs[seq_id].len() as isize;
        if pos < 0 {
            if pos == -1 || seq_id == 0 {
                return DELIMITER_LETTER;
            }
            seq_id -= 1;
            pos += seqs[seq_id].len() as isize + 1;
        } else if pos >= len {
            if pos == len || seq_id + 1 == seqs.len() {
                return DELIMITER_LETTER;
            }
            pos -= len + 1;
            seq_id += 1;
        } else {
            return seqs[seq_id][pos as usize] & LETTER_MASK;
        }
    }
}

#[inline]
fn load_sequence_set_fingerprint(seqs: &[&[Letter]], seq_id: u32, pos: u32) -> [Letter; FP_LEN] {
    let seq = seqs[seq_id as usize];
    let center = pos as usize;
    if center >= FP_BEFORE && center + FP_AFTER <= seq.len() {
        // The production caller supplies the original, pre-motif sequence.
        // Consequently every interior window is contiguous and can follow
        // C++ `FingerPrint::load` directly without consulting a sparse motif
        // restoration table.
        return FingerPrint::from_seq_center(seq, center).r;
    }
    std::array::from_fn(|i| {
        sequence_set_letter(
            seqs,
            seq_id as usize,
            pos as isize + i as isize - FP_BEFORE as isize,
        )
    })
}

#[inline]
fn load_absolute_fingerprint(
    seqs: &crate::data::sequence_set::SequenceSet,
    loc: u32,
) -> [Letter; FP_LEN] {
    debug_assert!(loc as usize >= FP_BEFORE);
    // SequenceSet supplies 256 bytes of perimeter padding and one delimiter
    // between records, exactly as the pointer-based upstream loader expects.
    FingerPrint::from_seq_center(seqs.data_at(loc as u64 - FP_BEFORE as u64), FP_BEFORE).r
}

// Compatibility path for the materialized stage-1 helpers. Production blastp
// uses `visit_hamming_group` with original sequence backing and never enters
// this sparse-restoration path.
#[inline]
fn sequence_set_letter_restored(
    seqs: &[&[Letter]],
    restores: &[Vec<(usize, Letter)>],
    mut seq_id: usize,
    mut pos: isize,
) -> Letter {
    loop {
        let len = seqs[seq_id].len() as isize;
        if pos < 0 {
            if pos == -1 || seq_id == 0 {
                return DELIMITER_LETTER;
            }
            seq_id -= 1;
            pos += seqs[seq_id].len() as isize + 1;
        } else if pos >= len {
            if pos == len || seq_id + 1 == seqs.len() {
                return DELIMITER_LETTER;
            }
            pos -= len + 1;
            seq_id += 1;
        } else {
            let pos = pos as usize;
            return restores[seq_id]
                .binary_search_by_key(&pos, |&(p, _)| p)
                .map_or(seqs[seq_id][pos] & LETTER_MASK, |i| {
                    restores[seq_id][i].1 & LETTER_MASK
                });
        }
    }
}

#[inline]
fn load_sequence_set_fingerprint_restored(
    seqs: &[&[Letter]],
    restores: &[Vec<(usize, Letter)>],
    seq_id: u32,
    pos: u32,
) -> [Letter; FP_LEN] {
    let seq = seqs[seq_id as usize];
    let restore = &restores[seq_id as usize];
    let center = pos as usize;
    if center >= FP_BEFORE && center + FP_AFTER <= seq.len() {
        let begin = center - FP_BEFORE;
        let end = center + FP_AFTER;
        let first_restore = restore.partition_point(|&(restore_pos, _)| restore_pos < begin);
        if restore
            .get(first_restore)
            .is_none_or(|&(restore_pos, _)| restore_pos >= end)
        {
            return FingerPrint::from_seq_center(seq, center).r;
        }
    }
    std::array::from_fn(|i| {
        sequence_set_letter_restored(
            seqs,
            restores,
            seq_id as usize,
            pos as isize + i as isize - FP_BEFORE as isize,
        )
    })
}

/// Visit a joined seed group's passing q×r pairs without materializing that
/// cross product. Fingerprints are loaded once per location and reused, as in
/// C++ `all_vs_all`.
#[inline]
pub(crate) fn visit_hamming_group<F>(
    query_locs: &[(u32, u32)],
    target_locs: &[(u32, u32)],
    query_seqs: &[&[Letter]],
    ref_seqs: &[&[Letter]],
    hamming_filter_id: u32,
    visit: F,
) where
    F: FnMut((u32, u32), (u32, u32), usize),
{
    let mut scratch =
        STREAMING_FINGERPRINT_SCRATCH.with(|slot| std::mem::take(&mut *slot.borrow_mut()));
    scratch.query.clear();
    scratch.target.clear();
    scratch.query.extend(query_locs.iter().map(|&(id, pos)| {
        AlignedFingerprint48::new(load_sequence_set_fingerprint(query_seqs, id, pos))
    }));
    scratch.target.extend(target_locs.iter().map(|&(id, pos)| {
        AlignedFingerprint48::new(load_sequence_set_fingerprint(ref_seqs, id, pos))
    }));
    visit_loaded_hamming_group(
        query_locs,
        target_locs,
        &scratch.query,
        &scratch.target,
        &mut scratch.pass_masks,
        &mut scratch.pass_words,
        hamming_filter_id,
        visit,
    );
    STREAMING_FINGERPRINT_SCRATCH.with(|slot| *slot.borrow_mut() = scratch);
}

/// Pointer-relative production path matching upstream `FingerPrint::load`.
/// Locations stay absolute through the Hamming filter, so rejected seed
/// groups never pay to recover record ids and local offsets.
#[inline]
pub(crate) fn visit_hamming_group_absolute<F>(
    query_locs: &[u32],
    target_locs: &[u32],
    query_seqs: &crate::data::sequence_set::SequenceSet,
    ref_seqs: &crate::data::sequence_set::SequenceSet,
    hamming_filter_id: u32,
    visit: F,
) where
    F: FnMut(u32, u32, usize),
{
    let mut scratch =
        STREAMING_FINGERPRINT_SCRATCH.with(|slot| std::mem::take(&mut *slot.borrow_mut()));
    scratch.query.clear();
    scratch.target.clear();
    scratch.query.extend(
        query_locs
            .iter()
            .map(|&loc| AlignedFingerprint48::new(load_absolute_fingerprint(query_seqs, loc))),
    );
    scratch.target.extend(
        target_locs
            .iter()
            .map(|&loc| AlignedFingerprint48::new(load_absolute_fingerprint(ref_seqs, loc))),
    );
    visit_loaded_hamming_group(
        query_locs,
        target_locs,
        &scratch.query,
        &scratch.target,
        &mut scratch.pass_masks,
        &mut scratch.pass_words,
        hamming_filter_id,
        visit,
    );
    STREAMING_FINGERPRINT_SCRATCH.with(|slot| *slot.borrow_mut() = scratch);
}

#[inline]
fn visit_loaded_hamming_group<Q: Copy, R: Copy, F>(
    query_locs: &[Q],
    target_locs: &[R],
    query_fps: &[AlignedFingerprint48],
    target_fps: &[AlignedFingerprint48],
    pass_masks: &mut Vec<u64>,
    pass_words: &mut Vec<u64>,
    hamming_filter_id: u32,
    mut visit: F,
) where
    F: FnMut(Q, R, usize),
{
    // `basic/config.cpp` defaults `--tile-size` to 1024.  Preserve that
    // boundary and its query-major traversal: stage 2 must see all passing
    // targets for one query in the tile before advancing to the next query.
    const TILE_SIZE: usize = 1024;
    const MASK_WIDTH: usize = 64;
    for (query_loc_tile, query_fp_tile) in query_locs
        .chunks(TILE_SIZE)
        .zip(query_fps.chunks(TILE_SIZE))
    {
        for (target_tile_index, (target_loc_tile, target_fp_tile)) in target_locs
            .chunks(TILE_SIZE)
            .zip(target_fps.chunks(TILE_SIZE))
            .enumerate()
        {
            let words_per_query = target_fp_tile.len().div_ceil(MASK_WIDTH);
            pass_words.clear();
            pass_words.resize(query_fp_tile.len() * words_per_query, 0);
            pass_masks.clear();
            pass_masks.resize(query_fp_tile.len(), 0);
            for (target_word, target_fp_word) in target_fp_tile.chunks(MASK_WIDTH).enumerate() {
                hamming_all_vs_all::all_vs_all_pass_masks(
                    query_fp_tile,
                    target_fp_word,
                    hamming_filter_id,
                    pass_masks,
                );
                for (query_index, &mask) in pass_masks.iter().enumerate() {
                    pass_words[query_index * words_per_query + target_word] = mask;
                }
            }
            // C++ writes a 1024-target HitField, then consumes it query-major.
            for (query_index, &query_loc) in query_loc_tile.iter().enumerate() {
                for target_word in 0..words_per_query {
                    let mut targets = pass_words[query_index * words_per_query + target_word];
                    while targets != 0 {
                        let target_in_word = targets.trailing_zeros() as usize;
                        let target_index = target_word * MASK_WIDTH + target_in_word;
                        visit(
                            query_loc,
                            target_loc_tile[target_index],
                            target_tile_index * TILE_SIZE + target_index,
                        );
                        targets &= targets - 1;
                    }
                }
            }
        }
    }
}

/// Pass bits of rows `rows` of a seed group's strict upper triangle: word
/// `w` of row `i` (at `(i - rows.start) * words_per_row + w`) holds targets
/// `64 * w ..` and has bit `t` set iff `i < 64 * w + t` and the pair passes.
struct UpperTriangleRows<'a> {
    fps: &'a [AlignedFingerprint48],
    rows: std::ops::Range<usize>,
    threshold: u32,
    words: &'a mut [u64],
}

impl SimdKernel for UpperTriangleRows<'_> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        let words_per_row = self.fps.len().div_ceil(64);
        for (row, words) in self
            .rows
            .zip(self.words.chunks_exact_mut(words_per_row))
        {
            words.fill(0);
            let q = hamming_all_vs_all::load(level, &self.fps[row].bytes);
            for (j, target) in self.fps.iter().enumerate().skip(row + 1) {
                let t = hamming_all_vs_all::load(level, &target.bytes);
                if hamming_all_vs_all::equal_count_loaded(level, &q, &t) >= self.threshold {
                    words[j / 64] |= 1u64 << (j % 64);
                }
            }
        }
    }
}

/// Streaming form of upstream `stage1_self`: load the target seed group once
/// and visit only its strict upper triangle, row-major. This is a distinct
/// stage-1 kernel, not a filter applied to a full query/target cross product.
#[inline]
pub(crate) fn visit_hamming_self_group<F>(
    target_locs: &[(u32, u32)],
    target_seqs: &[&[Letter]],
    hamming_filter_id: u32,
    mut visit: F,
) where
    F: FnMut((u32, u32), (u32, u32), usize),
{
    // Rows are compared in blocks so the pass bits stay small for large
    // groups.
    const ROW_BLOCK: usize = 64;
    let mut scratch =
        STREAMING_FINGERPRINT_SCRATCH.with(|slot| std::mem::take(&mut *slot.borrow_mut()));
    scratch.target.clear();
    scratch.target.extend(target_locs.iter().map(|&(id, pos)| {
        AlignedFingerprint48::new(load_sequence_set_fingerprint(target_seqs, id, pos))
    }));
    let n = scratch.target.len();
    let words_per_row = n.div_ceil(64);
    let mut row_begin = 0;
    while row_begin + 1 < n {
        let rows = row_begin..(row_begin + ROW_BLOCK).min(n);
        scratch.pass_words.clear();
        scratch.pass_words.resize(rows.len() * words_per_row, 0);
        level::dispatch(UpperTriangleRows {
            fps: &scratch.target,
            rows: rows.clone(),
            threshold: hamming_filter_id,
            words: &mut scratch.pass_words,
        });
        for (i, words) in rows.clone().zip(scratch.pass_words.chunks_exact(words_per_row)) {
            for (w, &word) in words.iter().enumerate() {
                let mut bits = word;
                while bits != 0 {
                    let j = w * 64 + bits.trailing_zeros() as usize;
                    visit(target_locs[i], target_locs[j], j);
                    bits &= bits - 1;
                }
            }
        }
        row_begin = rows.end;
    }
    STREAMING_FINGERPRINT_SCRATCH.with(|slot| *slot.borrow_mut() = scratch);
}

pub(crate) fn retain_hamming_filter_sequence_set(
    matches: &mut Vec<SeedMatch>,
    query_seqs: &[&[Letter]],
    query_restores: &[Vec<(usize, Letter)>],
    ref_seqs: &[&[Letter]],
    ref_restores: &[Vec<(usize, Letter)>],
    hamming_filter_id: u32,
) {
    const TILE_SIZE: usize = 64;

    // `sort_merge_seed_matches*` emits one contiguous cross product for each
    // shared seed key, in q-major order. Mirror C++ `load_fps/all_vs_all`:
    // materialize every q/r fingerprint once per natural seed group and reuse
    // it for all comparisons. The two vectors retain capacity across groups,
    // so the hot path performs no per-hit allocation and its auxiliary RSS is
    // O(nq + nr), rather than O(nq * nr).
    let mut scratch = FINGERPRINT_SCRATCH.with(|slot| std::mem::take(&mut *slot.borrow_mut()));
    let FingerprintScratch {
        query: query_fps,
        target: target_fps,
    } = &mut scratch;
    let mut write = 0usize;
    let mut group_begin = 0usize;
    while group_begin < matches.len() {
        let seed = matches[group_begin].seed;
        let shape_id = matches[group_begin].shape_id;
        let mut group_end = group_begin + 1;
        while group_end < matches.len()
            && matches[group_end].seed == seed
            && matches[group_end].shape_id == shape_id
        {
            group_end += 1;
        }

        if group_end == group_begin + 1 {
            let m = matches[group_begin];
            let query_fp = load_sequence_set_fingerprint_restored(
                query_seqs,
                query_restores,
                m.query_id,
                m.query_pos,
            );
            let target_fp =
                load_sequence_set_fingerprint_restored(ref_seqs, ref_restores, m.ref_id, m.ref_pos);
            if fingerprint_equal_count(&query_fp, &target_fp) >= hamming_filter_id {
                matches[write] = m;
                write += 1;
            }
            group_begin = group_end;
            continue;
        }

        query_fps.clear();
        target_fps.clear();
        let first_query = (
            matches[group_begin].query_id,
            matches[group_begin].query_pos,
        );
        let mut last_query = None;
        for m in &matches[group_begin..group_end] {
            let query = (m.query_id, m.query_pos);
            if last_query != Some(query) {
                query_fps.push((
                    query,
                    load_sequence_set_fingerprint_restored(
                        query_seqs,
                        query_restores,
                        query.0,
                        query.1,
                    ),
                ));
                last_query = Some(query);
            }
            if query == first_query {
                let target = (m.ref_id, m.ref_pos);
                target_fps.push((
                    target,
                    load_sequence_set_fingerprint_restored(
                        ref_seqs,
                        ref_restores,
                        target.0,
                        target.1,
                    ),
                ));
            }
        }

        // The production join guarantees this rectangular q-major layout.
        // Check that invariant in debug builds without paying another full
        // cross-product walk in optimized production builds.
        debug_assert_eq!(
            query_fps.len().saturating_mul(target_fps.len()),
            group_end - group_begin
        );
        debug_assert!(query_fps.iter().enumerate().all(|(qi, (query, _))| {
            target_fps.iter().enumerate().all(|(ri, (target, _))| {
                let m = matches[group_begin + qi * target_fps.len() + ri];
                (m.query_id, m.query_pos) == *query && (m.ref_id, m.ref_pos) == *target
            })
        }));

        let mut read = group_begin;
        for (_, query_fp) in query_fps.iter() {
            // Tiling keeps the active target fingerprints in L1 while
            // retaining q-major order, hence stable survivor order.
            for target_tile in target_fps.chunks(TILE_SIZE) {
                for (_, target_fp) in target_tile {
                    let m = matches[read];
                    read += 1;
                    if fingerprint_equal_count(query_fp, target_fp) >= hamming_filter_id {
                        matches[write] = m;
                        write += 1;
                    }
                }
            }
        }
        group_begin = group_end;
    }
    matches.truncate(write);
    FINGERPRINT_SCRATCH.with(|slot| *slot.borrow_mut() = scratch);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simd_fingerprint_count_matches_scalar_for_all_bytes() {
        let mut query = [0; FP_LEN];
        let mut target = [0; FP_LEN];
        for shift in 0..64 {
            for i in 0..FP_LEN {
                query[i] = ((i * 17 + shift) & 31) as Letter;
                target[i] = ((i * 11 + shift * 3) & 31) as Letter;
                if (i + shift) % 7 == 0 {
                    target[i] = query[i];
                }
            }
            let expected = query.iter().zip(&target).filter(|(q, t)| q == t).count() as u32;
            assert_eq!(fingerprint_equal_count(&query, &target), expected);
        }
    }

    #[test]
    fn self_group_visits_the_upper_triangle_row_major() {
        // 150 locations: several 64-row blocks and 64-target words, with a
        // mix of passing and failing pairs.
        let records: Vec<Vec<Letter>> = (0..5)
            .map(|r| (0..120).map(|i| ((i * (r + 1) / 3 + r) % 20) as Letter).collect())
            .collect();
        let slices: Vec<&[Letter]> = records.iter().map(Vec::as_slice).collect();
        let locs: Vec<(u32, u32)> = (0..150)
            .map(|k| ((k % 5) as u32, (k * 7 % 120) as u32))
            .collect();
        for threshold in [0, 20, 30, FP_LEN as u32] {
            let mut expected = Vec::new();
            for i in 0..locs.len() {
                for j in i + 1..locs.len() {
                    let (q, t) = (locs[i], locs[j]);
                    let count = fingerprint_equal_count(
                        &load_sequence_set_fingerprint(&slices, q.0, q.1),
                        &load_sequence_set_fingerprint(&slices, t.0, t.1),
                    );
                    if count >= threshold {
                        expected.push((q, t, j));
                    }
                }
            }
            let mut actual = Vec::new();
            visit_hamming_self_group(&locs, &slices, threshold, |q, t, j| actual.push((q, t, j)));
            assert_eq!(actual, expected, "threshold {threshold}");
            assert!(threshold != 20 || (!actual.is_empty() && actual.len() < 150 * 149 / 2));
        }
    }

    #[test]
    fn identical_window_full_match() {
        let q: Vec<Letter> = (0..64).map(|i| (i % 20) as Letter).collect();
        let r = q.clone();
        // Anchor in the middle so the whole 48-letter window is in-range.
        assert_eq!(fingerprint_match(&q, &r, 32, 32), FP_LEN as u32);
    }

    #[test]
    fn streaming_group_matches_materialized_filter() {
        let query_a: Vec<Letter> = (0..96).map(|i| (i % 20) as Letter).collect();
        let query_b: Vec<Letter> = (0..96).map(|i| ((i + 3) % 20) as Letter).collect();
        let target_a = query_a.clone();
        let target_b: Vec<Letter> = (0..96).map(|i| ((i + 7) % 20) as Letter).collect();
        let queries: Vec<&[Letter]> = vec![&query_a, &query_b];
        let targets: Vec<&[Letter]> = vec![&target_a, &target_b];
        let query_locs = vec![(0, 32), (1, 40)];
        let target_locs = vec![(0, 32), (1, 40)];
        let mut expected = Vec::new();
        for &query in &query_locs {
            for &target in &target_locs {
                if fingerprint_match(
                    queries[query.0 as usize],
                    targets[target.0 as usize],
                    query.1 as usize,
                    target.1 as usize,
                ) >= 20
                {
                    expected.push((query, target));
                }
            }
        }
        let mut actual = Vec::new();
        visit_hamming_group(
            &query_locs,
            &target_locs,
            &queries,
            &targets,
            20,
            |query, target, _| actual.push((query, target)),
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn streaming_group_preserves_upstream_1024_tile_order() {
        let sequence = vec![1; 96];
        let queries: Vec<&[Letter]> = vec![&sequence, &sequence];
        let targets: Vec<&[Letter]> = vec![&sequence];
        let query_locs = vec![(0, 32), (1, 32)];
        let target_locs = vec![(0, 32); 1100];
        let mut actual = Vec::new();
        visit_hamming_group(
            &query_locs,
            &target_locs,
            &queries,
            &targets,
            FP_LEN as u32,
            |query, _, target_index| actual.push((query.0, target_index)),
        );

        let mut expected = Vec::new();
        for target_tile in [0..1024, 1024..1100] {
            for query in 0..2 {
                expected.extend(target_tile.clone().map(|target| (query, target)));
            }
        }
        assert_eq!(actual, expected);
    }

    #[test]
    fn absolute_backing_fingerprints_match_record_lookup_and_order() {
        let records = [
            (0..47).map(|i| (i % 20) as Letter).collect::<Vec<_>>(),
            (0..83)
                .map(|i| ((i * 7 + 3) % 20) as Letter)
                .collect::<Vec<_>>(),
        ];
        let slices = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let mut set = crate::data::sequence_set::SequenceSet::new();
        for record in &records {
            set.push(record);
        }
        set.finish_reserve();
        let locals = [(0u32, 0u32), (0, 31), (1, 0), (1, 41), (1, 82)];
        let absolute = locals
            .iter()
            .map(|&(id, pos)| set.position(id as usize, pos as usize) as u32)
            .collect::<Vec<_>>();
        let mut expected = Vec::new();
        visit_hamming_group(
            &locals,
            &locals,
            &slices,
            &slices,
            12,
            |query, target, index| expected.push((query, target, index)),
        );
        let mut actual = Vec::new();
        visit_hamming_group_absolute(
            &absolute,
            &absolute,
            &set,
            &set,
            12,
            |query, target, index| {
                let query = set.local_position(query as usize);
                let target = set.local_position(target as usize);
                actual.push((
                    (query.0 as u32, query.1 as u32),
                    (target.0 as u32, target.1 as u32),
                    index,
                ))
            },
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn boundary_positions_zero_pad() {
        let q: Vec<Letter> = (0..40).map(|i| (i % 20) as Letter).collect();
        let r = q.clone();
        // q_pos=0 means positions 0..32 are real and positions -16..0 are
        // outside both logical records. Only the 32 real positions count.
        let n = fingerprint_match(&q, &r, 0, 0);
        assert_eq!(n, FP_AFTER as u32);
    }

    #[test]
    fn one_sided_oor_does_not_match() {
        // q_pos=0, r_pos=32: for i=0..15, q_idx=-16..-1 (OOR) and r_idx=16..31
        // (in-range real letters). Padding-vs-real never matches. For i=16..47,
        // both sides are in-range but q[0..32] = i%20 and r[32..64] = (i+32)%20
        // — offset by 32 = 12 mod 20, so they never align letter-for-letter.
        // Total expected: 0.
        let q: Vec<Letter> = (0..40).map(|i| (i % 20) as Letter).collect();
        let r: Vec<Letter> = (0..80).map(|i| (i % 20) as Letter).collect();
        let n = fingerprint_match(&q, &r, 0, 32);
        assert_eq!(n, 0);
    }

    #[test]
    fn mismatching_window_returns_zero() {
        let q: Vec<Letter> = (0..64).map(|i| (i % 20) as Letter).collect();
        let r: Vec<Letter> = (0..64).map(|i| ((i + 1) % 20) as Letter).collect();
        assert_eq!(fingerprint_match(&q, &r, 32, 32), 0);
    }

    #[test]
    fn high_bit_is_stripped() {
        // soft-masked positions still count as matches when underlying letter agrees.
        let q: Vec<Letter> = (0..64).map(|i| (i % 20) as Letter).collect();
        let mut r = q.clone();
        for x in r.iter_mut() {
            *x |= 0x80u8 as Letter;
        }
        assert_eq!(fingerprint_match(&q, &r, 32, 32), FP_LEN as u32);
    }

    #[test]
    fn filter_compacts_in_place_and_preserves_order() {
        let query_match = vec![1; 64];
        let query_miss = vec![2; 64];
        let target = vec![1; 64];
        let query_seqs = vec![query_match.as_slice(), query_miss.as_slice()];
        let ref_seqs = vec![target.as_slice()];
        let matches = vec![
            SeedMatch {
                query_id: 0,
                query_pos: 24,
                ref_id: 0,
                ref_pos: 24,
                seed: 11,
                shape_id: 0,
            },
            SeedMatch {
                query_id: 1,
                query_pos: 24,
                ref_id: 0,
                ref_pos: 24,
                seed: 22,
                shape_id: 0,
            },
            SeedMatch {
                query_id: 0,
                query_pos: 25,
                ref_id: 0,
                ref_pos: 25,
                seed: 33,
                shape_id: 0,
            },
        ];
        let allocation = matches.as_ptr();

        let filtered = apply_hamming_filter(matches, &query_seqs, &ref_seqs, FP_LEN as u32);

        assert_eq!(filtered.as_ptr(), allocation);
        assert_eq!(
            filtered.iter().map(|m| m.seed).collect::<Vec<_>>(),
            [11, 33]
        );
    }

    #[test]
    fn sequence_set_lookup_matches_cpp_delimiters_and_restores() {
        let a = vec![1, 2, 3];
        let b = vec![4, 23, 6];
        let c = vec![7, 8, 9];
        let seqs = vec![a.as_slice(), b.as_slice(), c.as_slice()];
        let restores = vec![Vec::new(), vec![(1, 5)], Vec::new()];

        assert_eq!(
            sequence_set_letter_restored(&seqs, &restores, 1, -1),
            DELIMITER_LETTER
        );
        assert_eq!(sequence_set_letter_restored(&seqs, &restores, 1, -2), 3);
        assert_eq!(sequence_set_letter_restored(&seqs, &restores, 1, 1), 5);
        assert_eq!(sequence_set_letter(&seqs, 1, 1), 23);
        assert_eq!(
            sequence_set_letter_restored(&seqs, &restores, 1, 3),
            DELIMITER_LETTER
        );
        assert_eq!(sequence_set_letter_restored(&seqs, &restores, 1, 4), 7);
        assert_eq!(
            sequence_set_letter_restored(&seqs, &restores, 0, -2),
            DELIMITER_LETTER
        );
    }
}
