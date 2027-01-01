//! Translation of `diamond/src/dp/ungapped_simd.{h,cpp}`.
//!
//! Each lane is a signed saturating i8 accumulator biased by `SCHAR_MIN`,
//! one subject per lane. The kernel is written once over
//! [`SimdLevel`]: 32 lanes with AVX2, 16 with SSE4.1 or NEON, and the
//! 16-lane scalar `Portable` level elsewhere (same arithmetic).

use crate::basic::value::{Letter, LETTER_MASK};
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I8_LANES};

const SCORE_BIAS: i8 = i8::MIN;

/// Number of subjects handled by one production stage-2 batch.
#[inline]
pub fn preferred_lane_count() -> usize {
    level::best_i8_lanes()
}

/// C++ `window_ungapped(...)`, returning an owned Rust result vector.
pub fn window_ungapped(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
) -> Vec<i32> {
    let mut out = vec![0; subjects.len()];
    window_ungapped_into(query, subjects, window, score_matrix, &mut out);
    out
}

/// Direct output-buffer form of C++ `window_ungapped(...)`.
pub fn window_ungapped_into(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
    out: &mut [i32],
) {
    validate_buffers(query, subjects, window, out);
    level::dispatch(WindowUngapped {
        query,
        subjects,
        window,
        score_matrix,
        out,
    });
}

/// C++ `ARCH_*::window_ungapped` for every level. Batches wider than the
/// level's lanes use the per-subject scalar recurrence (same results).
struct WindowUngapped<'a> {
    query: &'a [Letter],
    subjects: &'a [&'a [Letter]],
    window: usize,
    score_matrix: &'a ScoreMatrix,
    out: &'a mut [i32],
}

impl SimdKernel for WindowUngapped<'_> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        let WindowUngapped {
            query,
            subjects,
            window,
            score_matrix,
            out,
        } = self;
        let lanes = L::I8_LANES;
        if subjects.len() > lanes {
            for (score, subject) in out.iter_mut().zip(subjects) {
                *score = saturating_window_score(query, subject, window, score_matrix);
            }
            return;
        }
        let mut block = level.byte_block();
        let block = block.as_mut();
        let letter_mask = level.splat_i8(LETTER_MASK);
        let mut score = level.splat_i8(SCORE_BIAS);
        let mut best = score;
        let lane_offset = lanes - subjects.len();
        for block_begin in (0..window).step_by(lanes) {
            let block_len = (window - block_begin).min(lanes);
            // Upstream transposes a complete vector of every subject, also
            // for the final partial block (its SequenceSet is padded). Do the
            // same whenever the slices are long enough; otherwise gather the
            // remaining letters of the block lane by lane.
            if !level.transpose_i8(subjects, block_begin, block) {
                block[..lanes * lanes].fill(0);
                for position in 0..block_len {
                    let column = &mut block[position * lanes + lane_offset..][..subjects.len()];
                    for (dst, subject) in column.iter_mut().zip(subjects) {
                        *dst = subject[block_begin + position];
                    }
                }
            }
            let columns = block[..lanes * lanes].chunks_exact(lanes);
            for (column, &query_letter) in columns.zip(&query[block_begin..block_begin + block_len]) {
                let letters = level.and_i8(level.load_i8(column), letter_mask);
                let query_letter = (query_letter & LETTER_MASK) as usize;
                let row: &[i8; 32] = score_matrix.matrix8()[query_letter * 32..][..32]
                    .try_into()
                    .unwrap();
                score = level.adds_i8(score, level.lookup32_i8(row, letters));
                best = level.max_i8(best, score);
            }
        }

        let mut best_bytes = [SCORE_BIAS; MAX_I8_LANES];
        level.store_i8(&mut best_bytes, best);
        for (dst, &value) in out.iter_mut().zip(&best_bytes[lane_offset..lanes]) {
            *dst = i32::from(value) - i32::from(SCORE_BIAS);
        }
    }
}

/// C++ `window_ungapped_best(...)`.
///
/// Upstream's x86 (SSE4.1/AVX2) dispatch uses the scalar implementation for
/// batches smaller than four, avoiding SIMD saturation for those batches, and
/// the saturating lane implementation otherwise; both mask the seed bit
/// (`letter_mask`) of query and subject letters. The port follows these x86
/// semantics on every platform. Upstream's aarch64 build differs: it calls the
/// NEON kernel unconditionally after the scalar loop (ungapped_simd.cpp:68-85),
/// and its NEON `ScoreVector` does not strip the seed-mask bit of subject
/// letters (score_vector_int8.h:475-489), so seed-masked residues score 0.
/// That is an upstream bug (UPSTREAM_BUGS.md DIAMOND-B092, audit round 5, D5-1) and is not
/// replicated.
pub fn window_ungapped_best(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
) -> Vec<i32> {
    let mut out = vec![0; subjects.len()];
    window_ungapped_best_into(query, subjects, window, score_matrix, &mut out);
    out
}

/// Direct output-buffer form of C++ `window_ungapped_best(...)`.
pub fn window_ungapped_best_into(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
    out: &mut [i32],
) {
    validate_buffers(query, subjects, window, out);
    if subjects.len() < 4 {
        for (score, subject) in out.iter_mut().zip(subjects) {
            *score = super::ungapped::ungapped_window(query, subject, window, score_matrix);
        }
    } else {
        window_ungapped_into(query, subjects, window, score_matrix, out);
    }
}

/// The byte kernels (batches of 4 or more subjects) saturate at 255. Upstream
/// keeps the saturated value, so once the stage-2 cutoff is 255 or more such
/// a lane can never pass and whether a hit survives depends on how many
/// subjects share the seed (and, upstream, on the host ISA). In that regime
/// replace saturated scores with the exact scalar window score, which batches
/// of fewer than 4 subjects already use. Cutoffs below 255 (all built-in
/// matrices at default e-values) are untouched, keeping output identical.
pub fn rescore_saturated(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
    cutoff: i32,
    scores: &mut [i32],
) {
    if cutoff < SATURATED_SCORE || subjects.len() < 4 {
        return;
    }
    for (score, subject) in scores.iter_mut().zip(subjects) {
        if *score == SATURATED_SCORE {
            *score = super::ungapped::ungapped_window(query, subject, window, score_matrix);
        }
    }
}

const SATURATED_SCORE: i32 = u8::MAX as i32;

/// [`window_ungapped_best_into`] at a level the caller selected once (the
/// blastp stage-2 worker on x86), skipping the per-call dispatch.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[inline]
pub(crate) fn window_ungapped_best_into_level<L: SimdLevel>(
    level: L,
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
    out: &mut [i32],
) {
    // The kernel is bounds-checked; keep the full validation out of the
    // per-batch hot path.
    debug_assert!(query.len() >= window);
    debug_assert!(subjects.iter().all(|subject| subject.len() >= window));
    debug_assert!(out.len() >= subjects.len());
    if subjects.len() < 4 {
        for (score, subject) in out.iter_mut().zip(subjects) {
            *score = super::ungapped::ungapped_window(query, subject, window, score_matrix);
        }
    } else {
        level.vectorize(WindowUngapped {
            query,
            subjects,
            window,
            score_matrix,
            out,
        });
    }
}

/// Backwards-compatible name used by existing Rust stage-2 callers.
pub fn window_ungapped_multi(
    query: &[Letter],
    subjects: &[&[Letter]],
    window: usize,
    score_matrix: &ScoreMatrix,
) -> Vec<i32> {
    window_ungapped_best(query, subjects, window, score_matrix)
}

fn validate_buffers(query: &[Letter], subjects: &[&[Letter]], window: usize, out: &[i32]) {
    assert!(
        query.len() >= window,
        "query is shorter than ungapped window"
    );
    assert!(
        subjects.iter().all(|subject| subject.len() >= window),
        "subject is shorter than ungapped window"
    );
    assert!(
        out.len() >= subjects.len(),
        "output is shorter than subject count"
    );
}

fn saturating_window_score(
    query: &[Letter],
    subject: &[Letter],
    window: usize,
    score_matrix: &ScoreMatrix,
) -> i32 {
    let mut score = SCORE_BIAS;
    let mut best = SCORE_BIAS;
    for position in 0..window {
        let query_letter = query[position] & LETTER_MASK;
        let subject_letter = subject[position] & LETTER_MASK;
        let match_score =
            score_matrix.matrix8()[(query_letter as usize) * 32 + subject_letter as usize];
        score = score.saturating_add(match_score);
        best = best.max(score);
    }
    i32::from(best) - i32::from(SCORE_BIAS)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix() -> ScoreMatrix {
        ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap()
    }

    fn scalar_shifted_reference(
        query: &[Letter],
        subject: &[Letter],
        window: usize,
        score_matrix: &ScoreMatrix,
    ) -> i32 {
        let mut running = 0i32;
        let mut best = 0i32;
        for position in 0..window {
            running += score_matrix.score(query[position], subject[position]);
            running = running.clamp(0, 255);
            best = best.max(running);
        }
        best
    }

    #[test]
    fn lane_semantics_match_shifted_saturating_reference() {
        let score_matrix = matrix();
        let query: Vec<Letter> = (0..96).map(|index| (index % 20) as Letter).collect();
        let subject_data: Vec<Vec<Letter>> = (0..9)
            .map(|shift| {
                (0..96)
                    .map(|index| ((index + shift) % 20) as Letter)
                    .collect()
            })
            .collect();
        let subjects: Vec<&[Letter]> = subject_data.iter().map(Vec::as_slice).collect();
        let scores = window_ungapped(&query, &subjects, 96, &score_matrix);
        let expected: Vec<_> = subjects
            .iter()
            .map(|subject| scalar_shifted_reference(&query, subject, 96, &score_matrix))
            .collect();
        assert_eq!(scores, expected);
    }

    #[test]
    fn signed_saturation_resets_negative_runs_and_caps_at_255() {
        let score_matrix = matrix();
        let positive = vec![17; 80];
        let negative = vec![13; 80];
        assert_eq!(
            window_ungapped(&positive, &[&positive], 80, &score_matrix),
            vec![255]
        );

        let mut query = negative.clone();
        let subject = positive.clone();
        query[40..].fill(17);
        assert_eq!(
            window_ungapped(&query, &[&subject], 80, &score_matrix)[0],
            scalar_shifted_reference(&query, &subject, 80, &score_matrix)
        );
    }

    #[test]
    fn best_uses_unbounded_scalar_below_four_and_saturating_lanes_otherwise() {
        let score_matrix = matrix();
        let sequence = vec![17; 80];
        let three = [&sequence[..], &sequence[..], &sequence[..]];
        let scalar =
            super::super::ungapped::ungapped_window(&sequence, &sequence, 80, &score_matrix);
        assert!(scalar > 255);
        assert_eq!(
            window_ungapped_best(&sequence, &three, 80, &score_matrix),
            vec![scalar; 3]
        );

        let four = [&sequence[..], &sequence[..], &sequence[..], &sequence[..]];
        assert_eq!(
            window_ungapped_best(&sequence, &four, 80, &score_matrix),
            vec![255; 4]
        );
    }

    #[test]
    fn masked_letters_score_identically_to_unmasked_letters() {
        let score_matrix = matrix();
        let query = vec![5; 32];
        let subject = vec![5; 32];
        let masked_query = vec![5 | i8::MIN; 32];
        let masked_subject = vec![5 | i8::MIN; 32];
        assert_eq!(
            window_ungapped(&query, &[&subject], 32, &score_matrix),
            window_ungapped(&masked_query, &[&masked_subject], 32, &score_matrix)
        );
    }

    #[test]
    fn output_buffer_writes_only_subject_count_and_empty_window_is_zero() {
        let score_matrix = matrix();
        let sequence = vec![1; 4];
        let mut output = [91, 92, 93];
        window_ungapped_into(
            &sequence,
            &[&sequence, &sequence],
            0,
            &score_matrix,
            &mut output,
        );
        assert_eq!(output, [0, 0, 93]);
    }

    /// Every batch size of `level`, with seed-masked letters, the stop
    /// letter (24) and exact-length and padded subjects, against the
    /// per-subject scalar recurrence.
    fn check_level<L: SimdLevel>(level: L, score_matrix: &ScoreMatrix) {
        let lanes = L::I8_LANES;
        let query: Vec<Letter> = (0..113)
            .map(|i| ((i * 17 + 3) % 25) as Letter | if i % 7 == 0 { i8::MIN } else { 0 })
            .collect();
        let subject_data: Vec<Vec<Letter>> = (0..lanes)
            .map(|lane| {
                (0..113 + 40)
                    .map(|i| {
                        ((i * 11 + lane * 7 + 5) % 25) as Letter
                            | if (i + lane) % 9 == 0 { i8::MIN } else { 0 }
                    })
                    .collect()
            })
            .collect();
        for window in [113, 48, 7, 0] {
            for count in 1..=lanes {
                for padding in [0, 40] {
                    let subjects: Vec<&[Letter]> = subject_data[..count]
                        .iter()
                        .map(|subject| &subject[..window + padding])
                        .collect();
                    let expected: Vec<_> = subjects
                        .iter()
                        .map(|subject| saturating_window_score(&query, subject, window, score_matrix))
                        .collect();
                    let mut actual = vec![-1; count];
                    level.vectorize(WindowUngapped {
                        query: &query,
                        subjects: &subjects,
                        window,
                        score_matrix,
                        out: &mut actual,
                    });
                    assert_eq!(
                        actual, expected,
                        "{lanes} lanes, window {window}, batch {count}, padding {padding}"
                    );
                }
            }
        }
    }

    #[test]
    fn every_level_matches_scalar_for_all_batch_sizes_and_masked_letters() {
        // A stop-match score exercises the stop letter's table entry.
        for score_matrix in [matrix(), ScoreMatrix::new("blosum62", 11, 1, 0, 5, 0).unwrap()] {
            // The scalar level at both widths (32 lanes is the AVX2 layout).
            check_level(level::Portable::<16>, &score_matrix);
            check_level(level::Portable::<32>, &score_matrix);
            #[cfg(target_arch = "aarch64")]
            if let Some(neon) = level::Neon::detect() {
                check_level(neon, &score_matrix);
            }
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                if let Some(sse41) = level::Sse41::detect() {
                    check_level(sse41, &score_matrix);
                }
                if let Some(avx2) = level::Avx2::detect() {
                    check_level(avx2, &score_matrix);
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "subject is shorter than ungapped window")]
    fn rejects_short_subject_instead_of_reading_out_of_bounds() {
        let score_matrix = matrix();
        window_ungapped(&[1; 4], &[&[1; 3]], 4, &score_matrix);
    }
}
