use crate::basic::value::Letter;
use crate::stats::score_matrix::ScoreMatrix;

/// Result of a SIMD banded alignment.
#[derive(Debug, Clone, Default)]
pub struct SimdBandedResult {
    pub score: i32,
}

/// Banded gapped alignment score (`banded::banded_smith_waterman`).
///
/// This used to run an anti-diagonal `i32` vector recurrence with SSE4.1 on
/// x86_64. That kernel gathers cells across columns and measured slower
/// than the scalar recurrence at every level available here (Rosetta
/// SSE4.1: 66 vs 49 us for a 300 x 280 band of width 16; NEON with the
/// level-generic version: 66 vs 35 us), so every level uses the scalar
/// recurrence. Scores are identical.
pub fn simd_banded_score(
    query: &[Letter],
    subject: &[Letter],
    query_anchor: i32,
    subject_anchor: i32,
    band_width: i32,
    score_matrix: &ScoreMatrix,
) -> SimdBandedResult {
    let result = super::banded::banded_smith_waterman(
        query,
        subject,
        query_anchor,
        subject_anchor,
        band_width,
        score_matrix,
    );
    SimdBandedResult {
        score: result.score,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_test_matrix() -> ScoreMatrix {
        ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap()
    }

    #[test]
    fn test_simd_banded_self() {
        let sm = make_test_matrix();
        let query: Vec<Letter> = (0..20).map(|i| i as Letter).collect();
        let result = simd_banded_score(&query, &query, 10, 10, 5, &sm);
        assert!(result.score > 0);
    }

    #[test]
    fn test_simd_banded_matches_scalar() {
        let sm = make_test_matrix();
        let query: Vec<Letter> = (0..15).map(|i| (i % 20) as Letter).collect();
        let subject: Vec<Letter> = (0..15).map(|i| ((i + 2) % 20) as Letter).collect();

        let scalar = super::super::banded::banded_smith_waterman(&query, &subject, 7, 7, 5, &sm);
        let simd = simd_banded_score(&query, &subject, 7, 7, 5, &sm);

        assert_eq!(simd.score, scalar.score);
    }

    #[test]
    fn test_simd_banded_does_not_saturate_high_scores() {
        let sm = make_test_matrix();
        let query: Vec<Letter> = vec![17; 40];
        let scalar = super::super::banded::banded_smith_waterman(&query, &query, 20, 20, 5, &sm);
        let simd = simd_banded_score(&query, &query, 20, 20, 5, &sm);
        assert_eq!(simd.score, scalar.score);
        assert!(simd.score > i8::MAX as i32);
    }

    #[test]
    fn test_simd_banded_matches_scalar_across_offsets() {
        let sm = make_test_matrix();
        let query: Vec<Letter> = (0..37).map(|i| ((i * 7) % 20) as Letter).collect();
        let subject: Vec<Letter> = (0..31).map(|i| ((i * 5 + 3) % 20) as Letter).collect();
        for query_anchor in [0, 5, 13, 24, 36] {
            for subject_anchor in [0, 4, 11, 20, 30] {
                for band_width in [0, 1, 3, 8, 20] {
                    let scalar = super::super::banded::banded_smith_waterman(
                        &query,
                        &subject,
                        query_anchor,
                        subject_anchor,
                        band_width,
                        &sm,
                    );
                    let simd = simd_banded_score(
                        &query,
                        &subject,
                        query_anchor,
                        subject_anchor,
                        band_width,
                        &sm,
                    );
                    assert_eq!(
                        simd.score, scalar.score,
                        "anchor {query_anchor}/{subject_anchor} band {band_width}"
                    );
                }
            }
        }
    }
}
