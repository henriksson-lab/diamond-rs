//! Tantan repeat masking — faithful port of C++ DIAMOND's tantan implementation.
//!
//! Based on tantan by Martin C. Frith:
//! "A new repeat-masking method enables specific detection of homologous sequences"
//! MC Frith, Nucleic Acids Research 2011 39(4):e23.
//!
//! Uses a 50-position window HMM with forward-backward algorithm to compute
//! per-position posterior probability of being in a repeat state.

#[cfg(test)]
use crate::basic::value::DELIMITER_LETTER;
use crate::basic::value::{Letter, AMINO_ACID_COUNT, LETTER_MASK, MASK_LETTER, SEED_MASK, TRUE_AA};
use crate::masking::Ranges;
use crate::masking::tantan_simd::{self, WINDOW};
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel};
use std::cell::RefCell;

/// Default tantan parameters matching C++ DIAMOND.
const P_REPEAT: f32 = 0.005;
const P_REPEAT_END: f32 = 0.05;
const REPEAT_GROWTH: f32 = 1.0 / 0.9;
const DEFAULT_MIN_MASK_PROB: f32 = 0.9;
const EMISSION_ROWS: usize = AMINO_ACID_COUNT;

#[derive(Default)]
struct TantanScratch {
    emission: [Vec<f32>; EMISSION_ROWS],
    forward_background: Vec<f32>,
    scale: Vec<f32>,
}

thread_local! {
    /// Match the upstream implementation's thread-local work buffers. Tantan
    /// runs once per sequence, so allocating 32 emission matrices for every
    /// record otherwise creates substantial allocator traffic under Rayon.
    static TANTAN_SCRATCH: RefCell<TantanScratch> = RefCell::new(TantanScratch::default());
}

fn compute_lambda_flat(scores: &[i8], stride: usize, n: usize) -> f64 {
    let mut calculator = crate::tantan::LambdaCalculator::new();
    calculator.calculate_flat_i8(scores, stride, n);
    calculator.lambda()
}

/// Pre-computed tantan masking state. Compute once, reuse for all sequences.
#[derive(Debug, PartialEq)]
pub struct TantanMasker {
    /// Likelihood ratio matrix: lr[i][j] = exp(lambda * score(i,j))
    lr_matrix: Vec<Vec<f32>>,
    min_mask_prob: f32,
}

impl TantanMasker {
    /// Create a masker from a standard matrix (typically BLOSUM62).
    pub fn new(sm: &crate::stats::standard_matrix::StandardMatrix, min_mask_prob: f32) -> Self {
        // Lambda is computed on the 20x20 standard-AA submatrix to match C++'s
        // LambdaCalculator (masking.cpp:Masking ctor uses int_matrix[20][20]).
        let n = TRUE_AA as usize;
        let aa_count = AMINO_ACID_COUNT;
        let lambda = compute_lambda_flat(&sm.scores, aa_count, n);
        // Likelihood ratio matrix covers the full 26-letter alphabet (incl.
        // B, J, Z, X, *, _). C++ Masking::Masking populates
        // `likelihoodRatioMatrixf_[i][j]` for `i,j < value_traits.alphabet_size`
        // (= 26 for amino acid). If we only fill the 20x20 sub-block, X-letter
        // positions emit 0 while C++ emits exp(lambda*score(aa,X)) ≈ 0.7 —
        // flipping mask decisions at the p_mask boundary.
        let mut lr_matrix = vec![vec![0.0f32; aa_count]; aa_count];
        for i in 0..aa_count {
            for j in 0..aa_count {
                lr_matrix[i][j] = (lambda * sm.scores[i * aa_count + j] as f64).exp() as f32;
            }
        }
        TantanMasker {
            lr_matrix,
            min_mask_prob,
        }
    }

    /// Create a masker from the active scoring matrix.
    ///
    /// Matches C++ `Masking::Masking(const ScoreMatrix&)`, which constructs
    /// tantan likelihood ratios from the current matrix rather than always
    /// using BLOSUM62.
    pub fn from_score_matrix(score_matrix: &ScoreMatrix, min_mask_prob: f32) -> Self {
        let n = TRUE_AA as usize;
        let aa_count = AMINO_ACID_COUNT;
        let mut scores = vec![0i8; aa_count * aa_count];
        for i in 0..aa_count {
            for j in 0..aa_count {
                scores[i * aa_count + j] = score_matrix.score(i as Letter, j as Letter) as i8;
            }
        }
        let mut lambda = compute_lambda_flat(&scores, aa_count, n);
        if !(lambda > 0.0) {
            // The source LambdaCalculator reports failure as lambda = -1 (e.g.
            // for PAM250) and tantan then masks nearly every residue, so no
            // hits are found. Use the matrix's Karlin lambda instead.
            lambda = score_matrix
                .ungapped_lambda()
                .unwrap_or_else(|| score_matrix.lambda());
        }
        let mut lr_matrix = vec![vec![0.0f32; aa_count]; aa_count];
        for i in 0..aa_count {
            for j in 0..aa_count {
                let score = score_matrix.score(i as Letter, j as Letter);
                lr_matrix[i][j] = (lambda * score as f64).exp() as f32;
            }
        }
        TantanMasker {
            lr_matrix,
            min_mask_prob,
        }
    }

    /// Mask a sequence using the pre-computed likelihood ratio matrix.
    pub fn mask(&self, seq: &mut [Letter]) {
        self.mask_bit(seq);
    }

    /// C++ `Masking::operator()` path without a masking table.
    pub fn mask_hard(&self, seq: &mut [Letter]) -> Ranges {
        mask(
            seq,
            &self.lr_matrix,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            self.min_mask_prob,
            1,
        )
    }

    /// C++ `Masking::operator()` path with a masking table.
    pub fn mask_ranges(&self, seq: &mut [Letter]) -> Ranges {
        mask(
            seq,
            &self.lr_matrix,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            self.min_mask_prob,
            0,
        )
    }

    /// C++ `Masking::mask_bit` path.
    pub fn mask_bit(&self, seq: &mut [Letter]) {
        mask(
            seq,
            &self.lr_matrix,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            self.min_mask_prob,
            2,
        );
    }
}

/// Thread-local cached masker for the default BLOSUM62 case.
fn default_masker() -> &'static TantanMasker {
    use std::sync::OnceLock;
    static MASKER: OnceLock<TantanMasker> = OnceLock::new();
    MASKER
        .get_or_init(|| TantanMasker::new(&crate::stats::matrices::BLOSUM62, DEFAULT_MIN_MASK_PROB))
}

/// Apply tantan masking to a sequence using default BLOSUM62 parameters.
pub fn mask_tantan(seq: &mut [Letter]) {
    default_masker().mask(seq);
}

/// Apply tantan masking using the active score matrix.
pub fn mask_tantan_with_score_matrix(seq: &mut [Letter], score_matrix: &ScoreMatrix) {
    TantanMasker::from_score_matrix(score_matrix, DEFAULT_MIN_MASK_PROB).mask(seq);
}

/// Run the tantan forward-backward masker.
///
/// This is the direct translation of C++ `Util::tantan::mask`. `mask_mode` has
/// the same values as the original: 0 records ranges without changing the
/// sequence, 1 replaces residues with `MASK_LETTER`, and 2 sets `SEED_MASK`.
pub fn mask(
    seq: &mut [Letter],
    likelihood_ratio_matrix: &[Vec<f32>],
    p_repeat: f32,
    p_repeat_end: f32,
    repeat_growth: f32,
    p_mask: f32,
    mask_mode: i32,
) -> Ranges {
    mask_with(
        seq,
        likelihood_ratio_matrix,
        p_repeat,
        p_repeat_end,
        repeat_growth,
        p_mask,
        mask_mode,
        |passes| level::dispatch(passes),
    )
}

/// [`mask`] with the passes run by `run_passes` (tests run them at each
/// SIMD level).
#[allow(clippy::too_many_arguments)]
fn mask_with(
    seq: &mut [Letter],
    likelihood_ratio_matrix: &[Vec<f32>],
    p_repeat: f32,
    p_repeat_end: f32,
    repeat_growth: f32,
    p_mask: f32,
    mask_mode: i32,
    run_passes: impl FnOnce(Passes<'_>) -> Ranges,
) -> Ranges {
    let len = seq.len();
    if len == 0 {
        return Ranges::new();
    }

    TANTAN_SCRATCH.with(|scratch| {
        let mut scratch = scratch.borrow_mut();
        let TantanScratch {
            emission,
            forward_background: pb,
            scale,
        } = &mut *scratch;

        let alphabet_size = AMINO_ACID_COUNT;

        // Tantan HMM parameters
        let b2b = 1.0f32 - p_repeat;
        let f2f = 1.0f32 - p_repeat_end;
        // C++ calls the floating-point overload `std::pow(float, float)` here.
        let b2f0 = p_repeat * (1.0 - repeat_growth) / (1.0 - repeat_growth.powf(WINDOW as f32));

        // Repeat-state entry distribution (geometric decay over window positions)
        let mut d = [0.0f32; WINDOW];
        d[WINDOW - 1] = b2f0;
        for i in (0..WINDOW - 1).rev() {
            d[i] = d[i + 1] * repeat_growth;
        }

        // Pre-compute emission vectors matching C++ tantan.cpp:152-164. C++ fills an
        // `e[aa]` row for every aa in 0..AMINO_ACID_COUNT (=26), and writes
        // `L[letter_mask(seq[j])]` without bounds-checking idx — meaning ambiguous
        // letters (B/J/Z/X/*/_, ids 20..25) DO contribute non-zero emissions via the
        // populated 26x26 lr_matrix block. Only DELIMITER (31) and similarly-stripped
        // values read past the 26-column initialized region (C++ UB, typically zero).
        // Normal protein records contain only the 26-letter alphabet after
        // stripping the mask bit. Validate that invariant once, then mirror
        // upstream's raw-pointer transpose without two bounds checks in each
        // of the 26 * len cells. Keep a safe zero-filling fallback for the
        // public low-level API's malformed/custom inputs.
        let all_letters_valid = seq
            .iter()
            .all(|&letter| ((letter & LETTER_MASK) as usize) < alphabet_size);
        let direct_emissions = likelihood_ratio_matrix.len() >= alphabet_size
            && likelihood_ratio_matrix[..alphabet_size]
                .iter()
                .all(|row| row.len() >= alphabet_size)
            && all_letters_valid;
        for aa in 0..alphabet_size {
            let ev = &mut emission[aa];
            ev.resize(len + WINDOW, 0.0);
            if direct_emissions {
                // SAFETY: the one-time checks above prove every source row and
                // stripped sequence letter is in bounds; resize established
                // len + WINDOW initialized destination elements.
                unsafe {
                    let source = likelihood_ratio_matrix.get_unchecked(aa).as_ptr();
                    let destination = ev.as_mut_ptr();
                    for j in 0..len {
                        let idx = (*seq.get_unchecked(j) & LETTER_MASK) as usize;
                        *destination.add(len - 1 - j) = *source.add(idx);
                    }
                    std::ptr::write_bytes(destination.add(len), 0, WINDOW);
                }
            } else {
                for j in 0..len {
                    let idx = (seq[j] & LETTER_MASK) as usize;
                    ev[len - 1 - j] = likelihood_ratio_matrix
                        .get(aa)
                        .and_then(|row| row.get(idx))
                        .copied()
                        .unwrap_or(0.0);
                }
                ev[len..len + WINDOW].fill(0.0);
            }
        }
        // The public low-level entry point accepts arbitrary encoded bytes.
        // Upstream reads outside its 26-row pointer table for those values;
        // define that malformed-input case as a zero-emission row instead.
        // Normal protein input never allocates this fallback.
        let invalid_emission = if all_letters_valid {
            Vec::new()
        } else {
            vec![0.0; len + WINDOW]
        };

        pb.resize(len, 0.0);
        scale.resize((len + 15) / 16, 0.0);
        run_passes(Passes {
            seq,
            emission,
            invalid_emission: &invalid_emission,
            pb: &mut pb[..],
            scale: &mut scale[..],
            d: &d,
            f2f,
            b2b,
            p_repeat_end,
            p_mask,
            mask_mode,
        })
    })
}

/// The forward and backward passes of [`mask`], run at the dispatched SIMD
/// level (the steps give the same bits at every level, see `tantan_simd`).
struct Passes<'a> {
    seq: &'a mut [Letter],
    emission: &'a [Vec<f32>; EMISSION_ROWS],
    /// The emission row of letters outside the alphabet (empty when every
    /// letter is valid).
    invalid_emission: &'a [f32],
    /// Forward background probability per position (`seq.len()` entries).
    pb: &'a mut [f32],
    /// Rescaling factor per 16 positions.
    scale: &'a mut [f32],
    d: &'a [f32; WINDOW],
    f2f: f32,
    b2b: f32,
    p_repeat_end: f32,
    p_mask: f32,
    mask_mode: i32,
}

impl SimdKernel for Passes<'_> {
    type Output = Ranges;
    #[inline(always)]
    fn run<L: SimdLevel>(self, l: L) -> Ranges {
        passes(l, self)
    }
}

/// The emission row of `letter` from `offset` (`len - i` for position `i`).
#[inline(always)]
fn emission_segment<'a>(
    emission: &'a [Vec<f32>; EMISSION_ROWS],
    invalid_emission: &'a [f32],
    letter: Letter,
    offset: usize,
) -> &'a [f32] {
    let ltr = (letter & LETTER_MASK) as usize;
    let row = if ltr < EMISSION_ROWS {
        &emission[ltr][..]
    } else {
        invalid_emission
    };
    &row[offset..]
}

#[inline(always)]
fn passes<L: SimdLevel>(l: L, args: Passes<'_>) -> Ranges {
    let Passes {
        seq,
        emission,
        invalid_emission,
        pb,
        scale,
        d,
        f2f,
        b2b,
        p_repeat_end,
        p_mask,
        mask_mode,
    } = args;
    let len = seq.len();
    let mut ranges = Ranges::new();
    let mut f = [0.0f32; WINDOW];
    let mut b = 1.0f32;
    let mut f_sum = 0.0f32;

    // Forward pass
    for i in 0..len {
        let e = emission_segment(emission, invalid_emission, seq[i], len - i);
        f_sum = tantan_simd::forward_step(l, &mut f, d, e, &mut b, f2f, p_repeat_end, b2b, f_sum);

        // Rescale every 16 positions to avoid underflow
        if (i & 15) == 15 {
            let s = 1.0 / b;
            scale[i / 16] = s;
            b *= s;
            tantan_simd::scale(l, &mut f, s);
            f_sum *= s;
        }
        pb[i] = b;
    }

    // Terminal probability
    let z = b * b2b + tantan_simd::sum(&f) * p_repeat_end;
    let zinv = 1.0 / z;

    // Backward pass
    b = b2b;
    f.fill(p_repeat_end);

    for i in (0..len).rev() {
        let pf = 1.0 - (pb[i] * b * zinv);

        // Rescale
        if (i & 15) == 15 {
            let s = scale[i / 16];
            b *= s;
            tantan_simd::scale(l, &mut f, s);
        }

        let e = emission_segment(emission, invalid_emission, seq[i], len - i);
        tantan_simd::backward_step(l, &mut f, d, e, &mut b, f2f, p_repeat_end, b2b);

        if pf >= p_mask {
            if mask_mode == 1 {
                seq[i] = MASK_LETTER;
            } else if mask_mode == 2 {
                seq[i] |= SEED_MASK;
            }
            ranges.push_front(i as i32);
        }
    }

    ranges
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Natural records at the p_mask boundary, with the positions masked by
    /// unchanged Source AVX2 objects built without FMA (column 3) and with
    /// GCC `-march=native` (column 4); they exposed six bit differences in a
    /// complete 1.1-billion-residue database. The port's single rounding
    /// contract (unfused, sums of four lanes; `tantan_simd`) is neither
    /// build's: it agrees with column 3 on four records and with column 4 on
    /// the other two, at every SIMD level (AUDIT_DECISIONS.md, "SIMD
    /// migration round 7").
    #[test]
    fn natural_mask_boundaries_follow_one_contract_at_every_level() {
        let traits = crate::basic::value::ValueTraits::new(
            crate::basic::value::AMINO_ACID_ALPHABET,
            MASK_LETTER,
            b"-U",
            crate::basic::value::SequenceType::AminoAcid,
        );
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let masker = TantanMasker::from_score_matrix(&matrix, DEFAULT_MIN_MASK_PROB);
        let expected_columns = [4, 3, 3, 4, 3, 3];
        let mut count = 0;
        for line in include_str!("../../tests/data/tantan_mask/natural_boundary.tsv").lines() {
            if line.starts_with('#') {
                continue;
            }
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(fields.len(), 5);
            let sequence: Vec<Letter> = fields[2]
                .bytes()
                .map(|c| traits.from_char.convert(c).unwrap())
                .collect();
            let column = expected_columns[count];
            let mut expected = sequence.clone();
            if fields[column] != "-" {
                for position in fields[column].split(',') {
                    expected[position.parse::<usize>().unwrap()] |= SEED_MASK;
                }
            }
            for level in crate::util::simd::level::testing::test_levels() {
                let mut masked = sequence.clone();
                mask_at(level, &mut masked, &masker, 2);
                assert_eq!(masked, expected, "{} {level:?}", fields[1]);
            }
            let mut masked = sequence;
            masker.mask_bit(&mut masked);
            assert_eq!(masked, expected, "{} dispatched", fields[1]);
            count += 1;
        }
        assert_eq!(count, 6);
    }

    fn flat_ranges(ranges: &Ranges) -> Vec<(i32, i32)> {
        let (a, b) = ranges.as_slices();
        a.iter().chain(b).copied().collect()
    }

    /// The masker at `level` (any mode), as `mask` runs it at the dispatched
    /// level.
    fn mask_at(
        level: crate::util::simd::level::testing::TestLevel,
        seq: &mut [Letter],
        masker: &TantanMasker,
        mode: i32,
    ) -> Ranges {
        mask_with(
            seq,
            &masker.lr_matrix,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            masker.min_mask_prob,
            mode,
            |passes| level.run(passes),
        )
    }

    /// Every SIMD level (and the dispatched one) masks the same positions:
    /// repeats of several periods, random sequences, ambiguous letters,
    /// lengths around the 16-position rescaling and the 50-cell window, and
    /// low mask thresholds, where a rounding difference would flip positions
    /// near the boundary first.
    #[test]
    fn every_level_masks_the_same() {
        let mut state = 0x7a17_a4_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as usize
        };
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        for case in 0..120 {
            let len = [1, 15, 16, 17, 49, 50, 51, 777][case % 8] + next() % 300 * (case % 3);
            let period = 1 + next() % 12;
            let unit: Vec<Letter> = (0..period).map(|_| (next() % 20) as Letter).collect();
            let source: Vec<Letter> = (0..len)
                .map(|i| {
                    if (len / 4..len / 2).contains(&i) && next() % 10 != 0 {
                        unit[i % period]
                    } else {
                        (next() % AMINO_ACID_COUNT) as Letter
                    }
                })
                .collect();
            let min_mask_prob = [DEFAULT_MIN_MASK_PROB, 0.5, 0.1, 0.01][case % 4];
            let masker = TantanMasker::from_score_matrix(&matrix, min_mask_prob);
            let mode = (case % 3) as i32;
            let mut dispatched = source.clone();
            let dispatched_ranges = mask(
                &mut dispatched,
                &masker.lr_matrix,
                P_REPEAT,
                P_REPEAT_END,
                REPEAT_GROWTH,
                min_mask_prob,
                mode,
            );
            for level in crate::util::simd::level::testing::test_levels() {
                let mut seq = source.clone();
                let ranges = mask_at(level, &mut seq, &masker, mode);
                assert_eq!(seq, dispatched, "{level:?} case {case}");
                assert_eq!(flat_ranges(&ranges), flat_ranges(&dispatched_ranges), "{level:?} case {case}");
            }
        }
    }

    #[test]
    fn test_mask_modes_and_ranges_match_cpp_contract() {
        let lr = vec![vec![1.0f32; AMINO_ACID_COUNT]; AMINO_ACID_COUNT];
        let original: Vec<Letter> = (0..64).map(|i| (i % TRUE_AA as usize) as Letter).collect();

        let mut table_only = original.clone();
        let table_ranges = mask(
            &mut table_only,
            &lr,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            -1.0,
            0,
        );
        assert_eq!(table_only, original);
        assert_eq!(flat_ranges(&table_ranges), vec![(0, 64)]);

        let mut hard = original.clone();
        let hard_ranges = mask(
            &mut hard,
            &lr,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            -1.0,
            1,
        );
        assert!(hard.iter().all(|&letter| letter == MASK_LETTER));
        assert_eq!(hard_ranges, table_ranges);

        let mut soft = original.clone();
        let soft_ranges = mask(
            &mut soft,
            &lr,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            -1.0,
            2,
        );
        assert!(soft.iter().all(|&letter| letter & SEED_MASK != 0));
        assert_eq!(soft_ranges, table_ranges);
    }

    #[test]
    fn test_mask_empty_returns_no_ranges() {
        let lr = vec![vec![1.0f32; AMINO_ACID_COUNT]; AMINO_ACID_COUNT];
        let ranges = mask(
            &mut [],
            &lr,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            DEFAULT_MIN_MASK_PROB,
            2,
        );
        assert!(ranges.is_empty());
    }

    #[test]
    fn malformed_letters_and_short_matrix_use_zero_emissions() {
        let mut seq = vec![0, DELIMITER_LETTER, 31, 1, 30, 2];
        let lr = vec![vec![1.0f32; 2]];
        let _ = mask(
            &mut seq,
            &lr,
            P_REPEAT,
            P_REPEAT_END,
            REPEAT_GROWTH,
            DEFAULT_MIN_MASK_PROB,
            0,
        );
        assert_eq!(seq, vec![0, DELIMITER_LETTER, 31, 1, 30, 2]);
    }

    #[test]
    fn test_no_mask_short() {
        let mut seq = vec![0i8];
        mask_tantan(&mut seq);
        assert_eq!(seq[0] & SEED_MASK, 0);
    }

    #[test]
    fn test_no_mask_diverse() {
        let mut diverse: Vec<Letter> = (0..100).map(|i| (i % 20) as Letter).collect();
        let mut repetitive = vec![0i8; 100];
        mask_tantan(&mut diverse);
        mask_tantan(&mut repetitive);
        let diverse_masked = diverse.iter().filter(|&&l| l & SEED_MASK != 0).count();
        let repetitive_masked = repetitive.iter().filter(|&&l| l & SEED_MASK != 0).count();
        assert!(
            repetitive_masked >= diverse_masked,
            "Repetitive ({}) should have >= masking than diverse ({})",
            repetitive_masked,
            diverse_masked
        );
    }

    #[test]
    fn test_mask_repetitive() {
        let mut seq = vec![0i8; 100];
        mask_tantan(&mut seq);
        let masked_count = seq.iter().filter(|&&l| l & SEED_MASK != 0).count();
        assert!(
            masked_count > 0,
            "No positions masked in repetitive sequence"
        );
    }

    #[test]
    fn test_mask_q6gzx3_repeat() {
        // Q6GZX3 has a PPTPPT repeat near the end that C++ masks (~12 positions)
        let seq_str = b"MSIIGATRLQNDKSDTYSAGPCYAGGCSAFTPRGTCGKDWDLGEQTCASGFCTSQPLCARIKKTQVCGLRYSSKGKDPLVSAEWDSRGAPYVRCTYDADLIDTQAQVDQFVSMFGESPSLAERYCMRGVKNTAGELVSRVSSDADPAGGWCRKWYSAHRGPDQDAALGSFCIKNPGAADCKCINRASDPVYQKVKTLHAYPDQCWYVPCAADVGELKMGTQRDTPTNCPTQVCQIVFNMLDDGSVTMDDVKNTINCDFSKYVPPPPPPKPTPPTPPTPPTPPTPPTPPTPPTPRPVHNRKVMFFVAGAVLVAILISTVRW";
        let letter_map: std::collections::HashMap<u8, i8> = [
            (b'A', 0),
            (b'R', 1),
            (b'N', 2),
            (b'D', 3),
            (b'C', 4),
            (b'Q', 5),
            (b'E', 6),
            (b'G', 7),
            (b'H', 8),
            (b'I', 9),
            (b'L', 10),
            (b'K', 11),
            (b'M', 12),
            (b'F', 13),
            (b'P', 14),
            (b'S', 15),
            (b'T', 16),
            (b'W', 17),
            (b'Y', 18),
            (b'V', 19),
        ]
        .iter()
        .cloned()
        .collect();
        let mut seq: Vec<Letter> = seq_str
            .iter()
            .map(|&c| *letter_map.get(&c).unwrap_or(&23))
            .collect();

        mask_tantan(&mut seq);
        let masked: Vec<usize> = seq
            .iter()
            .enumerate()
            .filter(|(_, &l)| l & SEED_MASK != 0)
            .map(|(i, _)| i)
            .collect();
        let diag: std::collections::HashMap<u8, i32> = [
            (b'A', 4),
            (b'R', 5),
            (b'N', 6),
            (b'D', 6),
            (b'C', 9),
            (b'Q', 5),
            (b'E', 5),
            (b'G', 6),
            (b'H', 8),
            (b'I', 4),
            (b'L', 4),
            (b'K', 5),
            (b'M', 5),
            (b'F', 6),
            (b'P', 7),
            (b'S', 4),
            (b'T', 5),
            (b'W', 11),
            (b'Y', 7),
            (b'V', 4),
        ]
        .iter()
        .cloned()
        .collect();
        let deficit: i32 = masked
            .iter()
            .map(|&i| diag.get(&seq_str[i]).copied().unwrap_or(0))
            .sum();
        eprintln!(
            "Q6GZX3 masked {} of {} positions, score deficit={}",
            masked.len(),
            seq.len(),
            deficit
        );
        eprintln!("  Masked positions: {:?}", &masked);
        eprintln!(
            "  Masked region: {}",
            masked
                .iter()
                .map(|&i| seq_str[i] as char)
                .collect::<String>()
        );
        // C++ masks ~12 positions in the PPTPPT repeat (around pos 259-295)
        // Rust should mask a similar number
        assert!(
            masked.len() > 0,
            "Q6GZX3 repeat region should have some masking"
        );
    }

    #[test]
    fn blosum50_terminal_stop_mask_matches_upstream_avx2() {
        let source = b"MEMIKCIQLEKEFAGRSLFTIQQLSLQAGQKVGLVGNNGVGKSTFLKILLGLDRDFAGQIEVKADWAYVPQLQEVTCLSGGEQVWKSIQEAFAQRPQLLIMDEPTANLDQEHQEKLIKQIKRYRGSLLVVSHDRHFLNQIASHIWHLEEGTIQVYPGNYEAFVESRRAKRESQQEAYEAYQKKVAQLKKAQQERQAKAQKMGKRKKGVSSSEWKVNAMMGSYDSQAKSMAKSAKHLEKRMERLDKVEQPRKEAWVKMETKGALDTGLHSLFRLQDGQLWIGEKYLFDFPQLGMTFGDKLALVGSNGSGKTSFVRKLISKELEGYYNPKLKIAYFSQDLTSLNEEETAFVNASSTSLQDRVTVLNLLGMLGLSYDKAQQKVANLSGGERVRLSLAKVLLSDANLLIVDEPTNYLDITAIEALEKFLQEYQGSVLLISHDQRFVESVVHRKWLVENCQLNEQL*";
        let traits = crate::basic::value::ValueTraits::new(
            crate::basic::value::AMINO_ACID_ALPHABET,
            MASK_LETTER,
            b"-U",
            crate::basic::value::SequenceType::AminoAcid,
        );
        let mut seq: Vec<Letter> = source
            .iter()
            .map(|&c| traits.from_char.convert(c).unwrap())
            .collect();
        let matrix = ScoreMatrix::new("BLOSUM50", 13, 2, 0, 1, 1).unwrap();
        TantanMasker::from_score_matrix(&matrix, DEFAULT_MIN_MASK_PROB).mask(&mut seq);
        let masked: Vec<usize> = seq
            .iter()
            .enumerate()
            .filter_map(|(i, &letter)| (letter & SEED_MASK != 0).then_some(i))
            .collect();

        // Actual immutable Source Masking/ScoreMatrix objects: the default
        // non-FMA AVX2 build includes position 189 (a GCC -march=native
        // object starts at 190). The port's contract (`tantan_simd`) gives
        // 189..197 at every level.
        assert_eq!(masked, (189..197).collect::<Vec<_>>());
    }

    #[test]
    fn test_lambda_blosum62() {
        let sm = &crate::stats::matrices::BLOSUM62;
        let lambda = compute_lambda_flat(&sm.scores, crate::basic::value::AMINO_ACID_COUNT, 20);
        // BLOSUM62 lambda should be ~0.324
        assert!(
            (lambda - 0.324).abs() < 0.01,
            "Lambda should be ~0.324, got {:.6}",
            lambda
        );
    }

    #[test]
    fn test_lambda_pam250_calculator_failure_is_reported() {
        let sm = &crate::stats::matrices::PAM250;
        let lambda = compute_lambda_flat(&sm.scores, crate::basic::value::AMINO_ACID_COUNT, 20);
        assert_eq!(
            lambda, -1.0,
            "upstream lib/tantan/LambdaCalculator rejects PAM250"
        );
    }
}
