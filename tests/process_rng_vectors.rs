//! Cross-platform reference vectors for the port's process-global RNG
//! (`util::process_rng`, MT19937-64; round 24 ES-2).
//!
//! The assertions run in a spawned copy of this test binary so their calls to
//! the process-global generator cannot perturb another test. The algorithm,
//! range, and vectors are target-independent.

use std::process::Command;

use diamond::basic::value::AMINO_ACID_COUNT;
use diamond::data::fasta::read_fasta_amino_acid;
use diamond::masking::tantan::TantanMasker;
use diamond::stats::matrices::BLOSUM62;
use diamond::stats::pvalues::pvalues;
use diamond::stats::sls_alignment_evaluer::AlignmentEvaluer;
use diamond::stats::sls_basic::AlignmentEvaluerParametersWithErrors;
use diamond::tantan::LambdaCalculator;
use diamond::util::process_rng;

const CHILD_ENV: &str = "DIAMOND_PROCESS_RNG_VECTOR_CHILD";
const CHILD_TEST: &str = "process_rng_reference_vector_child";

#[test]
fn process_rng_reference_vectors_in_isolated_subprocess() {
    for repetition in 0..3 {
        let output = Command::new(std::env::current_exe().unwrap())
            .args(["--ignored", "--exact", CHILD_TEST, "--test-threads=1"])
            .env(CHILD_ENV, "1")
            .output()
            .unwrap();

        assert!(
            output.status.success(),
            "isolated RNG vector check failed on repetition {repetition}\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr),
        );
    }
}

#[test]
#[ignore = "subprocess-only helper invoked by the reference-vector test"]
fn process_rng_reference_vector_child() {
    assert_eq!(std::env::var_os(CHILD_ENV).as_deref(), Some("1".as_ref()));

    {
        // Top 31 bits of std::mt19937_64 seeded with the srand value.
        assert_vector(
            1,
            [
                287_497_903,
                292_931_880,
                968_976_627,
                45_149_186,
                753_547_961,
                1_957_126_505,
                1_010_932_506,
                159_826_556,
            ],
        );
        assert_vector(
            12_345,
            [
                768_003_981,
                859_943_972,
                1_480_439_400,
                1_202_022_985,
                1_233_624_760,
                446_012_010,
                61_552_677,
                1_479_454_050,
            ],
        );

        // Keep downstream snapshots in this same subprocess: all three paths
        // intentionally share the process-global RNG state. The snapshots
        // were regenerated in round 24 from the port; the TANTAN BLOSUM62
        // values are unchanged from the original GNU/Linux object capture.
        process_rng::seed(12_345);
        let normals = std::array::from_fn::<_, 8, _>(|_| pvalues::standard_normal());
        assert_f64_snapshot(
            &normals,
            &[
                13_831_286_356_829_458_597,
                13_828_775_206_897_306_825,
                4_598_654_873_375_095_920,
                13_830_535_729_519_238_954,
                4_599_564_965_998_145_314,
                4_614_651_815_210_470_673,
                13_830_382_640_421_886_216,
                13_824_230_274_003_689_165,
            ],
            2.0e-14,
            "standard_normal",
        );

        process_rng::seed(1);
        let mut lambda = LambdaCalculator::new();
        lambda.calculate_flat_i8(&BLOSUM62.scores, AMINO_ACID_COUNT, 20);
        assert_f64_snapshot(
            &[lambda.lambda()],
            &[4_599_508_864_510_404_738],
            2.0e-14,
            "TANTAN lambda",
        );
        let probability_bits = [
            4_590_311_920_184_368_722,
            4_589_536_674_147_392_867,
            4_585_777_739_314_088_530,
            4_587_890_597_674_949_845,
            4_582_692_031_376_121_149,
            4_586_294_421_086_378_088,
            4_586_993_740_036_516_179,
            4_589_712_300_121_341_509,
        ];
        assert_f64_snapshot(
            &lambda.letter_probs1().unwrap()[..8],
            &probability_bits,
            2.0e-14,
            "TANTAN row probabilities",
        );
        assert_f64_snapshot(
            &lambda.letter_probs2().unwrap()[..8],
            &probability_bits,
            2.0e-14,
            "TANTAN column probabilities",
        );

        let mut evaluator = AlignmentEvaluer::new();
        evaluator
            .init_parameters_with_errors(&parameters_with_errors())
            .unwrap();
        assert_f64_snapshot(
            &evaluator.parameters().m_LambdaSbs[..8],
            &[
                4_598_387_808_834_420_755,
                4_598_516_855_144_640_490,
                4_598_413_940_318_810_953,
                4_598_589_626_462_215_000,
                4_598_585_218_721_968_610,
                4_598_376_150_012_157_986,
                4_598_433_549_383_927_981,
                4_598_494_860_670_360_685,
            ],
            2.0e-14,
            "initParametersWithErrors lambda samples",
        );
        assert_f64_snapshot(
            &evaluator.parameters().m_TauSbs[..8],
            &[
                4_620_712_087_795_890_756,
                4_620_735_307_144_373_415,
                4_620_722_006_348_300_187,
                4_620_700_566_700_458_088,
                4_620_738_034_089_334_569,
                4_620_656_884_999_469_623,
                4_620_694_452_200_137_604,
                4_620_600_710_754_727_077,
            ],
            2.0e-13,
            "initParametersWithErrors tau samples",
        );

        // The production masking shape computes the RNG-dependent likelihood
        // matrix once, before dispatching immutable masker state to workers.
        // Exercise that boundary rather than racing the process-global RNG.
        process_rng::seed(1);
        let masker = std::sync::Arc::new(TantanMasker::new(&BLOSUM62, 0.9));
        let input = read_fasta_amino_acid(
            b">repeat\nPPTPPTPPTPPTPPTPPTPPTPPTPPTPPTPPTPPTPPTPPT\n".as_slice(),
        )
        .unwrap()
        .remove(0)
        .sequence;
        let mut expected = input.clone();
        masker.mask(&mut expected);
        let handles = (0..4)
            .map(|_| {
                let masker = masker.clone();
                let input = input.clone();
                std::thread::spawn(move || {
                    let mut actual = input;
                    masker.mask(&mut actual);
                    actual
                })
            })
            .collect::<Vec<_>>();
        for handle in handles {
            assert_eq!(handle.join().unwrap(), expected);
        }
    }
}

fn assert_f64_snapshot(actual: &[f64], expected_bits: &[u64], tolerance: f64, label: &str) {
    assert_eq!(actual.len(), expected_bits.len(), "{label} length");
    for (index, (&actual, &bits)) in actual.iter().zip(expected_bits).enumerate() {
        let expected = f64::from_bits(bits);
        assert!(
            (actual - expected).abs() <= tolerance,
            "{label}[{index}] changed: actual={actual:?}, expected={expected:?}"
        );
    }
}

fn parameters_with_errors() -> AlignmentEvaluerParametersWithErrors {
    AlignmentEvaluerParametersWithErrors {
        d_lambda: 0.267,
        d_lambda_error: 0.001,
        d_k: 0.041,
        d_k_error: 0.001,
        d_a1: 1.9,
        d_a1_error: 0.01,
        d_b1: 4.0,
        d_b1_error: 0.01,
        d_a2: 2.1,
        d_a2_error: 0.01,
        d_b2: 5.0,
        d_b2_error: 0.01,
        d_alpha1: 1.7,
        d_alpha1_error: 0.01,
        d_beta1: 6.0,
        d_beta1_error: 0.01,
        d_alpha2: 1.8,
        d_alpha2_error: 0.01,
        d_beta2: 7.0,
        d_beta2_error: 0.01,
        d_sigma: 43.0,
        d_sigma_error: 0.01,
        d_tau: 8.0,
        d_tau_error: 0.01,
    }
}

fn assert_vector<const N: usize>(seed: u32, expected: [i32; N]) {
    process_rng::seed(seed);
    let actual = std::array::from_fn(|_| process_rng::next_i31());
    assert_eq!(
        actual, expected,
        "deterministic RNG vector changed for seed {seed}"
    );
}
