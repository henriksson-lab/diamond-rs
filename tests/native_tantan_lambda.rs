//! TANTAN `LambdaCalculator` scale/probability fixtures, without C++ FFI.
//!
//! The inputs were derived against the original GNU/Linux object; the states
//! were regenerated in round 24 for the port's plain arithmetic and specified
//! RNG (tests/data/tantan_lambda/README.md). Full bit patterns and RNG
//! continuation are retained deliberately: platform math differences must be
//! investigated rather than hidden by a loose lambda tolerance.
//!
//! Investigated exception: on Windows `f64::exp`/`ln` come from the MSVC
//! runtime, whose last bits differ from glibc/musl/Apple libm (the Windows CI
//! saw `asymmetric3.transpose` lambda 2 ULP off). The bisection stops at a
//! tolerance, so its final bits follow libm. Per the owner's "no C++ library
//! emulation" policy this is accepted, not emulated: on Windows lambda and
//! the probabilities are compared to a relative 1e-10; the bad state and the
//! RNG continuation stay exact. Every other target keeps exact bits.
use diamond::tantan::LambdaCalculator;
use diamond::util::process_rng;

fn bits_list(value: &str) -> Option<Vec<u64>> {
    (value != "-").then(|| {
        value
            .split(',')
            .map(|v| u64::from_str_radix(v, 16).unwrap())
            .collect()
    })
}

/// Exact bit patterns, except on Windows (MSVC libm, see the module comment),
/// where values within a relative 1e-10 are accepted.
fn assert_bits(actual: &[f64], expected: &[u64], label: &str) {
    let actual_bits: Vec<u64> = actual.iter().map(|v| v.to_bits()).collect();
    if !cfg!(windows) || actual_bits == expected {
        assert_eq!(actual_bits, expected, "{label}");
        return;
    }
    assert_eq!(actual.len(), expected.len(), "{label}");
    for (&value, &bits) in actual.iter().zip(expected) {
        let reference = f64::from_bits(bits);
        assert!(
            value == reference || (value - reference).abs() <= 1e-10 * reference.abs(),
            "{label}: {value:e} vs {reference:e}"
        );
    }
}

#[test]
fn scale_probabilities_state_and_rng_match_fixture() {
    // Keep every RNG-consuming fixture in this one test. The RNG
    // is process-global; separate parallel tests must not reseed it mid-call.
    let inputs = include_str!("data/tantan_lambda/matrices.tsv");
    let expected = include_str!("data/tantan_lambda/states.tsv");
    let mut calculator = LambdaCalculator::new();
    assert!(calculator.is_bad());
    assert_eq!(calculator.lambda().to_bits(), (-1.0f64).to_bits());
    assert!(calculator.letter_probs1().is_none());
    assert!(calculator.letter_probs2().is_none());
    let mut count = 0;
    for (input, state) in inputs.lines().zip(expected.lines()) {
        let columns: Vec<_> = input.split('\t').collect();
        let result: Vec<_> = state.split('\t').collect();
        assert_eq!(columns[0], result[0]);
        let label = columns[0];
        let seed: i64 = columns[1].parse().unwrap();
        let size: usize = columns[2].parse().unwrap();
        if seed >= 0 {
            process_rng::seed(seed as u32);
        }
        let scores: Vec<i32> = columns[3]
            .split(',')
            .filter(|v| !v.is_empty())
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(scores.len(), size * size);
        let matrix: Vec<Vec<i32>> = if size == 0 {
            Vec::new()
        } else {
            scores.chunks(size).map(<[i32]>::to_vec).collect()
        };
        calculator.calculate(&matrix);
        assert_eq!(calculator.is_bad(), result[1] == "1", "{label}: state");
        assert_bits(
            &[calculator.lambda()],
            &[u64::from_str_radix(result[2], 16).unwrap()],
            &format!("{label}: lambda bits"),
        );
        for (index, probabilities) in [calculator.letter_probs1(), calculator.letter_probs2()]
            .into_iter()
            .enumerate()
        {
            let label = format!("{label}: probabilities {}", index + 1);
            match (probabilities, bits_list(result[index + 3])) {
                (Some(actual), Some(expected)) => assert_bits(actual, &expected, &label),
                (actual, expected) => assert_eq!(actual.is_some(), expected.is_some(), "{label}"),
            }
        }
        assert_eq!(
            process_rng::next_i31(),
            result[5].parse::<i32>().unwrap(),
            "{label}: RNG continuation"
        );
        // Exercise reset after each completed calculation, then allow the next
        // calculate call to reuse the same object as the source driver does.
        calculator.set_bad();
        assert!(calculator.is_bad());
        assert_eq!(calculator.lambda().to_bits(), (-1.0f64).to_bits());
        assert!(calculator.letter_probs1().is_none());
        assert!(calculator.letter_probs2().is_none());
        count += 1;
    }
    assert_eq!(inputs.lines().count(), expected.lines().count());
    assert_eq!(count, 36);
}
