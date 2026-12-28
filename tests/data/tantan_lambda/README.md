# TANTAN LambdaCalculator original-object fixtures

These fixtures audit `diamond/src/lib/tantan/LambdaCalculator.cc`, the calculator
called by the active native TantanMasker. It differs from the unrelated
`diamond/src/masking/lambda.cpp` helper.

The oracle is the original, unchanged GNU/Linux object linked into DIAMOND
2.1.24 build 178, source commit `1d162b4fefb5e6b4d868c24e6ad551cad2dcf246`.
Its object SHA-256 is
`2c85f6fc7952073f71423672284e8087712d6c25f7574e0c977e58c878cee4ca`.
Only a new external driver was compiled and linked against that existing
object. No upstream source, object or executable was edited or rebuilt.
`source-provenance.json` records exact compiler arguments, immutable hashes,
fixture hashes and the driver hash. Derivation diagnostics remain under
`.tmp/native-lambda-20261107/` in the working checkout.

`matrices.tsv` supplies 36 matrix/seed/state-transition cases: all eight
registered standard matrices, asymmetric/transposed and simple DNA matrices,
zero-axis and singular cases, positive/negative/empty invalid states, reseeding
and continuation. `states.tsv` retains bad state, full lambda bits, both complete
probability-vector bit arrays and the next draw of the port's process-global
RNG. One sequential native integration test owns every RNG-consuming case; the
RNG is process-global. Reset behavior is checked after every calculation.
Runtime tests require no C++.

Round 24 (ES-2, AUDIT_DECISIONS.md): `states.tsv` was regenerated from the
port, and no longer pins the GNU/Linux object's bits. The object fused the LU
and triangular-solve subtract-products into FMA (a GCC contraction choice) and
drew from glibc's `rand()`. The port now writes those statements as plain
`a - b*c`, as the C++ source does, and draws from a specified MT19937-64
(`util::process_rng`), because C `rand()` differs between C runtimes. Against
the object's values: every bad state and every probability vector is
bit-identical; lambda is identical for BLOSUM62/80/90 and PAM30 and moves by
1-53 ULP elsewhere (the bisection stops at a tolerance, so its last bits
depend on the random brackets, as the old seed1/seed12345 pairs already
showed); the degenerate zero-axis case picks a different valid lambda.
`source-provenance.json` describes the original derivation and its hashes
refer to the original fixture.

`rounding.tsv` retains 19 exact snprintf("%g")/atof probes: halfway neighbors,
exponent carry and notation boundaries, subnormal/1e-300, signed zero, infinity
and NaN. The native helper uses six-significant-digit scientific formatting
followed by decimal parsing, avoiding arithmetic round's different tie rule
and scale overflow. The focused unit test preserves all output bit patterns.

The constructor/accessors/reset/calculate methods map to LambdaCalculator's
Rust methods. `roundToFewDigits` maps to `round_to_few_digits`; `max_index`,
`lu_pivoting`, `calculate_inv_sum`, `binary_search`, `calculate_lambda` and
`check_lambda` retain their names; `find_ub` maps to `find_upper_bound` and
`solvep` to `solve_p`. Matrix allocation/deletion is initialized owned Vec
storage plus RAII. Matrix/vector swaps use slice swaps; transpose is inlined
in `invert`; ordered summation is inside `calculate_inv_sum`. `inverse_at`
factors owned matrix construction/inversion for reuse by these routines.
`calculate_flat_i8` is the safe native score-matrix adapter used by masking.

Rust rejects malformed dimensions and nonfinite probabilities safely, and frees
failed-path allocations. Source assumes valid pointers and leaks some failed
allocations; these are defined safety decisions, not omitted source functions.
The process-global RNG is a specified Rust algorithm, identical on every target.

Exact vectors are retained on every platform without skips/tolerance; exp/ln
still come from the target math library.
