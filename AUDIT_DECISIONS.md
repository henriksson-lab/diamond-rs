# Audit decisions (to revisit)

Judgment calls made while removing replicated source bugs, UB and panics.
Policy: behave like DIAMOND 2.1.24 except where the source crashes, invokes UB,
hangs or silently produces garbage. Verified source bugs are listed in
`UPSTREAM_BUGS.md`. Checks that cost hot-path time or reject input the source
accepts go behind the opt-in `validateinput` cargo feature.

## Round 1 (2026-12-26)

### Option parsing
- **Strict numeric options.** The source parses with `atoi`/`atoll`/`atof`:
  garbage becomes 0, trailing junk is ignored, out-of-range values wrap
  (`-p 99999999999` → 1215752191 threads, `-p -1` → UINT_MAX). Now integers
  must be `[ws][+-]digits[ws]` and fit the destination type; floats must be
  fully consumed by `strtod` (hex floats, `inf`, `nan` still accepted).
  *Revisit:* scripts that relied on e.g. `-b 2.0x` or `-p abc`=auto will now fail.
- **Negative values for unsigned options are rejected** (previously wrapped).
  Exception kept: `--qnum-offset`/`--snum-offset` accept negatives (wrapping
  add is a meaningful shift).
- **`--band` is clamped to ±2^28** instead of rejected (equivalent results;
  source crashed with SIGBUS near INT_MAX).
- **`--bin 0` rejected** (source divides by zero).
- **`--frameshift` must be 0..1000000.** The upper bound is arbitrary but far
  above meaningful penalties. *Revisit* if someone needs larger.
- **`-k < 0`, `--threads < 0` rejected.**
- **`--top nan` rejected** everywhere (source accepted NaN in blastp, giving
  empty output). NaN for `--id`/cover options is still accepted (no crash).
- **Shape masks** must contain only `0`/`1`, at least one `1`, length ≤ 19,
  at most 64 masks. High-weight masks (≥ ~18) are *not* rejected even though
  they exhaust memory in both implementations. *Revisit:* cap weight?
- **`--stop-match-score` must be -128..127; custom matrix scores -127..127.**
- **Gap penalties:** only `-1` selects the matrix default (source semantics);
  other negatives are rejected by the parameter lookup like the source.
- `--connected-component-depth` (greedy vertex cover) garbage is reported via
  the panic hook (`Error: ...`) rather than a typed error. Cosmetic.

### Behavior changes for previously broken modes
- **PAM250 + tantan masking:** when tantan's lambda calculator fails
  (lambda ≤ 0), fall back to the matrix's ungapped Karlin lambda. Source masks
  almost everything → 0 hits. Output for PAM250 now differs from the source.
- **`--anchored-swipe` without AVX2** errors at startup like a non-AVX2 source
  build. The Rust scalar fallback silently returned 0 hits; its root cause is
  not fixed. *Revisit:* debug the fallback and enable it on arm64.
- **CBS profile addition saturates on every ISA** (source wraps on scalar/SSE,
  saturates on AVX2 → host-dependent results for extreme custom matrices).
- **Custom matrix bias** is computed over the full residue block (source scans
  only the upper triangle, wrapping the biased u8 tables for asymmetric
  matrices).
- **Single-sequence / seedless external clustering** produces the trivial
  clustering instead of an error (source divided by zero).

### Error reporting
- **Process panic hook (binary only):** any uncaught panic prints
  `Error: <message>` and exits 1, instead of a raw Rust panic or a hang when a
  worker dies. Library users keep normal panic behavior.
- **"abort like std::terminate" sites** (external clustering, greedy vertex
  cover, TSV workers, close-in-destructor paths) now print `Error: <msg>` and
  exit 1 instead of SIGABRT with no message.
- ALP failures on custom matrices are contained with `catch_unwind` (the ALP
  port panics where C++ throws). *Revisit:* convert the ~180 panic sites in
  `src/stats/alp_*`/`sls_*` to `Result`.
- Non-finite corrected bit score raises the source's
  "Numerical error in area computation." (via panic → hook).

### Input files
- **Truncated gzip/zstd input is an error** (source silently accepted the
  partial last record). A gzip header with no deflate data is now "corrupted"
  where the source said "empty".
- **`.dmnd` EOF before `sequences` records is an error**; header sizes are
  bounded by the file length; invalid residue codes are an error in `getseq`.
- **DAA:** invalid alignment mode and out-of-alphabet transcript letters are
  errors at decode time.
- **BLAST db `.pin`:** non-monotonic offsets rejected.
- **Sequences longer than 2^31-1 letters** are rejected at load.
- **External clustering volume lists** must be contiguous from OID 0 with
  ranges matching record counts.
- Hit-buffer spill files: `create_new` + nonce in the name; still deleted only
  on drop (not unlinked-while-open like the source). *Revisit.*

### validateinput feature (opt-in)
- FASTQ quality length must equal sequence length (source never checks).
- `Shape::set_seed*` window-length preconditions asserted in release builds.

- **`--min-query-len` is query-only.** Upstream also filtered reference
  sequences (and in blastx grouped reference proteins six at a time, reading
  past the end). References are now never filtered, in protein and DNA
  searches. Output changes whenever the option is set and the database has
  sequences shorter than the limit.
- **FileStack** (`--parallel-tmpdir` work queues): an unterminated last line is
  returned whole; a line longer than the max line length is an error (source
  returned a tail fragment).
- **TSV tables:** a failed line is rolled back (source left a partial record);
  fields longer than 2^31-1 bytes are rejected.
- **External clustering temp volumes:** a short read is an error (source
  reused stale or zeroed record bytes).
- Test fixtures updated for these changes: PAM250 reassign/recluster outputs
  (now identical to BLOSUM62 for those inputs), atoll-style values like `7tail`
  and `100tail`, and `--file-buffer-size 9223372036854775808`.

### Kept as-is (documented, not changed)
- FASTQ quality length unchecked by default (parity; checked with `validateinput`).
- Seed-array fill performs one bounds compare per emitted seed unconditionally
  (soundness of a safe API); not behind `validateinput`.
- `-b 0` is accepted (as upstream).
