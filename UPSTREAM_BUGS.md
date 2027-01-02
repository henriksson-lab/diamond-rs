# Upstream bugs in DIAMOND

- Format: 1
- Upstream: DIAMOND 2.1.24, commit 23d27d1bd210
- Audited: 2026-12-30, 28 rounds
- Not covered: unknown. Read but not run: upstream's AVX2 code, MCL (`WITH_MCL`) and `--multiprocessing`

These issues came up while auditing a Rust port of DIAMOND against the C++ original. Deviations from upstream that are not
due to its bugs are in [DEVIATIONS.md](DEVIATIONS.md). Old IDs, with the audit round, are those of
[AUDIT_DECISIONS.md](AUDIT_DECISIONS.md), which has the details on the port.

Unless an entry says otherwise, upstream was DIAMOND 2.1.24, built from source (github.com/bbuchfink/diamond) on macOS arm64
(Apple Silicon), Release build. Later rounds also used an x86-64 build under Rosetta, which has no AVX2. Some bugs depend on
the architecture. Where an entry of the first round says that x86-64 behaviour differs (integer division by zero raising
SIGFPE, AVX2-only code paths), that part was not tested. Source locations refer to the v2.1.24 tree; short paths in the text
are relative to `src/`. Entries with `Evidence: read` come from reading the source, and were not triggered with the upstream
binary. Commit 23d27d1bd210 is the tag v2.1.24. Paths that start with `work/` are in the scratch folder of the audits, which is not part of this repo.

Exit codes follow the shell convention: 134 = SIGABRT, 136 = SIGFPE, 138 = SIGBUS, 139 = SIGSEGV, 124 = killed by
`timeout`.

## Common setup

Most reproductions use this small data set: 20 random 300-aa proteins as the database and a 30%-mutated copy of
each as the queries. A plain search reports 20 aligned queries.

```sh
python3 -c "
import random; random.seed(1); A='ACDEFGHIKLMNPQRSTVWY'
db=[''.join(random.choice(A) for _ in range(300)) for _ in range(20)]
open('db.faa','w').write(''.join(f'>s{i}\n{s}\n' for i,s in enumerate(db)))
open('q.faa','w').write(''.join(f'>q{i}\n'+''.join(c if random.random()>0.3 else random.choice(A) for c in s)+'\n' for i,s in enumerate(db)))"
diamond makedb --in db.faa -d db
diamond blastp -q q.faa -d db -o out.tsv        # 20 queries aligned
```

Some items also use "setup M": one 300-aa query, a database holding that protein plus a 60-aa fragment of it, and a
back-translated DNA version of the query.

```sh
python3 -c "
import random; random.seed(4); A='ACDEFGHIKLMNPQRSTVWY'
s=''.join(random.choice(A) for _ in range(300))
C=dict(A='GCT',C='TGT',D='GAT',E='GAA',F='TTT',G='GGT',H='CAT',I='ATT',K='AAA',L='CTG',M='ATG',N='AAT',P='CCG',Q='CAG',R='CGT',S='TCT',T='ACC',V='GTT',W='TGG',Y='TAT')
open('m_q.faa','w').write('>query\n'+s+'\n')
open('m_q.fna','w').write('>dna\n'+''.join(C[c] for c in s)+'\n')
open('m_db.faa','w').write('>long\n'+s+'\n>short\n'+s[100:160]+'\n')"
diamond makedb --in m_db.faa -d m_db
```

## Bugs

### DIAMOND-B001: Negative `-k` / `--max-target-seqs` crashes the search
- Type: validation
- Effect: memory-error
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/align/culling.cpp:110
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`, `blastx` with `-k -1`. Impact: crash (SIGSEGV)
- Cause: `src/align/culling.cpp:110`. `i += std::min((ptrdiff_t)cfg.max_target_seqs, end - begin)` steps the iterator before `begin` when the count is negative. The returned cut point is `begin - 1`, which corrupts the `targets` vector. The crash then occurs in `Extension::align` (`src/align/gapped_final.cpp:69-71`; lldb shows "Start of vector data begins after end pointer").
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv -k -1`
- Observed (upstream 2.1.24): exit 139 after "Computing alignments...".
- Expected: reject the value with an error message.
- Suggested fix: reject `max_target_seqs < 0` (and `< 1`, if 0 is not meaningful) when the options are parsed.

The port rejects negative values (round 1).

### DIAMOND-B002: `--bin 0` hangs (integer division by zero)
- Type: validation (CWE-369)
- Effect: hang
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/data/sequence_set.cpp:71
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx --bin 0`. Impact: hang on arm64; on x86-64 the same division should raise SIGFPE (not tested)
- Cause: `src/data/sequence_set.cpp:71`. `(this->letters() + n_part - 1) / n_part` with `n_part = 0`, which comes from `run/double_indexed.cpp:151` and `search/setup.cpp:346`. On arm64 `udiv` by 0 returns 0, so the `while (n < l)` loop never advances `i`. `--bin -1` is cast from double to unsigned (UB) and also hangs.
- Reproduction (common setup): `timeout 30 diamond blastp -q q.faa -d db -o out.tsv -p 1 --bin 0`
- Observed (upstream 2.1.24): stuck at "Initializing temporary storage...", killed by timeout (124).
- Expected: an error such as "--bin must be >= 1".
- Suggested fix: validate `query_bins >= 1` in `search/setup.cpp` before using it.

The port rejects `--bin 0` (round 1).

### DIAMOND-B003: Integer options are parsed with `atoi`/`atoll`: silent truncation, garbage and negative values accepted
- Type: validation
- Effect: resource-exhaustion
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/util/command_line_parser.h:49-85
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: every integer option, e.g. `-p/--threads`, `--query-gencode`. Impact: resource exhaustion / wrong output
- Cause: `src/util/command_line_parser.h:49-85`. `read_option<int/unsigned/long/...>` uses `atoi`/`atoll`, with no check for trailing characters, overflow or sign.
- Reproduction (common setup and setup M):
  - `diamond blastp -q q.faa -d db -o out.tsv -p 99999999999` (warning: this tries to start more than a billion threads)
  - `diamond blastp -q q.faa -d db -o out.tsv -p abc`
  - `diamond blastx -q m_q.fna -d m_db -o out.tsv --query-gencode 4294967297` compared with `--query-gencode 7`
- Observed (upstream 2.1.24): `-p 99999999999` logs `#CPU threads: 1215752191`, thousands of threads are created and the run never finishes (killed). `-p abc` is silently treated as 0 (auto). `--query-gencode 4294967297` is accepted and runs as genetic code 1 (exit 0), while `--query-gencode 7` is rejected with "Invalid genetic code id.".
- Expected: "Invalid value for option ..." for non-numeric or out-of-range input.
- Suggested fix: parse with `strtol`/`strtoll` and check the end pointer, `errno == ERANGE` and the target type's range.

The same parser gives the message "Error: vector" for negative values of unsigned options (listed separately before):

- Affects: `--threads -1`, `-c -1`, `--index-chunks -1`, `--ext-chunk-size -1` (in `blastp`, `blastx`, `view`, `cluster`, `linclust`). Impact: misleading error
- Cause: `src/util/command_line_parser.h:55`. `read_option<unsigned>` stores `atoi("-1")` into an unsigned, which becomes 4294967295. A later `std::vector` sized from it throws `std::length_error`, and that is printed verbatim.
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --threads -1` (the same with `-c -1`, `--index-chunks -1`, `--ext-chunk-size -1`)
- Observed (upstream 2.1.24): exit 1, "Building query histograms... Error: vector" ("Computing alignments... Error: vector" for `--ext-chunk-size`).
- Expected: "Invalid value for option threads: -1".
- Suggested fix: reject negative input for unsigned options in the parser.

The port parses integers strictly and checks the range of the destination type; negative values of unsigned options are rejected, except for `--qnum-offset`/`--snum-offset`, where a negative shift has a meaning (round 1).

### DIAMOND-B004: `--block-size -1` silently reports no alignments
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/basic/config.cpp:301
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx -b -1`. Impact: wrong output
- Cause: `src/basic/config.cpp:301`. `chunk_size` (`--block-size`) has no range check, and a negative block size yields empty query/reference blocks.
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --block-size -1`
- Observed (upstream 2.1.24): exit 0, "0 queries aligned." (20 without the option).
- Expected: an error for block sizes <= 0.
- Suggested fix: reject `chunk_size <= 0` during option validation.

The port reports "Invalid block size." for a negative block size (`native_block_budget` in `src/commands/blastp.rs`). `-b 0` is accepted as in upstream and means the default of the sensitivity mode.

### DIAMOND-B005: `--top nan` is accepted and silently drops every hit
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/output/output_format.cpp:228
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx`/`view --top nan`. Impact: wrong output
- Cause: `src/output/output_format.cpp:228`. `if (config.toppercent < 0 || config.toppercent > 100)` is false for NaN, so the value is accepted. Every later comparison against it is also false.
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --top nan`
- Observed (upstream 2.1.24): exit 0, "0 queries aligned.".
- Expected: "Allowed value range for --top is between 0.0 and 100.0".
- Suggested fix: `if (!(config.toppercent >= 0 && config.toppercent <= 100)) throw ...`.

The port rejects NaN (round 1).

### DIAMOND-B006: Negative `--frameshift` is accepted and produces invalid coordinates
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/basic/config.cpp:303
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx -F <negative>`. Impact: wrong output
- Cause: `src/basic/config.cpp:303`. `frame_shift` has no range check, so a negative penalty turns frame shifts into a score bonus.
- Reproduction (setup M): `diamond blastx -q m_q.fna -d m_db -o out.tsv --frameshift -1`
- Observed (upstream 2.1.24): exit 0 with rows `dna long 100 300 0 0 0 900 1 300 ...` and `dna short 100 60 0 0 300 480 ...`. qstart 0 is not a valid 1-based coordinate (it is 1 and 301 without `-F`).
- Expected: reject negative frame-shift penalties.
- Suggested fix: require `frame_shift >= 0` (or >= 1) when validating options.

The port requires a value in 0..1000000 (round 1).

### DIAMOND-B007: `blastx --frameshift` fails with "Error: seqid" unless the output format includes `sseqid`
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/legacy/query_mapper.cpp:238, src/data/sequence_file.cpp:794-795
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx -F <n>` with any `--outfmt 6` field list that lacks `sseqid` (e.g. `qseqid evalue`, `qseqid btop`). Impact: misleading error (the run fails)
- Cause: `src/align/legacy/query_mapper.cpp:238`. When target titles are not loaded, it calls `metadata.db->seqid(...)`. For `.dmnd` databases that is the base-class stub `SequenceFile::seqid` (`src/data/sequence_file.cpp:794-795`), which only does `throw std::runtime_error("seqid")`.
- Reproduction (setup M): `diamond blastx -q m_q.fna -d m_db -o out.tsv --frameshift 15 --outfmt 6 qseqid evalue`
- Observed (upstream 2.1.24): exit 1, "Computing alignments... Error: seqid". It succeeds with `--outfmt 6 qseqid sseqid evalue`, or without `--frameshift`.
- Expected: normal output.
- Suggested fix: in the legacy query mapper, load target titles (or skip title lookup) when the output format does not need `sseqid`, as the non-legacy path does.

The port loads the target titles of every block and takes the title from there (`src/align/legacy/native.rs`).

### DIAMOND-B008: Shape longer than 19 positions overflows `PatternMatcher::table_`
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/util/algo/pattern_matcher.h:37-43,65
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

`Shape::Shape(const char*, unsigned)` (`src/basic/shape.h:43-69`) validates its input only with `assert`s, which a Release build compiles out. None of the inputs in DIAMOND-B008 to DIAMOND-B012 gets a clean error.

- Affects: `--shape-mask` with a code longer than `MAX_SHAPE_LEN` (19). Impact: crash (SIGBUS/SIGSEGV/SIGABRT, depending on length and thread count)
- Cause: `src/util/algo/pattern_matcher.h:37-43`. `suffix_mask_ = (1 << max_len) - 1`, and the loop writes `table_[s]` for every `s <= suffix_mask_` into `unsigned char table_[1 << MAX_SHAPE_LEN]` (line 65; `MAX_SHAPE_LEN=19` from `CMakeLists.txt:44`). For codes longer than 32, `mask_ |= 1 << i` in `shape.h:61` is also an undefined shift.
- Reproduction (common setup):
  `diamond blastp -q q.faa -d db -o out.tsv -p 1 --shape-mask 1111011100000000000000001` (length 25)
- Observed (upstream 2.1.24): exit 138 (SIGBUS). Length 22 (`1111011100000000000001`) gives exit 134 with `-p 1`/`-p 2` and 139 with `-p 4`. A comma-joined pair such as `111101110111,111101110111` is parsed as a single 25-position shape (',' counts as '0'). A 80-character mask with weight 2 runs, but reports 0 aligned queries.
- Expected: "Invalid shape mask: length must be <= 19".
- Suggested fix: in `Shape`/`ShapeConfig` construction, throw if the code is longer than `MAX_SHAPE_LEN`, contains characters other than '0'/'1', or does not start and end with '1'.

The port accepts at most 64 masks, of `0` and `1` only, with at least one `1` and at most 19 positions (round 1).

### DIAMOND-B009: Shape weight above 32 writes past `positions_[32]`
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/basic/shape.h:58-59
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--shape-mask` with more than 32 '1's. Impact: crash (SIGBUS) / hang
- Cause: `src/basic/shape.h:59`. `positions_[weight_] = i` with `positions_[Const::max_seed_weight]` (32 entries). The guarding `assert(weight_ < Const::max_seed_weight)` (line 58) is compiled out.
- Reproduction (common setup):
  `diamond blastp -q q.faa -d db -o out.tsv -p 2 --shape-mask $(python3 -c "print('1'*72)")`
  `timeout 30 diamond blastp -q q.faa -d db -o out.tsv -p 2 --shape-mask $(python3 -c "print('1'*33)")`
- Observed (upstream 2.1.24): 72 ones: exit 138 (SIGBUS) after "Masking queries...". 33 ones: still running at "Computing hash join..." after 30 s (killed, 124).
- Expected: "Invalid shape mask: weight must be <= 32" (or a lower practical limit, see DIAMOND-B012).
- Suggested fix: validate the weight in the `Shape` constructor and throw instead of `assert`.

The port limits the length, and thereby the weight, to 19 (round 1).

### DIAMOND-B010: More than 64 shape masks overflow `ShapeConfig::shapes_`
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/basic/shape_config.h:48-50
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--shape-mask` with more than 64 codes. Impact: crash (SIGABRT)
- Cause: `src/basic/shape_config.h:48-50`. `shapes_[n_] = Shape(...)` for every code, into `Shape shapes_[Const::max_shapes]` (64 entries, `basic/const.h:25`), without a bound check.
- Reproduction (common setup):
  `diamond blastp -q q.faa -d db -o out.tsv -p 2 --shape-mask $(for i in $(seq 1 33); do printf '1101 1011 '; done)`
- Observed (upstream 2.1.24): exit 134 (SIGABRT) after "Masking queries...".
- Expected: "Too many shapes (maximum 64)".
- Suggested fix: throw when `codes.size() > Const::max_shapes`.

The port accepts at most 64 masks (round 1).

### DIAMOND-B011: Shape weight 0 silently produces no alignments (undefined behaviour)
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/basic/shape.h:68, src/search/setup.cpp:305, src/util/math/integer.h:39-41
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--shape-mask 0000` (any all-zero code). Impact: wrong output
- Cause: `src/basic/shape.h:68`. `d_ = positions_[weight_/2-1]` reads `positions_[-1]` when the weight is 0. `src/search/setup.cpp:305` then computes `bit_length(power(size, 0) - 1) = bit_length(0)`, i.e. `64 - clz(0)` (`src/util/math/integer.h:39-41`), which is undefined.
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --shape-mask 0000`
- Observed (upstream 2.1.24): exit 0, "0 queries aligned." (20 with the default shapes).
- Expected: "Invalid shape mask: weight must be >= 1".
- Suggested fix: reject zero-weight shapes in the `Shape` constructor.

The port requires at least one `1` (round 1).

### DIAMOND-B012: High-weight shapes make memory use explode
- Type: resource (CWE-770)
- Effect: resource-exhaustion
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/search/setup.cpp:304-306
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- Affects: `--shape-mask` with weight >= ~18. Impact: resource exhaustion
- Cause: `src/search/setup.cpp:304-306`. `seedp_bits = bit_length(size^weight - 1) - 32` grows without bound (31 bits for weight 20), and partition arrays of `2^seedp_bits` entries are then allocated.
- Reproduction (common setup; warning: this consumes tens of GB within a minute):
  `timeout 60 diamond blastp -q q.faa -d db -o out.tsv --shape-mask 111101110111,111101110111`
  (parsed as one weight-20 shape, see DIAMOND-B008)
- Observed (upstream 2.1.24): resident memory reached 32.9 GB after 60 s, at which point it was killed.
- Expected: an error for shapes whose seed space exceeds what the index supports.
- Suggested fix: cap `seedp_bits` (e.g. at 24) and reject shapes that exceed it.

A 31-position mask was listed separately before. It is probably the same bug, as it also has a high weight; where the memory goes was not traced there:

- `--shape-mask 1111111111111111111111111111111` is accepted although the build's `MAX_SHAPE_LEN` is 19, and the search then uses about 35 GB (fuzz2 `b2.sh`, case shape-1111...; where the memory goes was not traced). The port rejects masks other than 0/1 strings of length <= 19 (earlier decision).

The port rejects masks longer than 19 positions, so the two examples here are refused. Masks of up to 19 positions are refused if they need more than 24 `seedp_bits`, the value suggested above (`check_shape_weight` in `src/search/sensitivity.rs`). With the reduced alphabet of 10 letters, the largest weight is 16. Weights 17 to 19 get an error that names this maximum. Weight 17 (25 bits) worked before, but took 2 GB with one thread (weight 16: 0.4 GB), and more with each further thread. All built-in shapes have a weight of 5 to 12. `--swipe` does not use the index, so it accepts any weight.

### DIAMOND-B013: `--band` near `INT_MAX` overflows the band arithmetic
- Type: integer (CWE-190)
- Effect: memory-error
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/align/gapped_score.cpp:155-156
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx --band 2147483647` (also `2147483600`, and `blastx -F 15 --band 2147483600`). Impact: crash (SIGBUS) or wrong output, depending on the input
- Cause: `src/align/gapped_score.cpp:155-156`. `hsp.d_min - b` and `hsp.d_max + 1 + b` overflow `int` (signed overflow, UB).
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --band 2147483647`
- Observed (upstream 2.1.24): with the common setup, exit 0 and "0 queries aligned." (20 with `--band 1000000000`). With a mixed query set (12 queries of 1 to 40000 aa, including low-complexity and stop-codon sequences), exit 138 (SIGBUS) for both `--band 2147483647` and `--band 2147483600`.
- Expected: results identical to any band larger than query + subject length.
- Suggested fix: clamp the band to `qlen + slen` (or `INT_MAX/4`) once when the configuration is set up.

The port clamps the band to ±2^28, which gives equivalent results (round 1).

### DIAMOND-B014: A missing `--custom-matrix` file causes an infinite loop
- Type: error-handling (CWE-835)
- Effect: hang
- Trigger: environment
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/stats/score_matrix.cpp:123-125
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--custom-matrix <nonexistent path>`. Impact: hang
- Cause: `src/stats/score_matrix.cpp:123-125`. The `std::ifstream` is never checked after opening, and `while (!f.eof())` never terminates on a stream in the fail state.
- Reproduction (common setup): `timeout 10 diamond blastp -q q.faa -d db -o out.tsv --custom-matrix does_not_exist.txt --gapopen 11 --gapextend 1`
- Observed (upstream 2.1.24): spins after "#CPU threads", killed by timeout (124).
- Expected: "Error opening file does_not_exist.txt".
- Suggested fix: `if (!f) throw File_open_exception(matrix_file);`, and loop on `while (std::getline(f, l))`.

The port returns the error of the failed open (`src/stats/score_matrix.rs`).

### DIAMOND-B015: Custom matrix with a huge `--gapextend` makes ALP run for many minutes
- Type: resource
- Effect: hang
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/stats/score_matrix.cpp:186
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--custom-matrix M --gapopen 11 --gapextend 2147483647`. Impact: hang
- Cause: `src/stats/score_matrix.cpp:186`. `evaluer.initGapped(...)` is called with unvalidated gap penalties. Its 120 s time-limit argument did not stop it.
- Reproduction (common setup): write a valid 20x20 matrix, for example
  `python3 -c "A='ARNDCQEGHILKMFPSTWYV'; print('   '+'  '.join(A)); [print(a+' '+' '.join('5' if a==b else '-2' for b in A)) for a in A]" > mat.txt`, then
  `timeout 300 diamond blastp -q q.faa -d db -o out.tsv --custom-matrix mat.txt --gapopen 11 --gapextend 2147483647`
- Observed (upstream 2.1.24): still running after 300 s (killed).
- Expected: a prompt "Gap penalty settings are outside the supported range" or the existing ALP failure message.
- Suggested fix: range-check gap penalties for custom matrices (e.g. `gap_open + gap_extend` must fit comfortably in `int` and in the DP score width) before calling ALP.

The port refuses gap penalties above 1,000,000 for custom matrices, before calling ALP (`MAX_CUSTOM_GAP_PENALTY` in `src/stats/score_matrix.rs`). The limit was chosen by running the port: a gap open penalty of 1,000,000 still works, and a gap extension penalty of 65,535, while ALP failed for all tested values above 1,000,000, and for gap extension penalties from 131,072. Those between the largest that works and the limit still give the error message of ALP, after about 30 s.

### DIAMOND-B016: `--stop-match-score` outside [-128, 127] is truncated to `int8_t`
- Type: integer (CWE-197)
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/stats/score_matrix.h:45-46, src/dp/swipe/banded_swipe.h:179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--stop-match-score` with values such as 128, 200, -129, 2147483647. Impact: wrong output / misleading error
- Cause: `src/stats/score_matrix.h:45-46`. `data[24 * 32 + 24] = stop_match_score` stores an `int` into an `int8_t` table, while the 32-bit matrix keeps the full value. The 8-bit and 32-bit kernels then disagree, and the traceback check `src/dp/swipe/banded_swipe.h:179` throws.
- Reproduction: create a query and database containing stop codons:
```sh
python3 -c "
import random; random.seed(3); A='ACDEFGHIKLMNPQRSTVWY'
s=''.join(random.choice(A)+('*' if i%10==9 else '') for i in range(300))
print('>stop\n'+s)
for i in range(5): print(f'>r{i}\n'+''.join(c if random.random()>0.2 else random.choice(A) for c in s.replace('*','')))" > s_db.faa
head -2 s_db.faa > s_q.faa; diamond makedb --in s_db.faa -d s_db
for v in 127 128 -129; do diamond blastp -q s_q.faa -d s_db -o out_$v.tsv -p 1 --stop-match-score $v; done
```
- Observed (upstream 2.1.24): 127 gives the self hit with bitscore 136. 128 (stored as -128) gives the same hit with bitscore 78.2, i.e. a higher stop score lowers the score. 200 and -128 give identical output. -129 and 2147483647 fail with exit 1 "Computing alignments... Error: Traceback error.".
- Expected: reject values outside the supported range.
- Suggested fix: validate `-128 <= stop_match_score <= 127` (or the narrowest kernel range) at startup.

The port requires -128..127 (round 1).

### DIAMOND-B017: `--stop-match-score` lands in the wrong slot of the split (`vpshufb`) score tables
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/stats/score_matrix.h:45-46, src/dp/score_vector_int8.h:264, src/dp/score_profile.cpp:58, src/dp/score_vector_int16.h:67-68
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-30); reported: unknown
- Port: fixed

- Affects: `--stop-match-score` other than 1 with `*` in query and target, in kernels that use `matrix8_low/high` or `matrix8u_low/high` (upstream AVX2: the 8-bit SWIPE score vector, `score_vector_int8.h:264`, `score_profile.cpp:58`; the 16-bit one, `score_vector_int16.h:67-68`). Impact: wrong output (alignment scores differ from the 32-bit matrix and from the other builds)
- Cause: `src/stats/score_matrix.h:45-46`. `Scores(..., bias, modulo = 16, offset)` builds tables whose column `j` holds letter `j % 16 + offset`, but the stop/stop override always writes column 24, and writes it without `bias`. In the low table column 24 is letter 8 of the upper 128-bit half, so a `*` query letter against target `I` in lanes 16-31 scores the stop-match score; in the high table letter 24 sits at columns 8 and 24, so `*`/`*` in lanes 0-15 keeps the matrix score (1); and the biased (`u`) tables get the unbiased value, i.e. the stop score minus the bias.
- Reproduction: upstream needs an AVX2 host (not available on the arm64 audit machine). The port inherited the tables, and its NEON/SSE4.1 SWIPE kernels read them like AVX2 `vpshufb` does, which shows the effect on arm64: `work/simd-eval/stop/run.sh` (40 queries with a `*` every 9 residues, targets derived from them, `--stop-match-score 10 -f 6 qseqid sseqid score`): upstream arm64, and the port with `DIAMOND_SIMD=generic`, report q0/t0_1 score 977; the port's NEON build before the fix 806.
- In the port, `build_i8_scores` writes the biased override to every column that holds letter 24 (audit round 28, SIMD structure evaluation), so all levels use the same entries as the 32-bit matrix.

### DIAMOND-B018: Custom matrix scores are silently truncated to `int8_t`
- Type: integer (CWE-197)
- Effect: wrong-result
- Trigger: malformed-file
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/stats/score_matrix.cpp:141-145
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--custom-matrix`. Impact: wrong output
- Cause: `src/stats/score_matrix.cpp:141-145`. `int score; ss >> score; scores[...] = score;` narrows to `int8_t` without checking. Rows with missing values are in DIAMOND-B129; `matrag.txt` below is for that entry.
- Reproduction (common setup):
```sh
mk() { python3 -c "import sys; A='ARNDCQEGHILKMFPSTWYV'; m=int(sys.argv[1]); print('   '+'  '.join(A)); [print(a+' '+' '.join(str(m) if a==b else '-2' for b in A)[:None if (len(sys.argv)<3 or i!=5) else 20]) for i,a in enumerate(A)]" "$@"; }
mk 5 > mat5.txt; mk 261 > mat261.txt; mk 5 ragged > matrag.txt
for m in mat5 mat261 matrag; do diamond blastp -q q.faa -d db -o $m.tsv --custom-matrix $m.txt --gapopen 11 --gapextend 1; done
cmp mat5.tsv mat261.tsv && echo identical
```
- Observed (upstream 2.1.24): `mat261.txt` (match score 261) produces output byte-identical to `mat5.txt` (261 mod 256 = 5).
- Expected: an error for scores outside the supported range.
- Suggested fix: reject scores outside [-127, 127].

The port requires scores in -127..127 (round 1).

### DIAMOND-B019: Frame-shift penalty near `INT_MAX` silently yields no alignments
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_3frame_swipe.cpp:380,385,453, src/dp/swipe/swipe.h:81
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx -F 2147483647`. Impact: wrong output
- Cause: the frame-shift penalty is used unchecked in DP score arithmetic, e.g. `src/dp/swipe/banded_3frame_swipe.cpp:380,385,453` and `src/dp/swipe/swipe.h:81` (`scores - frame_shift`). Signed overflow results.
- Reproduction (setup M): `diamond blastx -q m_q.fna -d m_db -o out.tsv -F 2147483647`
- Observed (upstream 2.1.24): exit 0, "0 queries aligned." (`-F 15` and `-F 1000000` both report the 2 hits).
- Expected: the same hits as any very large penalty (frame shifts effectively disabled).
- Suggested fix: clamp or reject `frame_shift` above a sane maximum (e.g. 16000) when validating options.

The port requires a penalty in 0..1000000 (round 1).

### DIAMOND-B020: `--matrix PAM250` with default masking masks everything, so there are no hits
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/masking/masking.cpp:141-149, src/lib/tantan/LambdaCalculator.cc:191
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx --matrix PAM250` with the default tantan masking. Impact: wrong output
- Cause: `src/masking/masking.cpp:141-149`. `cbrc::LambdaCalculator` fails for PAM250 and returns `lambda_ = -1` (`src/lib/tantan/LambdaCalculator.cc:191`). The result is used unchecked in `exp(lambda * score)`, which inverts the likelihood ratios, so tantan masks almost every residue.
- Reproduction (common setup): `diamond blastp -q q.faa -d db -o out.tsv --matrix PAM250`, then the same with `--masking 0`
- Observed (upstream 2.1.24): "0 queries aligned." With `--masking 0`: 20 queries aligned. The other built-in matrices (e.g. PAM70) are unaffected.
- The same happens with an asymmetric `--custom-matrix` (a BLOSUM62 variant with an asymmetric entry, gap 11/1): upstream indexes 7 of 24,252 query seeds and reports 0 hits; with `--masking 0` it reports 618 hits, the same as the port with default masking (audit round 6).
- Expected: masking similar to other matrices.
- Suggested fix: if `lc.lambda() <= 0` (calculation failed), fall back to the matrix's ungapped Karlin lambda, or warn and disable tantan.

The port falls back to the matrix's ungapped Karlin lambda when the calculator fails (round 1).

### DIAMOND-B021: `blastx` hangs when a query block contains only reads shorter than 3 nt
- Type: logic (CWE-835)
- Effect: hang
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/data/sequence_set.cpp:71-79
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx` with queries shorter than one codon (any block whose translated letters total 0). Impact: hang
- Cause: `src/data/sequence_set.cpp:71-79`. With `letters() == 0`, `l = (0 + n_part - 1) / n_part = 0`, so the inner `while (i < size() && n < l)` never runs, `i` never advances, and the outer loop spins forever. It is reached from "Building query histograms" (`data/seed_histogram.cpp`, `run/double_indexed.cpp`).
- Reproduction (common setup): `printf '>n1\nA\n' > short.fna; timeout 15 diamond blastx -q short.fna -d db -o out.tsv -p 1`
- Observed (upstream 2.1.24): stuck at "Building query histograms...", killed by timeout (124). The same happens to the last block of a real run when that block contains only such reads (e.g. with a tiny `-b`).
- Expected: "0 queries aligned.".
- Suggested fix: in `SequenceSet::partition`, use `l = max(l, 1)` (or return an all-empty partition when `letters() == 0`).

The port uses a target of at least one letter (`src/data/sequence_set.rs`).

### DIAMOND-B022: `--min-query-len` also removes database sequences
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/enum_seeds.h:36,66,95,125
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp`/`blastx --min-query-len N`. Impact: wrong output
- Cause: `src/data/enum_seeds.h:36,66,95,125`. `if (config.min_query_len > 0 && seqs->source_length(i) < config.min_query_len) continue;` runs for both the query and the reference `SequenceSet`. The option is documented as "filter query sequences shorter than this length".
- Reproduction (setup M):
  `diamond blastp -q m_q.faa -d m_db -o out.tsv` (hits `long` and `short`), then
  `diamond blastp -q m_q.faa -d m_db -o out.tsv --min-query-len 100`
- Observed (upstream 2.1.24): with `--min-query-len 100`, the 60-aa target `short` disappears, although the 300-aa query passes the filter.
- Expected: only queries are filtered; `short` is still reported.
- Suggested fix: apply the `min_query_len` filter only when enumerating seeds of the query set.

The port filters only queries (round 1).

### DIAMOND-B023: `blastx --min-query-len` drops trailing database proteins (out-of-bounds read)
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/sequence_set.cpp:131-136
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx --min-query-len N` (any N > 0). Impact: wrong output
- Cause: `src/data/sequence_set.cpp:131-136`. `source_length(i)` groups records in sets of 3 (`length(j) + length(j+1) + length(j+2) + 2`) using `align_mode.query_contexts`, and because of DIAMOND-B022 it is also called on the protein reference set. For the last 1-2 proteins, `j+1`/`j+2` index past the end of `limits_`.
- Reproduction (setup M; the database has 2 proteins):
  `diamond blastx -q m_q.fna -d m_db -o out.tsv` (2 hits), then
  `diamond blastx -q m_q.fna -d m_db -o out.tsv --min-query-len 1`
- Observed (upstream 2.1.24): with `--min-query-len 1`, "0 queries aligned.". With a 3-protein database the hits return.
- Expected: the same 2 hits.
- Suggested fix: same as DIAMOND-B022 (do not filter reference sequences). `source_length` should also never be called on non-translated sets.

The port never filters references, so the out-of-bounds read does not occur (round 1).

### DIAMOND-B024: Truncated gzip input is accepted as complete
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/io/compressed_stream.cpp:61-65
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: every command that reads FASTA/FASTQ (`makedb --in x.gz`, `blastp -q x.gz`, ...). Impact: wrong output
- Cause: `src/util/io/compressed_stream.cpp:61-65`. When the underlying buffer is exhausted, `eos_ = true` is set without checking whether `inflate` reached `Z_STREAM_END`. A partially decoded member is treated as a clean end of file.
- Reproduction (common setup):
  `gzip -c db.faa > db.faa.gz; head -c 2000 db.faa.gz > trunc.faa.gz; gzip -t trunc.faa.gz` (reports "unexpected end of file"), then
  `diamond makedb --in trunc.faa.gz -d tr`
- Observed (upstream 2.1.24): exit 0, "Database sequences 11, letters 3226". The 11th sequence is cut mid-record and stored as if complete.
- Expected: "Error reading gzip-compressed input file. The file may be corrupted".
- Suggested fix: at `avail_in == 0`, if the current member has not returned `Z_STREAM_END`, throw instead of setting `eos_`.

The port reports an error (round 1).

### DIAMOND-B025: FASTQ quality line length is not checked
- Type: validation
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/fasta/fasta_file.cpp:162-172
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: FASTQ input to any command. Impact: wrong output (malformed input accepted silently; low impact, because quality values are not used)
- Cause: `src/data/fasta/fasta_file.cpp:162-172`. `FastaFile::read_seq` takes the sequence (field 1) and quality string (field 2) of a FASTQ record without comparing their lengths.
- Reproduction (common setup): `head -2 q.faa | sed '1s/^>/@/' > r.fq; printf '+\nIIIII\n' >> r.fq; diamond blastp -q r.fq -d db -o out.tsv`
- Observed (upstream 2.1.24): exit 0, 1 query aligned. A 300-residue read with a 5-character quality line is accepted.
- Expected: "Invalid FASTQ format" (or at least a warning).
- Suggested fix: compare `qual.size()` with `seq.size()` in the FASTQ parser.

In the port this is an error, as for other malformed records: "Malformed FASTQ record on line N", with the line of the header (`src/data/fasta/source_reader.rs`, `src/data/fasta.rs`). Round 1 had put the check behind the `validateinput` cargo feature. Qualities of several lines are still accepted, if their total length is right.

### DIAMOND-B026: Corrupt or truncated `.seed_idx` crashes `--target-indexed` searches
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/data/seed_set.cpp:118-139, src/util/data_structures/hash_set.h:85
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastp --target-indexed` with a damaged `makeidx` output. Impact: crash (SIGSEGV)
- Cause: `src/data/seed_set.cpp:132-139`. The per-shape `*size_ptr` is used without validation (non-zero, power of two, within the mapped length). `src/util/data_structures/hash_set.h:85` then indexes `table + modulo(hash, size_)`.
- Reproduction (common setup):
```sh
diamond makeidx -d db
python3 -c "
import struct; d=bytearray(open('db.dmnd.seed_idx','rb').read()); struct.pack_into('<Q',d,16,0)
open('db.dmnd.seed_idx','wb').write(d)"
diamond blastp -q q.faa -d db -o out.tsv --target-indexed -c1
```
- Observed (upstream 2.1.24): exit 139 after "Building query seed array...".
- Expected: "Invalid seed index file.".
- Suggested fix: require `size != 0`, `size` a power of two, and `data_ptr + size + PADDING <= mmap end` for each shape.

A truncated file has the same cause, as the shape tables are not checked against the length of the file:

- Affects: `blastp --target-indexed`. Impact: crash (SIGSEGV)
- Cause: `src/data/seed_set.cpp:118-139`. Only the header length is checked. The shape tables are read from the mmap with no bound against `mmap_->length()`.
- Reproduction (common setup): `diamond makeidx -d db; python3 -c "d=open('db.dmnd.seed_idx','rb').read(); open('db.dmnd.seed_idx','wb').write(d[:len(d)//10])"; diamond blastp -q q.faa -d db -o out.tsv --target-indexed -c1`
- Observed (upstream 2.1.24): exit 139 after "Loading database seed index...".
- Expected: "Invalid seed index file.".
- Suggested fix: the same bound check as above.

The port reports "Invalid seed index file." (`src/data/seed_set.rs`).

### DIAMOND-B027: `taxon_array_size = 0` in a `.dmnd` header crashes taxonomy output
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/legacy/dmnd/compact_array.h:40-47, src/data/dmnd/dmnd.cpp:190
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: searches that use taxonomy (`--outfmt 6 ... staxids`, `--taxonlist`) on a damaged database. Impact: crash (SIGSEGV)
- Cause: `src/legacy/dmnd/compact_array.h:40-47` (`init` decodes `size` varints from a `data_size`-byte buffer with no bound), reached from `src/data/dmnd/dmnd.cpp:190`.
- Reproduction (common setup):
```sh
printf 'accession.version\ttaxid\n' > map.tsv; for i in $(seq 0 19); do printf 's%d\t2\n' $i >> map.tsv; done
printf '1\t|\t1\t|\tno rank\t|\t\n2\t|\t1\t|\tspecies\t|\t\n' > nodes.dmp
printf '1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tTestus\t|\t\t|\tscientific name\t|\n' > names.dmp
diamond makedb --in db.faa -d tdb --taxonmap map.tsv --taxonnodes nodes.dmp --taxonnames names.dmp
python3 -c "
import struct; d=bytearray(open('tdb.dmnd','rb').read()); struct.pack_into('<Q',d,72,0)
open('tax0.dmnd','wb').write(d)"
diamond blastp -q q.faa -d tax0 -o out.tsv --outfmt 6 qseqid sseqid staxids
```
- Observed (upstream 2.1.24): exit 139 at "Opening the database...". The unmodified `tdb` works.
- Expected: "Error loading CompactArray" / "Invalid database file".
- Suggested fix: in `CompactArray::init`, stop with an error when the read pointer would pass `data_.end()`.

The port bounds header sizes by the file length (round 1).

### DIAMOND-B028: DAA with `db_seqs_used` smaller than the real subject ids crashes `view`
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/output/daa/daa_record.cpp:82-83
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `view -a file.daa`. Impact: crash (SIGSEGV)
- Cause: `src/output/daa/daa_record.cpp:82-83`. `file_.ref_name(subject_id)` / `ref_len(subject_id)` are indexed with no bound check against the number of loaded subject names.
- Reproduction (common setup):
```sh
diamond blastp -q q.faa -d db -f 100 -o x.daa
python3 -c "
import struct; d=bytearray(open('x.daa','rb').read()); struct.pack_into('<Q',d,32,1)
open('used1.daa','wb').write(d)"
diamond view -a used1.daa -o out.tsv
```
- Observed (upstream 2.1.24): exit 139 after "Generating output..." (the same with value 0).
- Expected: "Subject id out of bounds" / "Invalid DAA file".
- Suggested fix: check `subject_id < ref_name_.size()` when decoding a record.

The port reports "Subject id out of bounds." (`src/data/daa.rs`).

### DIAMOND-B029: DAA with an invalid `mode` crashes `view`
- Type: validation
- Effect: memory-error
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/output/daa/daa_file.h:121, src/output/daa/daa_record.cpp:84-91
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `view -a file.daa`. Impact: crash (SIGBUS/SIGSEGV)
- Cause: `src/output/daa/daa_file.h:121`. `align_mode = AlignMode(h2_.mode)` accepts any integer. Later code (`daa_record.cpp:84-91`, output printers) assumes 2, 3 or 4.
- Reproduction (common setup, with `x.daa` from DIAMOND-B028):
  `python3 -c "import struct; d=bytearray(open('x.daa','rb').read()); struct.pack_into('<i',d,64,100); open('mode100.daa','wb').write(d)"; diamond view -a mode100.daa -o out.tsv`
- Observed (upstream 2.1.24): exit 138 (also with mode 0). Earlier testing on another DAA file gave SIGSEGV with mode 0, -1, 3, 100 and INT_MAX.
- Expected: "Invalid DAA file: unsupported alignment mode".
- Suggested fix: validate `h2_.mode` against the known `AlignMode` values when opening the file.

The port rejects an invalid mode (round 1).

### DIAMOND-B030: Corrupt DAA alignment records crash `view` (transcript letters and other unchecked fields)
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/basic/packed_transcript.h:72-75, src/basic/match.h:347-365, src/output/sam_format.cpp:59,68
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `view -a file.daa` in tabular, pairwise and SAM formats. Impact: crash (SIGABRT/SIGSEGV/SIGBUS) or garbage output
- Cause: packed transcript letters (`src/basic/packed_transcript.h:72-75`, `letter() = code & 63`) index the 26-entry alphabet unchecked in `src/basic/match.h:347-365` and `src/output/sam_format.cpp:59,68`. Subject ids are also unchecked (DIAMOND-B028).
- Reproduction (common setup, with `x.daa` from DIAMOND-B028): seeded random byte corruption of the record area:
```sh
python3 - <<'EOF'
import random, subprocess, collections
src = open('x.daa', 'rb').read(); random.seed(1); res = collections.Counter()
for n in range(100):
    b = bytearray(src)
    for _ in range(random.choice([1, 2, 4, 8])):
        p = random.randrange(2448, len(b)); b[p] = random.randrange(256)
    open('mut.daa', 'wb').write(b)
    for fmt in (['6', 'qseqid', 'sseqid', 'sseq', 'btop'], ['0'], ['101']):
        res[subprocess.run(['diamond', 'view', '-a', 'mut.daa', '-o', 'mut.out', '-f'] + fmt,
                           capture_output=True).returncode] += 1
print(dict(res))
EOF
```
- Observed (upstream 2.1.24): `{0: 111, 1: 21, -6: 149, -11: 16, -10: 3}`: of 300 `view` runs, 149 ended in SIGABRT, 16 in SIGSEGV and 3 in SIGBUS (exact counts depend on the DAA contents). On a different DAA, 29 of 60 mutants crashed (SIGSEGV, SIGBUS or SIGABRT), and others printed letters taken from beyond the alphabet string.
- Expected: "Invalid DAA file" for every corrupt record.
- Suggested fix: validate each decoded edit operation (letter < alphabet size, op code valid) and each subject id while reading a record.

The port rejects letters outside of the alphabet when a record is decoded (round 1).

### DIAMOND-B031: `getseq` keeps printing empty records after end of file
- Type: logic (CWE-835)
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/data/sequence_file.cpp:402-403, src/data/dmnd/dmnd.cpp:413-421
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `getseq -d db` on a truncated database, or one whose header `sequences` count is too large. Impact: resource exhaustion (effectively unbounded output)
- Cause: `src/data/sequence_file.cpp:402-403` loops `for (n = 0; n < sequence_count(); ++n) read_seq(...)`. `DatabaseFile::read_seq` (`src/data/dmnd/dmnd.cpp:413-421`) ignores end of file and returns empty sequences.
- Reproduction (common setup):
  `python3 -c "import struct; d=bytearray(open('db.dmnd','rb').read())[:400]; struct.pack_into('<Q',d,16,10**9); open('eof.dmnd','wb').write(d)"; timeout 5 diamond getseq -d eof.dmnd | wc -c`
- Observed (upstream 2.1.24): hundreds of MB of `>\n\n` records within 5 s (457 MB in one run), still running when killed.
- Expected: "Unexpected end of file".
- Suggested fix: make `read_seq` throw when the leading byte or the 0xff delimiter cannot be read.

The port reports an error when the file ends before `sequences` records were read (round 1).

### DIAMOND-B032: Out-of-alphabet residue codes in a `.dmnd` crash searches and make `getseq` print bytes from beyond the alphabet
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/basic/sequence.h:120-162, src/basic/value.h:74,127, src/data/sequence_file.cpp:417
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: FZ-1 (round 4)

`getseq`:

- Affects: `getseq` on a corrupt `.dmnd`. Impact: wrong output (garbage, including NUL bytes)
- Cause: `src/basic/sequence.h:120`. `value_traits.alphabet[data_[i] & LETTER_MASK]` with `LETTER_MASK = 31` (`basic/value.h:74`), but the alphabet has only 26 entries, so codes 26-31 read past its end. It is reached from `src/data/sequence_file.cpp:417`.
- Reproduction (common setup): set the second residue of the first sequence (byte 98) to 26..31:
  `python3 -c "d=bytearray(open('db.dmnd','rb').read()); d[98]=27; open('bad.dmnd','wb').write(d)"; diamond getseq -d bad.dmnd | sed -n 2p | cut -c1-4 | od -c`
- Observed (upstream 2.1.24): exit 0. Codes 26..31 print as `\0`, `U`, `O`, `-`, `\0`, `A`.
- Expected: an error (or 'X') for residue codes >= 26.
- Suggested fix: validate residue codes when reading `.dmnd` sequences (one compare per letter on the `getseq` path).

Searches:

- The .dmnd loader does not check residue codes; `sequence.h:120-162`/`value.h:127` index the alphabet with them. A database with one byte set to 26..127 makes blastp crash with SIGSEGV for every output format (code 200: "Traceback error."). The port rejects such files when the sequences are read.

### DIAMOND-B033: Huge size fields in `.dmnd` headers give "Error: vector" or try to allocate terabytes
- Type: validation (CWE-770)
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/data/dmnd/dmnd.cpp:190, src/legacy/dmnd/compact_array.h:40-42
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: opening damaged `.dmnd` files (taxonomy loading). Impact: misleading error / resource exhaustion
- Cause: `src/data/dmnd/dmnd.cpp:190` → `src/legacy/dmnd/compact_array.h:40-42` (`data_(data_size)` from `header2.taxon_array_size`). Similarly, `ref_header.sequences` sizes the `TaxonList`. Neither is checked against the file size.
- Reproduction (taxonomy database `tdb.dmnd` from DIAMOND-B027):
  `python3 -c "import struct; d=bytearray(open('tdb.dmnd','rb').read()); struct.pack_into('<Q',d,72,2**64-1); open('taxmax.dmnd','wb').write(d)"; diamond blastp -q q.faa -d taxmax -o out.tsv --outfmt 6 qseqid staxids`
- Observed (upstream 2.1.24): "Opening the database... Error: vector" (exit 1). With `taxon_array_size = 2^40` the process hung or was killed instead.
- Expected: "Invalid database file" before attempting the allocation.
- Suggested fix: check `offset + size <= file length` for every header-declared section before allocating.

The port bounds header sizes by the file length (round 1).

### DIAMOND-B034: A huge `db_seqs_used` in a DAA header is used as an allocation size
- Type: validation (CWE-770)
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/output/daa/daa_file.h
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: DAA files in `view`. Impact: misleading error / resource exhaustion
- Cause: `db_seqs_used` sizes the subject-name vectors in `src/output/daa/daa_file.h`, and is not checked against the file size.
- Reproduction: `struct.pack_into('<Q',d,32,2**61)` on `x.daa` of DIAMOND-B028, then `diamond view -a ...`.
- Observed (upstream 2.1.24): "Loading subject IDs... Error: vector".
- Expected: an error for an invalid file before attempting the allocation.
- Suggested fix: as in DIAMOND-B033.

The port reserves at most 2^20 entries and grows the vectors as records are read (`src/data/daa.rs`).

### DIAMOND-B035: `greedy-vertex-cover` aborts without a message on malformed edge files
- Type: error-handling (CWE-248)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/tools/greedy_vertex_cover.cpp:112-118,142
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `greedy-vertex-cover --edges` with an unknown ID, too few fields, or non-numeric coverage/evalue fields. Impact: crash (SIGABRT)
- Cause: `src/tools/greedy_vertex_cover.cpp:112-118`. `Tokenizer >>` and `acc2oid.at(...)` throw inside the per-line callback, which `Util::Tsv::File::read` (`:142`) runs on worker threads. The uncaught exception reaches `std::terminate`.
- Reproduction:
```sh
printf 'n0\nn1\n' > map.tsv
printf 'n0\tn1\t90\t90\t1\n' > e_ok.tsv     # works
printf 'n0\tn5\t90\t90\t1\n' > e_unk.tsv    # unknown id
printf 'n0\tn1\n' > e_few.tsv               # too few fields
for e in e_ok e_unk e_few; do diamond greedy-vertex-cover -d map.tsv --edges $e.tsv -p 1 -o out.tsv; echo rc=$?; done
```
- Observed (upstream 2.1.24): `e_ok` rc 0. `e_unk`, `e_few` and `n0 n1 abc xyz q`: rc 134, no error text.
- Expected: "Error: Unknown sequence id n5" / "Missing fields in input line", exit 1.
- Suggested fix: catch exceptions in the worker callback, store the first one, and rethrow it on the main thread after joining.

The port prints `Error: <message>` and exits 1 (round 1).

### DIAMOND-B036: External clustering with no seeds divides by zero
- Type: validation (CWE-369)
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/cluster/external/pair_table.cpp:43-44, src/cluster/external/volume.h:155-169
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `linclust -d VOLUME_LIST --parallel-tmpdir DIR` when every sequence is shorter than the seed shape. Impact: crash on x86-64 (SIGFPE, not tested); undefined behaviour on arm64 (result 0)
- Cause: `src/cluster/external/pair_table.cpp:43-44`. `seed_table.max_buckets(...)` (`volume.h:155-169`) returns 0 for an empty seed table, then `div_up(config.threads_, 0)`.
- Reproduction: `printf '>a\nMKV\n' > one.faa; echo "$PWD/one.faa 1" > vols.txt; mkdir -p ptmp out; diamond linclust -d vols.txt -p 2 --parallel-tmpdir ptmp -o out/o --log`
- Observed (upstream 2.1.24, arm64): `diamond.log` shows "Building pair table. Concurrent buckets=0 Workers per bucket=0". The output is correct (`a a`) and the exit code is 0 only because arm64 integer division by zero returns 0.
- Expected: no division by zero; each sequence becomes its own representative.
- Suggested fix: skip the pair-table stage when the seed table has no records (or use `max(concurrent_buckets, 1)`).

The port gives the trivial clustering (round 1).

### DIAMOND-B037: OID ranges in the volume list of external clustering are not checked (hang, unbounded allocation, duplicated output)
- Type: validation
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/cluster/external/volume.h:88-111
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

Three symptoms of the same missing check were listed separately before.

Hang, when a range lies beyond the records of the volume:

- Affects: `linclust -d VOLUME_LIST` with explicit `oid_begin oid_end`. Impact: hang
- Cause: `src/cluster/external/volume.h:88-111`. Explicit OID ranges are accepted without checking `oid_end - oid_begin == record_count` or that the ranges cover `0..N-1`.
- Reproduction (common setup): `echo "$PWD/db.faa 20 100 120" > vols.txt; mkdir -p ptmp out; timeout 30 diamond linclust -d vols.txt -p 2 --parallel-tmpdir ptmp -o out/o`
- Observed (upstream 2.1.24): killed by timeout (124), no output. In an earlier run it was stuck at "Building output (round 2). Bucket=1/256".
- Expected: "Invalid volume list: OID range does not match record count".
- Suggested fix: validate the volume list when reading it (contiguous, non-overlapping ranges starting at 0, with `oid_end - oid_begin == record_count`).

Unbounded allocation, with a huge `oid_end`:

- Affects: `linclust -d VOLUME_LIST`. Impact: resource exhaustion
- Cause: `src/cluster/external/volume.h:109` (`max_oid_` taken from the untrusted `oid_end`), which then sizes the representative/mapping vectors.
- Reproduction (common setup; warning: this allocates about 24 GB): `echo "$PWD/db.faa 20 0 3000000000" > vols.txt; diamond linclust -d vols.txt -p 2 --parallel-tmpdir ptmp -o out/o`
- Observed (upstream 2.1.24): grows to tens of GB at "Reading assignments...", killed by timeout.
- Expected: rejected by the volume-list validation.
- Suggested fix: as above.

Duplicated cluster assignments, with overlapping ranges:

- Affects: `linclust -d VOLUME_LIST`. Impact: wrong output
- Cause: `src/cluster/external/volume.h:88-111`. Overlapping OID ranges are accepted.
- Reproduction (common setup): `printf "$PWD/db.faa 20 0 20\n$PWD/db.faa 20 0 20\n" > vols.txt; mkdir -p ptmp out; diamond linclust -d vols.txt -p 2 --parallel-tmpdir ptmp -o out/o; cat out/* | sort | uniq -d | head`
- Observed (upstream 2.1.24): exit 0 and 40 output lines for 20 sequences. Every assignment (`s0 s0`, ...) appears twice.
- Expected: an error for overlapping ranges.
- Suggested fix: as above.

The port requires ranges that are contiguous from OID 0 and match the record counts (round 1).

### DIAMOND-B038: `--mp-init` keeps the work lists of an earlier run in `--parallel-tmpdir`
- Type: logic
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/run/double_indexed.cpp:640-669
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: SS-1 (round 13)

Not reproducible with the macOS build, whose multiprocessing does not run (`join_path` writes `ptmp\align_todo_000000` into the working directory, see DIAMOND-B058; the workers hang). The port mirrored the code and showed the symptom before its fix in round 13. A fresh, uninterrupted run is byte-identical to before.

- Cause: `--mp-init` writes only the `align_todo_<q>` lists and removes nothing.
- Effects (port before round 13, same structure), together with DIAMOND-B039: (1) `--mp-init` again in the directory of a completed run, then workers: the done lists already hold every chunk, the count after a push never equals the chunk count, no join runs, and the workers exit 0 with an empty output file. (2) After a run killed mid-way, `--mp-init` and two workers: the stale entries make the count reach the chunk count early, the join starts while another worker rewrites `ref_block_*`, and fails with "failed to fill whole buffer" (or, with other timing, could read a partial block).
- Suggested fix: `--mp-init` clears the work lists and block files of an earlier run. The port does.

### DIAMOND-B039: The multiprocessing join starts on a line count, not on the set of finished chunks
- Type: logic
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/run/double_indexed.cpp:370-374
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: SS-1 (round 13)

Not reproducible with the macOS build, whose multiprocessing does not run (`join_path` writes `ptmp\align_todo_000000` into the working directory, see DIAMOND-B058; the workers hang). The port mirrored the code and showed the symptom before its fix in round 13. A fresh, uninterrupted run is byte-identical to before.

- Cause: `done->push(buf, size_after_push); if (size_after_push == n_partition_chunks) join_work->push("TOKEN")`.
- Effects (port before round 13, same structure): a chunk redone after `--mp-recover` (a worker killed between pushing to the done list and removing its in-progress entry) is counted twice, so the join starts one chunk early. Stale entries of an earlier run have the effects described in DIAMOND-B038.
- Suggested fix: start the join when the distinct chunk ids are complete. The port does.

### DIAMOND-B040: A chunk interrupted in a multiprocessing run is lost without a message
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/run/double_indexed.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: SS-1 (round 13)

Not reproducible with the macOS build, whose multiprocessing does not run (`join_path` writes `ptmp\align_todo_000000` into the working directory, see DIAMOND-B058; the workers hang). The port mirrored the code and showed the symptom before its fix in round 13. A fresh, uninterrupted run is byte-identical to before.

- Effects (port before round 13, same structure): a worker killed while searching a chunk leaves it in `align_wip_<q>`; the other workers finish with exit 0 and that query block has no output, with no message.
- Suggested fix: report query blocks left with interrupted chunks (`--mp-recover` already requeues them). The port does.

### DIAMOND-B041: `--mutual-cover` > 100 reaches `bit_length(0)`
- Type: validation
- Effect: none
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: src/search/hamming/kernel_mutual_cov.h:117, src/search/hamming/hit_field.h:46
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `cluster --mutual-cover 200`. Impact: undefined behaviour (no visible failure; the value is accepted silently)
- Cause: `src/search/hamming/kernel_mutual_cov.h:117` calls `work_set.hits.init(ss, ss)` with an empty seed set, then `src/search/hamming/hit_field.h:46` evaluates `bit_length(0)` = `64 - clz(0)`. The `std::max(..., 8)` hides the result in practice. Coverage values > 100 are not rejected (`cluster -d db.faa --mutual-cover 200` exits 0).
- Suggested fix: reject coverage options outside 0..100. Use `bit_length(max(max_target, 1))`.

The port uses `bit_length(max(max_target, 1))` (`src/search/hamming.rs`). It does not reject values above 100.

### DIAMOND-B042: `interpret_number` float-to-int conversion is undefined for huge values; negative limits accepted
- Type: numeric
- Effect: none
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: src/util/string/string.cpp:127
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `-M/--memory-limit` and other size options. Impact: undefined behaviour
- Cause: `src/util/string/string.cpp:127`. `int64_t(n * mult)` is UB when the product exceeds `INT64_MAX` (e.g. `-M 1e300T`). Negative values are also accepted: `cluster -d db.faa -M -1G` runs normally.
- Suggested fix: reject non-finite, negative or out-of-range products.

The port rejects negative and non-finite sizes, and those of 2^63 bytes or more, in `interpret_number_bytes` (`src/util/string.rs`), which reads all options of this kind: `--memory-limit` in searches, clustering, `realign` and `reassign`, and `--linclust-chunk-size`. `reassign` and `recluster` do not use the latter, but check it too.

### DIAMOND-B043: Custom matrices containing -128 or asymmetric minima corrupt the biased 8-bit tables (x86 AVX2)
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/stats/score_matrix.cpp:77-84,168
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--custom-matrix` on x86 AVX2 builds. Impact: wrong output
- Cause: `src/stats/score_matrix.cpp:168`. `bias_((char)(-low_score()))` overflows for a minimum of -128. `low_score()` (`:77-84`) scans only `j > i`, so an asymmetric matrix with a lower minimum below the diagonal gets too small a bias, and `matrix8u_` entries wrap.
- Suggested fix: compute the bias over the full matrix in `int`, and reject matrices whose range does not fit the 8-bit biased tables (or route them to 16-bit kernels).

The port computes the bias over the full residue block and rejects scores of -128 (round 1).

### DIAMOND-B044: Composition-based score corrections wrap in `int8_t` on non-AVX2 paths
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/dp/score_profile.cpp:59-69
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: profiles with CBS. Impact: wrong output (only with large custom-matrix scores)
- Cause: `src/dp/score_profile.cpp:59-69`. `score += cbs[i]` (scalar) and `scores += Sv(cbs + i)` wrap on overflow, whereas the AVX2 path saturates.
- Suggested fix: use saturating addition everywhere.

The port saturates on every CPU (round 1).

### DIAMOND-B045: Composition-based score corrections skip ambiguous letters only on AVX2 CPUs
- Type: portability
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/dp/score_profile.cpp:52-69
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-30); reported: unknown
- Port: fixed

- Affects: `--comp-based-stats` 1-4 (any mode that passes a CBS vector to the long score profile, e.g. the gapped filter) with X, B, Z, J, `*` or other ambiguous letters in the subject. Impact: output depends on the CPU's SIMD tier
- Cause: `src/dp/score_profile.cpp:52-69`. The `ARCH_ID == 2` (AVX2) specialization of `make_profile` adds the correction only to rows `l < TRUE_AA`; the scalar loop used by the SSE4.1, NEON and generic builds adds it to every row. The same binary therefore builds different profiles, and can report different scores and hits, on an AVX2 CPU and on an older or non-x86 one. Upstream AVX2 is not runnable on this host, so the difference is shown from the source only.
- The port applies the correction to every row on every CPU, including AVX2 (owner decision, AUDIT_DECISIONS.md "CBS for ambiguous letters on every CPU"; like `ORDER_CHANNELS`, which fixes the full-matrix order for every level). Output on non-AVX2 hosts is unchanged; on AVX2 hosts it now equals them and no longer equals upstream's AVX2 build where an ambiguous row's profile score matters.
- Suggested fix: apply CBS to the same rows in every build.

### DIAMOND-B046: Gapped-filter diagonal scores saturate at 255 only in SIMD builds
- Type: portability
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/scan_diags.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-30); reported: unknown
- Port: fixed

- Affects: the gapped filter (`--sensitive` and above, or `--gapped-filter-evalue`) with a matrix whose diagonal runs pass 255 inside the filter window, e.g. a `--custom-matrix` with +-127 scores. Impact: output depends on the build's SIMD tier
- Cause: `src/dp/scan_diags.cpp`. `scan_diags64/128` accumulate in saturating `int8_t` lanes biased by `SCHAR_MIN` in the SSE4.1, AVX2 and NEON branches (a local score in 0..=255) and in unbounded `int` in the generic `#else` branch. The same window then scores up to 255 in one build and higher in the other, so `diag_alignment` passes different scores to the stage-1/2 cutoffs.
- Seen with upstream 2.1.24 arm64 (NEON): the long `e1` proteins with a +-127 identity matrix, `--gapopen 200 --gapextend 20 --sensitive` report no hits (the saturated windows never pass the cutoff); the port at `DIAMOND_SIMD=generic` followed the generic branch and reported 53.
- The port uses the saturating SIMD arithmetic at every level, including the generic one, so its output no longer depends on `DIAMOND_SIMD` and equals the production (SIMD) builds.
- Suggested fix: use the same arithmetic in every build.

### DIAMOND-B047: Truncated zstd input is accepted as complete
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/util/io/zstd_stream.cpp:105,127
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `.zst` FASTA input. Impact: wrong output
- Cause: `src/util/io/zstd_stream.cpp:105` sets `eos_ = true` at end of input even mid-frame. The truncation check at `:127` is commented out (`//throw runtime_error("truncated zstd stream (need more input)")`).
- Suggested fix: restore the throw when input ends while a frame is incomplete.

The port reports an error (round 1).

### DIAMOND-B048: Sequences of 2^31 letters or more are truncated by `int`/`uint32` casts
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/data/dmnd/dmnd.cpp:248,328,667
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `makedb` and searches with extremely long sequences. Impact: wrong output / undefined behaviour
- Cause: `src/data/dmnd/dmnd.cpp:248` (`uint32` length in the position array), `:328` (`MurmurHash3_x64_128(seq.data(), (int)seq.length(), ...)`), `:667` (`(Loc)seq.size()`). `SequenceSet::length()` returns `int`.
- Suggested fix: reject sequences longer than `INT32_MAX` (or a lower practical cap) when they are loaded.

The port rejects longer sequences when they are loaded (round 1).

### DIAMOND-B049: `radix_cluster_read` passes `sizeof(T)` as an element count and ignores short reads
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/cluster/external/radix_sort.h:38,101, src/util/io/deserializer.h:118-121
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: external clustering (`linclust` with a volume list) when a bucket exceeds the memory limit and is radix-clustered. Impact: memory corruption / wrong output
- Cause: `src/cluster/external/radix_sort.h:38`. `in.read(&x, sizeof(T))` resolves to `Deserializer::read(T* ptr, size_t count)` (`src/util/io/deserializer.h:118-121`), which reads `count * sizeof(T)` bytes, i.e. `sizeof(T)^2` bytes into one stack object. The returned count is also discarded, so a truncated volume would re-use stale data. This path is only taken when `data_size > job.mem_limit` (`radix_sort.h:101`). It was not triggered with a 20-sequence test even with `-M 1K`.
- Suggested fix: `in.read(&x)` (the single-object overload, which throws `EndOfStream` on a short read).

In the port a short read is an error (round 1, "External clustering temp volumes").

### DIAMOND-B050: `InputBuffer` ignores short reads of volume files
- Type: error-handling (CWE-252)
- Effect: wrong-result
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/cluster/external/input_buffer.h:45
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: external clustering. Impact: wrong output on truncated or damaged temporary files
- Cause: `src/cluster/external/input_buffer.h:45`. The return value of `in.read(&data_[oid_begin], record_count)` is ignored, so missing records stay value-initialised (OID 0, length 0).
- Suggested fix: compare the returned count with `record_count` and throw on mismatch.

In the port a short read is an error (round 1, "External clustering temp volumes").

### DIAMOND-B051: Data race in external clustering `compute_closure`
- Type: concurrency (CWE-362)
- Effect: none
- Trigger: option
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: src/cluster/external/cluster.cpp:49-62
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: external clustering with more than one thread. Impact: undefined behaviour (data race)
- Cause: `src/cluster/external/cluster.cpp:49-62`. Worker threads read `rep[r]` for arbitrary `r` while other threads write `rep[i]` in their own partitions, with plain (non-atomic) `uint64_t` accesses.
- Suggested fix: use `std::atomic<uint64_t>` (relaxed) or a two-pass scheme.

The port uses relaxed atomics (`src/cluster/external/cluster.rs`).

### DIAMOND-B052: Cascaded clustering reads `Search::Config::current_ref_block` uninitialized
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: src/run/config.h:142, src/run/config.cpp:44, src/run/double_indexed.cpp:707
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: cascaded clustering. Impact: undefined behaviour
- Cause: `src/run/config.h:142` declares `int current_ref_block`, which the `Config()` constructor (`src/run/config.cpp:44`) does not initialise. It is read in many places (`align/extend.cpp:144`, `search/hamming/stage1_2.cpp:40`, `align/output.cpp:81`). The audit of the cascaded path found a code path that reads it before assignment. Not confirmed with a sanitizer.
- Suggested fix: initialise it to 0 in the constructor.

Found again in round 3, where the effect was seen:

- `run/double_indexed.cpp:707` evaluates `keep_target_id` (which reads `current_ref_block`) before the reference loop assigns it, so whether queries are length-sorted (and therefore cluster assignments) depends on uninitialized memory; outputs differ between thread counts and super-blocks.

Checked on 2027-01-02 with two builds of upstream 2.1.24 that differ only in the initial value: with 1, all 18 clustering cases of `VALIDATION_RESULTS.md` equal the port; with 0, 13 of them differ, default `cluster` included. The unchanged build differs from both in 5 cases.

The port defines the value as 1 in every round, which reproduced the upstream output on the inputs of round 2. Small differences remain on other inputs, for which upstream disagrees with itself (rounds 2, 3 and 5).

### DIAMOND-B053: `FileStack::pop` returns a fragment for an unterminated or over-long last line
- Type: logic
- Effect: wrong-result
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/util/parallel/filestack.cpp:188-221
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: multiprocessing work queues (`--multiprocessing`, `--parallel-tmpdir`). Impact: wrong output
- Cause: `src/util/parallel/filestack.cpp:188-221`. For a file `abc` without a trailing newline, `end = 0` and `line_size = 1`, so it pops `"a"` and truncates the file to `"ab"`. A last line longer than `max_line_length` returns only its tail and leaves the head behind as a bogus line.
- Suggested fix: treat a missing trailing newline as an end-of-line, and fail on lines longer than `max_line_length`.

The port returns an unterminated last line whole; a line longer than the maximum is an error (round 1).

### DIAMOND-B054: TSV string fields longer than 2 GiB corrupt the table
- Type: integer (CWE-197)
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/util/tsv/table.cpp:115, src/util/tsv/record.h
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: TSV-processing commands. Impact: wrong output / crash
- Cause: `src/util/tsv/table.cpp:115`. `push((int32_t)s.length())` truncates the field length, and readers in `util/tsv/record.h` reinterpret it as `int32`.
- Suggested fix: reject fields longer than `INT32_MAX`.

The port rejects longer fields (round 1).

### DIAMOND-B055: `Table::push_back` leaves a partial record after "Missing fields in input line"
- Type: error-handling
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/util/tsv/table.cpp:95-112
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: TSV tables when a caller catches the exception and continues. Impact: wrong output / out-of-bounds read
- Cause: `src/util/tsv/table.cpp:95-112`. Field data and `limits_` are appended before the "Missing fields" / conversion exception is thrown, and nothing is rolled back.
- Suggested fix: remember `data_.size()`/`limits_.size()` on entry and restore them on error.

The port rolls back a failed line (round 1).

### DIAMOND-B056: BLAST database: non-monotonic `.pin` offsets underflow sequence lengths
- Type: integer (CWE-191)
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/data/blastdb/psq.cpp:85
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: BLAST-database input (`-d` pointing to a BLAST db). Impact: wrong output / out-of-bounds read
- Cause: `src/data/blastdb/psq.cpp:85`. `sequence_index[oid + 1] - sequence_index[oid] - 1` underflows when consecutive offsets are equal or decreasing. The `.pin` index is not validated when it is loaded. (Not tested: this build has no BLAST-db support.)
- Suggested fix: validate that the header and sequence offsets in `.pin` are strictly increasing when loading it.

The port rejects non-monotonic offsets (round 1).

### DIAMOND-B057: `--target-indexed` with a missing or mismatched `.seed_idx` hangs
- Type: error-handling
- Effect: hang
- Trigger: environment
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/data/seed_set.cpp:129-130, src/run/double_indexed.cpp:179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: PM-6 (round 25)

- Affects: `blastp/blastx --target-indexed`. Impact: hang
- Reproduction: `diamond makedb --in db.faa -d db; diamond blastp -q q.faa -d db --target-indexed -o out.tsv` (no `makeidx` run), or run `makeidx` with different `--shape-mask`/sensitivity than the search.
- Observed (upstream 2.1.24): never finishes. Expected: an error that the seed index is missing or incompatible.

An index with a different number of shapes was traced in round 25. The other cases were not traced, but the index is opened in the same constructor:

- Cause: `HashedSeedSet(const string&)` throws "Index has a different number of shapes." (`data/seed_set.cpp:129-130`), constructed at `run/double_indexed.cpp:179` while worker and I/O threads are running. The process never exits.
- Verified (round 25): `makedb` + `makeidx -p 1` with the default shapes, then `blastp --target-indexed -c1 --sensitive -p 1` sleeps until `timeout` kills it (30 s real, 0 s user, no output). The port exits at once with `Error: Index has a different number of shapes.`, rc 1. The default sensitivity works in both.

The port reports an error at once.

### DIAMOND-B058: `join_path` uses a backslash on macOS (Apple clang does not define `__unix`)
- Type: portability
- Effect: hang
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/parallel/multiprocessing.cpp:75
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `--multiprocessing --parallel-tmpdir` and other parallel work-queue files on macOS. Impact: hang / wrong files
- Cause: `src/util/parallel/multiprocessing.cpp:75` `join_path` chooses the separator with `#ifdef __unix`; Apple clang defines `__unix__`/`__APPLE__` but not `__unix`.
- Observed: files literally named `pt\align_todo_000000` are created in the current directory and the worker hangs.
- Suggested fix: test `_WIN32` for the backslash case instead.

The port chooses the separator by `cfg(unix)` (`src/util/parallel/multiprocessing.rs`).

Found in audit round 2.

### DIAMOND-B059: Duplicate edges in `greedy-vertex-cover` over-count neighbours
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/algo/greedy_vertex_cover.cpp:53
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Cause: `neighbor_count` swaps two iterators rather than the elements they point to, so duplicate `(a,b)` pairs are counted wrongly and the cover can differ from the intended algorithm.
- Reproduction: an edge file containing the same pair twice; compare with the deduplicated file — the result should be identical but is not.

The port swaps the elements (round 2).

Found in audit round 2.

### DIAMOND-B060: Taxonomy: descending taxids in names.dmp/nodes.dmp shrink the lookup tables
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: src/data/taxonomy_nodes.cpp:51,53, src/data/taxonomy.cpp:72
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

Upstream uses `resize(taxid + 1)` per row (shrinks on a smaller later taxid). This silently produces wrong names/lineages.

In the port the tables only grow (round 2).

Found in audit round 2.

### DIAMOND-B061: Taxonomy: taxids above 2^31 wrap
- Type: integer (CWE-197)
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: src/data/blastdb/taxdmp.h:39-72
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

Upstream parses taxids as int64 then casts to int32 (4294967306 becomes 10). This silently produces wrong names/lineages.

The port rejects taxids outside of 32 bits (round 2).

Found in audit round 2.

### DIAMOND-B062: Recursive `.pal` alias overflows the stack
- Type: validation (CWE-674)
- Effect: crash
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/data/blastdb/pal.cpp:72,162
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- `pal.cpp` recurses into nested aliases without a depth or visited check; `DBLIST "self"` in self.pal crashes.

The port limits the nesting depth to 32 (round 2).

Found in audit round 2.

### DIAMOND-B063: arm64 popcount reads an uninitialized value
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/data_structures/bit_vector.h:59-77
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OP-4 (round 11)

- On arm64 the bit-count helper double-counts/reads uninitialized data, giving wrong filtered-sequence counts and `blocked_processing` decisions (logged statistics unreliable).
- Cause: `util/data_structures/bit_vector.h:59-77`: the NEON `one_count` leaves `acc` uninitialized, loads two words while stepping one (double counting) and skips the last two words. The count feeds `run/double_indexed.cpp:415-416` (`blocked_processing = target->seqs().size() < db_seq_count`) and the log line at :879; it is also used at `cluster/cascaded/cascaded.cpp:163`.
- Visible effect (round 11, OP-4, verified on upstream arm64 and x86_64): with `--taxonlist`/`--taxon-exclude` the wrong count makes arm64 upstream take the blocked join, which reports every query without hits. `diamond blastp -q qw.faa -d db2.dmnd -f 102 --taxonlist 9` (`work/output-parity`): arm64 upstream logs "Filtered database contains 4261 sequences" (the true count is 1385) and prints `q0 0 0`-style records for the hitless queries (638 bytes); x86_64 upstream logs 1385 and prints 271 bytes, identical to the port. The same extra records appear with `-f 0` ("No hits found"), `-f 5`, `-f 101` (unmapped SAM lines), `-f 6 --unal 1` and blastx. Only arm64 upstream is affected; the port counts correctly on every platform.

### DIAMOND-B064: `realign -M 1K` runs extremely long on small inputs
- Type: resource
- Effect: hang
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- 182 sequences did not finish in 60 s upstream (the port finishes immediately).

Found in audit round 2.

### DIAMOND-B065: JSON output (`-f 104`) is not valid JSON with more than one query
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:704-707, src/output/daa/view.cpp:45-61,88-120
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Cause: `src/output/blast_tab_format.cpp:704-707` writes the record separator only when `hit_num != 0`, so the first record of every query after the first has no comma; a ',' query separator is also written between some join tasks (16+ queries). `view` never writes a query separator (`output/daa/view.cpp`), so there the comma is always missing between queries.
- Observed: `[{...}{...},{...}]`; `json.load` fails. The port writes a comma before every record except the first of the output, in searches, blocked runs and `view`. The chunk files of `--multiprocessing` runs are not complete documents (AUDIT_DECISIONS.md, round 2).

Found in audit round 2.

### DIAMOND-B066: JSON output (`-f 104`): string values are not escaped
- Type: injection (CWE-116)
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:231,438,445,704-733
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OP-1 (round 11)

- Cause: `TabularFormat::print_match` (704-733) opens and closes the quotes and brackets but the field callbacks write raw bytes: `print_title` with `esc = 0` (231/438/445) for qtitle/stitle/salltitles/sallseqid, the qseqid/sseqid/qqual callbacks, and `print_taxon_names` (`data/sequence_file.h:308-321`). `"`, `\` and control characters (tab, ^A, ...) in titles, seqids and FASTQ qualities are written unescaped.
- Reproduction (verified on upstream arm64, round 11): a database with titles `A1 first^AA2 second` (taxids 7 and 10) and `A3 "quoted" back\slash` (unmapped), query title `q "t"`; `diamond blastp ... -f 104 qseqid qtitle sseqid stitle staxids sscinames sskingdoms skingdoms sphylums` prints `"qtitle":"q "t""`, `"stitle":"A3 "quoted" back\slash"`. `json.load` fails. The taxon fields of the same output are in DIAMOND-B067.
- The port (round 11) writes valid JSON (RFC 8259): string bodies escape `"` and `\`, control characters as `\u00XX`, and bytes that are not valid UTF-8 as `\u00XX` (read as Latin-1, so no byte is lost and the document stays UTF-8). Records whose values contain none of these characters and no unmapped taxon field are byte-identical to upstream's (apart from the comma of DIAMOND-B065).

### DIAMOND-B067: JSON output (`-f 104`): taxon lists are malformed
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/sequence_file.h:308-321, src/output/blast_tab_format.cpp:137-139,551-563, src/util/text_buffer.h:267-276
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OP-1 (round 11)

- Cause: `print_taxon_names` opens each quote before the separator, so two names give `["A"",B"]`, and an empty list gives a bare `N/A` (`[N/A]`).
- `skingdoms`/`sphylums` (551-563) call it without the JSON flag: `[K one]`.
- `staxids` (137-139) asks for `,` but `TextBuffer::print(vector, char)` (`util/text_buffer.h:267-276`) ignores its separator: `[7;10]`.
- Observed (verified on upstream arm64, round 11; the run of DIAMOND-B066): `"staxids":[7;10]`, `"sscinames":["Genus a sp1"",sp B"]`, `"skingdoms":[K one]`, `"sscinames":[N/A]`.
- In the port name lists are quoted string arrays (`["Genus a sp1","sp B"]`, names escaped), `staxids` is a numeric array (`[7,10]`), and an unmapped target gives `[]` (upstream's own JSON representation for `slineages`).

### DIAMOND-B068: JSON output (`-f 104`) contains tabular lines for unaligned queries in blocked runs
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp, print_query_intro
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OP-1 (round 11)

- Cause: with a blocked join (`-b`, several reference blocks) and `--unal 1`, `print_query_intro` writes the tabular line of an unaligned query (`q0\t*`) into the JSON (the unblocked search writes nothing for it).
- Observed (round 11), blocked `--unal 1`: `[q0\t*` followed by the records.
- The port does not write the line in JSON.

### DIAMOND-B069: blastx `normalized_bitscore` reads another query's/frame's self score
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/output.cpp:56, src/output/join_blocks.cpp:227, src/data/block/block.cpp:190
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed
- Old ID: OUT-4 (round 2)

- Cause: `src/align/output.cpp:56` and `src/output/join_blocks.cpp:227` call `self_aln_score(query_block_id)` on a table computed per context (6 per query, `src/data/block/block.cpp:190`).
- Observed: the same alignment gets a different value depending on the other queries in the file. The port uses the HSP's own context (`query*6 + frame`).

### DIAMOND-B070: Blocked blastx uses an uninitialized `query_begin` when no coordinate field is requested
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/join_blocks.cpp:254-258, src/output/output_format.cpp:61,80
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

Seen first in `qframe` (round 2):

- Cause: intermediate records store `query_begin` only when the format needs HSP values; the join derives the frame from `query_begin` (0 when absent), e.g. `-3` instead of `-1`.
- Reproduction: `diamond blastx -q q.fna -d db -b 0.00002 -c 3 -f 6 qseqid sseqid qframe bitscore` vs the same with `qstart` added. In round 2 the port matched upstream here, except that it stored the start when `normalized_bitscore` needed the frame; since round 3 it always stores the start.

In `approx_pident` (round 3):

- When no coordinate field is requested, blocked blastx (`-b`/`-c` giving several blocks) decodes the frame from an uninitialized query start, printing wrong `qframe` (and frame-dependent values).

In `corrected_bitscore` (round 4):

- With `-b/-c` giving several blocks and no coordinate field requested, `join_blocks.cpp:254-258` takes the query length from the frame decoded from an uninitialized `query_begin`; 12 of 180 rows were off by 0.1. The port always stores the start, so the blocked result equals the unblocked one.

Found in audit round 2.

### DIAMOND-B071: Stage-2 ungapped filter: saturated byte scores can never pass a cutoff >= 255
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/ungapped_simd.cpp:68-85
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- Cause: `src/dp/ungapped_simd.cpp:68-85` (byte kernels saturate at 255; on arm64/SSE4.1 builds the SIMD result overwrites the scalar one for every batch). With `--ungapped-evalue` small or a custom matrix whose cutoff is >= 255, hits disappear depending on how many subjects share a seed (or always, on arm64).
- The port rescores saturated lanes with the scalar window score when the cutoff is >= 255.

Found in audit round 2.

### DIAMOND-B072: `--custom-matrix` leaves the frameshift penalty uninitialized
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/stats/score_matrix.cpp:159-175, src/basic/config.cpp:841
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Cause: `src/stats/score_matrix.cpp:159-175` (custom constructor never sets `frame_shift_`), `src/basic/config.cpp:841`. `-F N --custom-matrix` runs with an indeterminate penalty. The port uses N.

Found in audit round 2.

### DIAMOND-B073: `merge-daa` merges incompatible files silently
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/daa/merge.cpp:78-112
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `merge-daa`. Impact: wrong output / corrupt file
- The merged file keeps only the first input's header (mode, matrix, gap penalties, Lambda/K, database size). Merging a BLOSUM62 DAA with a BLOSUM45 DAA exits 0 and `view` rescores the second file's rows with BLOSUM62 (wrong bit scores/e-values). Merging blastp with blastx output produces a file on which `view` crashes (SIGBUS).
- Suggested fix: refuse to merge when headers differ.

The port rejects inputs whose mode, matrix, gap penalties, database letters or Lambda/K differ from those of the first input (round 3).

Found in audit round 3.

### DIAMOND-B074: `merge-daa` writes an uninitialized query count
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/daa/merge.cpp:59-75
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- When an input DAA contains no query records, the header's query count is taken from an uninitialized variable (observed 109 instead of 3).

The port counts 0 queries for such a file (`src/output/daa/merge.rs`).

Found in audit round 3.

### DIAMOND-B075: DAA header reward/penalty fields are uninitialized in protein mode
- Type: uninitialized (CWE-457)
- Effect: none
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: src/output/daa/daa_write.cpp:92-93
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Bytes 76–83 of every protein DAA header contain arbitrary values (upstream never sets `match_reward`/`mismatch_penalty` for blastp/blastx).

The port writes 0 (`src/data/daa.rs`).

Found in audit round 3.

### DIAMOND-B076: `--iterate` keeps the subject dictionary of the first round: wrong subjects, or "Dictionary not initialized." with `--global-ranking`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/global_ranking/extend.cpp:158,206-209, src/data/sequence_file.cpp:584-590,605-606
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: SS-2 (round 13)

Wrong subject (round 3):

- With `--iterate`, an alignment is attributed to another target (e.g. `q1_2 r2_3` with r2_3's sequence and length) although its btop matches `r1_3`; without `--iterate` the correct subject is reported.

Failure with `--global-ranking` (round 13), which gave the cause:

- Cause: `src/align/global_ranking/extend.cpp:206-209` calls `cfg.db->init_dict_block(0, db_count, true)` in every round; with `persist=true`, `src/data/sequence_file.cpp:584-590` keeps the block-0 vector sized for round 1's ranked target subset. In round 2, `generate_intermediate_output` (`extend.cpp:158` -> `output.cpp:131`) calls `dict_id` with a larger block id and `sequence_file.cpp:605-606` throws. When the id happens to be in range, the persisted mapping refers to round 1's subset, the root cause of the `--iterate` wrong-subject bug (round 3).
- Reproduction (common setup; verified on upstream arm64, round 13): `diamond blastp -q q.faa -d db -o out.tsv --iterate --global-ranking 20` prints "Aligned 3/20 queries in this iteration", then `Computing alignments... Error: Dictionary not initialized.`, rc 1, empty output. The same with a 2000-query/9000-sequence data set at `-p 2`, single or multiple blocks.
- The port runs every round (rc 0, 20 rows on the common setup; all subjects in the query's family on the larger set, identical at `-p 1/2/4` and across block counts).

### DIAMOND-B077: `--max-hsps` != 1 drops alternative HSPs depending on database contents
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/alt_hsp.cpp:57
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- In `align/alt_hsp.cpp`, a copy constructor resets each target's state when the internal target vector grows, so all but the last few targets get no further HSPs. The number of HSPs reported for a target depends on which other targets are present (2 instead of 18 with two targets; 18 when the target is alone). Visible from about `--evalue 300` upward.

The port continues with every target, which gives the same output as upstream with this bug patched (round 3).

Found in audit round 3.

### DIAMOND-B078: `--global-ranking`: `normalized_bitscore` ignores the self score of the target
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/output/blast_tab_format.cpp:613-614
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

`normalized_bitscore` divides by the query self score only (ignores the target self score used elsewhere).

The port computes the self scores of the ranked targets (`src/commands/global_ranking.rs`).

Found in audit round 3.

### DIAMOND-B079: `--global-ranking`: `full_sseq` contains masking X's
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: src/align/global_ranking/extend.cpp:109,201
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

`full_sseq` contains masking X's. The targets are masked in place before they are extended and printed.

The port prints the letters from before masking (`src/commands/global_ranking.rs`).

Found in audit round 3.

### DIAMOND-B080: SAM output with `blastx -F` reads one letter past the frame
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/output/sam_format.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- A frameshift alignment can end one letter beyond a single frame; the SAM writer reads it out of bounds.

The port clamps a range that ends one letter past the frame (round 3).

Found in audit round 3.

### DIAMOND-B081: blastx -F `sseq` contains a query letter at every frameshift
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:279-286, src/basic/match.h:327-336
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: P2-2 (round 4)

- `blast_tab_format.cpp:279-286` skips only insertions and prints `subject()`, which `match.h:327-336` defines as the query letter for frameshift ops. Each `\`/`/` in the btop adds one spurious letter to `sseq` (65 of 196 rows on a test set at -F 15), so `sseq` no longer equals the aligned subject range. When the frameshift directly follows the last codon of a frame, the letter is read one past the end of the frame. The port skips frameshift ops (`sseq` equals `full_sseq[sstart-1..send]`).

### DIAMOND-B082: blastx -F pairwise/XML read one letter past a frame
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/output/blast_pairwise_format.cpp:64, src/output/xml_format.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: P2-1 (round 4)

- `blast_pairwise_format.cpp:64` and the XML midline compute `score_matrix(query(), subject())` for every op; at a frameshift after the last codon of a frame the query position is the frame length. The score is discarded for non-substitution ops, so the output is correct; the port looks it up only for substitutions.

### DIAMOND-B083: Pairwise (-f 0) truncates coordinates at exact powers of 10
- Type: numeric
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_pairwise_format.cpp:49, src/util/text_buffer.h:259-265
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: P2-5 (round 4)

- `blast_pairwise_format.cpp:49` computes the column width as `max(ceil(log10(s_end)), ceil(log10(q_end)))`, one less than the number of digits at 10/100/1000/...; `TextBuffer::print(unsigned, width)` (`util/text_buffer.h:259-265`) advances only `width` bytes after `snprintf("%*u")`, so the next output overwrites the last digit: `Query  10  TDCKLQLRNVEFDV 59` for a start of 100 (minus-strand blastx HSP). The port prints the full number with the same minimum width.

### DIAMOND-B084: Blocked or iterated searches with `full_sseq` exit with an empty message
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: OD-3 (round 6)

blastx `-F` (round 4):

- `blastx -b 0.00002 -c 1 -F 15 -f 6 qseqid sseqid full_sseq` exits 1 with `Error: ` (no text). The port's output equals the unblocked run.

blastp (round 6):

- `blastp -b 0.00002 -c 1 -f 6 qseqid sseqid full_sseq` (or with `--iterate`) exits 1 with `Error: ` and no text, as for blastx `-F`. The port's output equals the unblocked run.

### DIAMOND-B085: `--ext global` fails with "Traceback error." when a path has a prefix with a negative total
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h:163-179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R4-1 (round 4)

`dp/swipe/banded_swipe.h:163-179` walks back while `score < end_score` and throws unless the walk stops exactly at `end_score`. Semi-global cells are not clamped at 0. So a path whose prefix has a negative total makes the suffix sum overshoot before the origin. This or DIAMOND-B086 aborts the whole run (2 of 60 random queries; plain residues suffice).

The port stops at the first point where the sum equals the end score (the same point when upstream succeeds).

### DIAMOND-B086: `--ext global` fails with "Traceback error." when narrow scores saturate at their minimum
- Type: integer
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h:163-179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R4-1 (round 4)

`dp/swipe/banded_swipe.h:163-179` walks back while `score < end_score` and throws unless the walk stops exactly at `end_score`. Semi-global cells are not clamped at 0. The int8/int16 score vectors saturate at their minimum, so a path through very negative cells is scored too high and can never be reproduced. This or DIAMOND-B085 aborts the whole run (2 of 60 random queries; plain residues suffice).

The port promotes such lanes to the next score width.

### DIAMOND-B087: `--ext global` fails with "Traceback error." on a gap at the edge of the computed region
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h:163-179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R10-RR-2 (round 10)

Found in round 9. The DP gives the edges of the computed region a zero gap boundary (first row, first column, the band's top row, the first row of a lane's own band). So a path can begin with a gap that is never opened: it costs `(n - 1) * gap_extend`, while the walk charges `gap_open + n * gap_extend`. Example: q20_0/t20_7 (`work/score-parity`, `--comp-based-stats 0`). The port now detects the gap reaching the region boundary, accepts the walk when the cost matches, and starts the alignment after the gap, so it reports 237 for every field set. Before, it promoted the lane to the local 32-bit tier and reported 246 with traceback fields. Round 10 (R10-RR-2, verified on upstream arm64 and x86/Rosetta): the round 9 port kept the DP end score, which is `(n - 1) * gap_extend` lower than the printed alignment's score (about 1 in 5 `--ext global` rows of random families; q6/t6_5 printed 81 for an alignment scoring 97). Upstream throws "Traceback error." on every such target, run alone. The port now reports the printed alignment's score (246 for q20_0/t20_7, 97 for q6/t6_5), and semi-global score-only requests run the traceback tiers so every field set reports it. The DP is unchanged, so every target where upstream's walk succeeds keeps upstream's score and alignment, including targets whose optimal path starts with such an unopened gap but whose walk happens to stop at a zero prefix (q14/t14_0: 75 at 6-19/300-313).

### DIAMOND-B088: DAA query letters outside the alphabet print garbage
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/basic/packed_sequence.h:62
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: FZ-2 (round 4)

- `packed_sequence.h:62` unpacks 5-bit codes up to 31 (3-bit up to 7) and the output indexes the alphabet past its end (`...PMS-SYFC...` instead of `...PMSFLYFC...`). The port rejects the record.

### DIAMOND-B089: DAA query_begin beyond the query length crashes view
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/output/daa/daa_record.cpp:74-91
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: FZ-3 (round 4)

- A corrupt HSP record whose query start lies past the query makes `view` crash (SIGSEGV for qseq and -f 100, SIGBUS for other formats). The port rejects the record ("Query sequence index out of bounds.").

### DIAMOND-B090: BLAST .pin offsets are not checked against the .phr/.psq sizes
- Type: validation (CWE-770)
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/data/blastdb/phr.cpp:230, src/data/blastdb/psq.cpp:76
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: FZ-4 (round 4)

- `phr.cpp:230` and `psq.cpp:76` size their read buffers from the index offsets; a 69-byte .pin with a large last offset makes blastp hang holding up to 4 GB. The port rejects offsets beyond the file sizes when the index is loaded.

### DIAMOND-B091: Join workers can call exit() concurrently
- Type: concurrency (CWE-362)
- Effect: none
- Trigger: environment
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: src/output/join_blocks.cpp:345-346
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: US-2 (round 4)

- A join worker that fails prints its error and calls `exit()` from its own thread; two workers failing together (I/O errors on the temporary join files) run `exit()` concurrently, a data race in the C runtime's atexit/stdio teardown. The port serializes the exit with a process-wide lock.

### DIAMOND-B092: arm64 (NEON): the ungapped filter scores seed-masked subject letters as 0
- Type: portability
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: src/dp/score_vector_int8.h:475-489, src/dp/ungapped_simd.cpp:68-87
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: D5-1 (round 5), OF2-4 (round 21)

Scores of letters with the seed-mask bit (round 5):

- The NEON constructor `ScoreVector(unsigned a, int8x16_t seq)` (`dp/score_vector_int8.h:475-489`) does not apply `letter_mask(seq)`; it ANDs the index with 0x8F, which keeps bit 7 (the `SEQ_MASK` seed-mask bit), and `vqtbl1q_s8` returns 0 for such lanes. The SSE4.1/AVX2 constructors (lines 249 and 670) mask. In addition `window_ungapped_best` (`dp/ungapped_simd.cpp:68-85`) calls the SIMD `window_ungapped` unconditionally on aarch64 after the `subject_count < 4` scalar loop, so arm64 always uses the unmasked SIMD result, while x86 uses the masked scalar `ungapped_window` below four subjects.
- Effect: in self-searches (cascaded clustering rounds) the subject letters carry the query block's seed-mask bits, so valid seed hits score too low and are dropped; results depend on the CPU architecture. Repro: `diamond cluster -d repro_pair.faa --approx-id 0 --cluster-steps more-sensitive -p 1` on f197_m4/f197_m0 (33% identity over 312 aa, blastp e-value 3e-23; file `work/determinism/repro_pair.faa`): arm64 upstream gives 2 clusters (window score 51 against cutoff 52), with the mask fixed 1 cluster (score 57); deepclust on a 2,902-protein set differs by 12-35 rows. The port follows the x86 semantics on all platforms.

Found again in round 21, as OF2-4, with a clustering that differs by architecture:

- Cause: `dp/ungapped_simd.cpp:68-87` (`window_ungapped_best`): on aarch64 the scalar branch for fewer than 4 subjects is followed unconditionally by the SIMD `window_ungapped`, whose result is the one kept. The NEON `ScoreVector<int8_t>(unsigned, int8x16_t)` (`dp/score_vector_int8.h:475-487`) looks the subject letters up with `vqtbl1q_s8` after `& 0x8F`, without `letter_mask`, so a letter carrying `SEED_MASK` (0x80) indexes outside the table and scores 0. The SSE4.1/AVX2 constructors (`:249`, `:670`) apply `letter_mask` first, as does the scalar `ungapped_window` (`dp/ungapped_align.cpp:248`). In a self-search (clustering: `config.self`, the query block is the target block), the target letters carry the `SEED_MASK` bits that seed enumeration adds for soft-masked spans (`remove_soft_masking(l, mask_seeds)`, `data/enum_seeds.h:223`, tantan soft masking is the clustering default, `cluster/helpers.cpp:222-223`) and `Search::mask_seeds`/`seed_is_complex_unreduced` (`search/seed_complexity.cpp:61,71`, e.g. seeds with B/J/Z). Normal searches never see the bits on targets (their target block is enumerated with `mask_seeds = false`).
- Reproduction (verified round 21, `work/fix31/m/v/c.faa`, the pair `f2_m2`/`f2_m4` of `work/option-fuzz2/m8/f2.faa`, also `tests/data/round21/selfpair.faa`): `cluster -d selfpair.faa --approx-id 0 --cluster-steps sensitive -p 1`: upstream arm64 keeps two singletons; lldb at `search/stage2.h:119` shows the window score 44 against the cutoff 47, with the target letters `R`,`G` of the only seed window stored as 0x81/0x87 (unmasked score 55). Upstream x86_64 (`work/x86-parity/upx`) clusters them (`f2_m4 f2_m2`), as the port does; on the 5-sequence `f2.faa` arm64 gives centroid `f2_m1`, x86 and the port `f2_m4`. The same mechanism explains the round-17 B/J/Z clustering residual (AUDIT_DECISIONS Round 17 "Clustering with B/J/Z"): on `blastp-parity-final/z/all.faa` upstream arm64 gives 246 clusters, upstream x86 and the port 240 with byte-identical output (also `--cluster-steps default` and `--approx-id 30 --member-cover 50`), and `cluster --tantan-minMaskProb 0.01` on `db2a.faa` (port = x86 upstream, arm64 differs).
- The port scores masked letters by their residue on every architecture (the x86 upstream result). Not changed.

### DIAMOND-B093: `--ext full` with comp-based-stats 2/3 adds the Hauser bias to matrix-adjusted lanes
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/full_swipe.h:166,179
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-3 (round 5)

- `dp/swipe/full_swipe.h:166` builds `CBSBuffer<Sv, Cbs> cbs_buf(composition_bias, qlen, 0)`: channel mask 0 adds the query composition bias to every lane, also to lanes whose target uses a composition-adjusted matrix (`targets.cbs_mask()` at :179 only switches the profile). The banded kernel (`banded_swipe.h:245`, `cbs_mask`) and the traceback (`adjusted_matrix ? m : add_cbs_scalar`) correct only once. With cbs 2/3 (Hauser + matrix adjustment) the full-matrix score/statistics path therefore corrects twice: +~30 bits and different identity/length values on long targets. Shorter targets fail with "Traceback with adjusted matrix not supported". The port masks those lanes as in the other paths.

### DIAMOND-B094: `--swipe` prints approx_pident 0.0 when no identity field is requested
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/swipe_wrapper.cpp:100, src/dp/swipe/full_swipe.h:52-58
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-4 (round 5)

- `dp/swipe/swipe_wrapper.cpp:100` selects the score-only bin when only coordinates are needed (`flag_only(v, COORDS) && !approx_backtrace`), and in that forward-only round `full_swipe.h:52-58` fills `approx_id` only when `carry_over.i1 != 0`; `full_db_align` never computes it, so every row prints 0.0. The port prints the computed value.

### DIAMOND-B095: `cluster -d -` clusters worse from stdin than from the same file
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R5-5 (round 5)

- `cat db.faa | diamond cluster -d - -o out` leaves 14 of 48 members as singletons that the run on the file assigns to representatives (also deepclust and `--cluster-steps faster_lin fast`); the input is read once and the later passes see different data (not traced further). The port copies the stream once and gives the file result.

### DIAMOND-B096: blastx `--lin-stage1` fails with "Error: vector" or crashes
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/block/block.cpp:228
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- `Block::length_sorted` (`data/block/block.cpp:228`) uses the 6N translated sequence indices to read N IDs/`block2oid` entries; blastx `--lin-stage1` stops with "Error: vector" during "Length sorting queries", and with `-F 15` it crashes (SIGSEGV after reaching 1.28 GB RSS). The port rejects the combination ("Option --lin-stage1 is not supported for translated searches (blastx).").

Found in audit round 5.

### DIAMOND-B097: reassign crashes or changes output between runs
- Type: nondeterminism
- Effect: memory-error
- Trigger: default
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- `reassign` on valid input intermittently ends with SIGSEGV and otherwise gives run-to-run different output; on other inputs it fails with "Error: Block::ids()" (from the file, and in our runs mostly also from stdin, where one auditor run gave 48 rows). `realign`/`recluster`/`reassign` with `-d -` crash (SIGSEGV). The port's output is deterministic and equal for file and stream input.

Found in audit round 5.

### DIAMOND-B098: recluster fails with "Error: Block::ids()"
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/block/block.h:54-62
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- `diamond recluster -d db.faa --clusters <upstream cluster output> -p 2` stops with "Computing alignments... Error: Block::ids()" on a 2,902-protein set: `Block::ids()` (`data/block/block.h:54-62`) throws when the block was loaded without titles. The call site was not traced. The port completes (2,902 rows, identical across `-p` and repeats).

Found in audit round 5.

### DIAMOND-B099: `--swipe --iterate` reports every hit once per round
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:261-262, src/search/stage0.cpp:142
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: OD-2 (round 6)

- `run/double_indexed.cpp:261-262` passes the iteration's already-aligned query mask (`query_skip`) only to seed enumeration (`search/stage0.cpp:142` and the seed-set builders). `--swipe` has no seed stage, so each iteration round aligns and writes every query again: on parity-sweep/d1, `--swipe --iterate` gives 617 rows (155 distinct; `--swipe` alone 156 rows) and `--swipe --iterate fast` exactly 2x. The later copies also carry the wrong subject label (the `--iterate` labeling bug, DIAMOND-B076). The port applies the mask in the full-matrix path as well, so `--swipe --iterate` equals `--swipe` (deliberate divergence).

### DIAMOND-B100: `--iterate` with more than one round crashes with `-f 102` and fails with `-f 100`
- Type: logic
- Effect: memory-error
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:491, src/output/join_blocks.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OD-3 (round 6), DF-2 (round 23)

- `blastp --iterate -f 102` ends with SIGBUS (rc 138) and no output (a single-round `--iterate faster -f 102` works); `blastp --iterate -f 100 -o x.daa` (also `--iterate faster`) fails with "Error: Unexpected end of file." and leaves an empty DAA. The iterated join (`run/double_indexed.cpp:491` onward, `output/join_blocks.cpp`) was not traced further. The port writes the `-f 102` output (200 rows on parity2/tax1) and a valid DAA whose `view` equals its `--iterate` tabular output.
- Round 23 addendum (DF-2, verified on upstream arm64): the "Unexpected end of file." outcome is not the only one. `blastp -q q.fa -d db.dmnd --iterate -p 1 -f 100` can exit 0 with a DAA whose records carry wrong scores: `view -f 6 qseqid sseqid evalue bitscore` prints `q2 f29_m1 3.69e-52 179` where the same search with `-f 6` prints `1.38e-157 473`. In a `--fast --iterate -b 0.0005 -c 1` case the viewed bitscores were 20811/20121 and the coordinates shifted (`903 2 901` vs `924 1 921`). With `--taxon-k 2 --iterate -f 100` it ends with SIGSEGV (rc 139); the tabular run of the same search works. In the round 23 DAA fuzzing (54 upstream `--iterate -f 100` runs that exited 0), 37 gave a different DAA from the port. Reproduction: `work/daa-fuzz/repro/it/` (`q.fa` with `data/db.dmnd`; `q108.fa` with `data/tdb.dmnd --taxon-k 2`). The port exits 0 in every case, and its `view` equals its `--iterate` tabular output.

### DIAMOND-B101: `-g` of 2^61 or more wraps the ranking table size and segfaults
- Type: integer (CWE-190)
- Effect: memory-write
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:314
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R6-3 (round 6)

- `run/double_indexed.cpp:314` allocates `new RankingTable(query_seqs.size() * config.global_ranking_targets / align_mode.query_contexts)`; the size_t product wraps (120 x 2^61 = 0 mod 2^64), a too-small table is allocated and written out of bounds: SIGSEGV (rc 139). 2^60 and 2^63-1 give "Error: vector". The port caps the width at the database size and rejects only widths above 2^60-1 ("cannot create std::vector larger than max_size()").

### DIAMOND-B102: realign/recluster/reassign hang on a FIFO `-d`
- Type: logic
- Effect: hang
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R6-4 (round 6), IO-8 (round 19)

- With `-d` a named pipe, the database is opened, read in a metadata pass and then rewound/reopened; the pipe has no writer left, so the reopen or read blocks forever (killed by `timeout 20` for all three commands). The port reads a stream input once into a temporary copy, and its output equals the run from the file.
- Round 19 addendum (IO-8, verified on upstream arm64): `deepclust -d <FIFO>` (plain FASTA) and `cluster -d <FIFO>` fed a gzip file hang the same way (`timeout` rc 124), and `cluster -d - < db.gz` fails with "First line must begin with '>'". The port gives the file result in all three cases (the same stream copy).

### DIAMOND-B103: Byte/word SWIPE kernels wrap large gap penalties
- Type: integer (CWE-197)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/full_swipe.h:156-157, src/dp/swipe/banded_swipe.h:232
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: R7-RR-1 (round 7)

- `dp/swipe/full_swipe.h:156-157` builds `open_penalty(static_cast<Score>(gap_open + gap_extend))` and `extend_penalty(static_cast<Score>(gap_extend))`, and `dp/swipe/banded_swipe.h:232` does the same for the banded kernel, with `Score` = `int8_t` (bin 0) or `int16_t` (bin 1). A custom-matrix run with `gap_open + gap_extend` above 127 (or above 32767 for the word tier) wraps: `--gapopen 250 --gapextend 10` becomes a gap-open cost of 4 in the byte tier, so the score uses a cheap gap. 128..255 wraps negative, every lane saturates and is promoted. Repro `work/round6-review/t_gap3.sh` (custom BLOSUM62 copy, `--swipe`, score-only fields): 1334 rows with garbage scores (q3_1/lowc 151; the true score is 147) and SIGABRT (rc 134) when a traceback field such as `pident` is requested. The port skips every byte/word tier whose lane cannot represent the penalties (`swipe::full_matrix_gaps_fit`; the banded endpoint kernel already marked such lanes overflowed), so score-only, traceback and banded modes all give the exact score (381 rows, 147). Gap penalties that fit the lanes behave as upstream.

### DIAMOND-B104: `blastx -F` prints the masked target in `full_sseq`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/legacy/query_mapper.cpp:275-285, src/run/double_indexed.cpp:121-127,297
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: XP-2 (round 7)

- In frameshift mode the legacy pipeline prints `full_sseq` from the hard-masked target block: `align/legacy/query_mapper.cpp:275-285` passes `metadata.target->seqs()[subject_id]` to `HspContext`, while the normal path (`align/output.cpp:96`) uses `unmasked_seqs()` when present. Frameshift mode disables lazy masking (`run/double_indexed.cpp:297`), so the whole target block is tantan-masked in place (:124-127) after the unmasked copy is taken (:121-122); only the legacy printer ignores that copy. Repro `work/x86-parity/fsseq.sh` (`blastx -F 15 -f 6 qseqid sseqid sstart send full_sseq`): 1 of 47 rows differs, upstream `...ISHTXXXXXXLVSN...`, port `...ISHTVRKLYILVSN...`. Upstream arm64 and x86 print the same X's; without `-F`, or with `--masking 0`, upstream prints the unmasked letters too. The port prints the unmasked subject (`full_sseq` is the subject sequence; the non-frameshift path, DAA and `view` give the unmasked letters).

### DIAMOND-B105: Upstream crashes on write errors on stdout
- Type: error-handling
- Effect: crash
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/io/file_sink.cpp:100-108
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: EP-4 (round 8)

- Cause: `util/io/file_sink.cpp:100-108`. The writer throws `FileWriteException` (after `perror`), and the process then crashes while the stdout owner is torn down or flushed a second time.
- Reproduction: `( trap '' XFSZ; ulimit -f 64; diamond blastp -q q.faa -d db -f 0 -p 2 > out )` gives SIGSEGV (rc 139) after "File too large / Error: Error writing file". With SIGPIPE ignored and `| head -1`, blastp `-f 0` (dmnd db, FASTA db, multi-block) gives rc 139, and `view -f 0` and `cluster` give SIGABRT (rc 134, "Broken pipe" printed twice).
- The port exits with rc 1 and "Error: Error writing file" in every case and leaves no temp files.

### DIAMOND-B106: `view` aborts on a worker exception and prints the message on stdout
- Type: error-handling (CWE-248)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/daa/view.cpp:132-135
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: EP-5 (round 8)

- Cause: `output/daa/view.cpp:132-135` (`catch (std::exception &e) { printf("%s\n", e.what()); std::terminate(); }`).
- Reproduction: `head -c $((SIZE-10)) out.daa > t.daa; diamond view -a t.daa -o x -p 2` gives rc 134 (SIGABRT). The message goes to stdout, so without `-o` it is mixed into the result stream.
- The port exits with rc 1 and "Error: Unexpected end of input." on stderr.

### DIAMOND-B107: cluster reports a temp-file write error as a read error
- Type: error-handling
- Effect: cosmetic
- Trigger: environment
- Input: local
- Severity: low
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: EP-6 (round 8)

- Reproduction: `( trap '' XFSZ; ulimit -f 20; diamond cluster -d db.faa -o cl.tsv -t T -M 1M )`, and the same for deepclust: upstream exits with "Error: Error reading file T/diamond-tmp-XXXX". The failed write is not detected; only the later read fails. No wrong data is used.
- The port reports "Error writing file ..." at the real failure point.

### DIAMOND-B108: Semi-global SWIPE scores depend on the batch and the SIMD width
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: SP-2, SP-3, SP-4, SP-5, R9-RR-2 (round 9)

- Cause: `dp/swipe/banded_swipe.h`. The batch shares one band geometry (`band = max(d_end - d_begin)`, `i1 = min(d_end - 1)`). A lane whose subject starts after column 0 of the shared scan stays active with the SUPER_HARD_MASK letter, and the rows below a lane's own band get only the STRICT_BAND part mask. Semi-global mode has no zero floor (DELTA = 0), so these pre-start and masked cells feed the lane's real cells: the lane inherits decayed boundary values instead of a fresh start, and with composition-based statistics the cbs bonus is added to the SUPER_HARD_MASK substitutions.
- Reproduction (verified on upstream arm64 and x86/SSE4.1, round 9): query q0_0 against t0_7 with `--ext global --comp-based-stats 0 --evalue 10 -f 6 qseqid sseqid score evalue`. t0_7 alone scores 208 (e-value 7.61e-26); next to t0_8 and t0_10 it scores 158 (6.11e-18); next to t0_6 or t0_13, 180 or 187. With `pident` added, upstream stops with "Traceback error." in the first three cases and prints 199 in the others. Data: `work/score-parity/pq1/q0_0.faa`, `sub1/s1..s5.faa`.
- The scores also depend on the lane count (NEON/SSE 16/8 vs AVX2 32/16 lanes), so arm64 and AVX2 builds disagree.
- The reversed (start coordinate) pass of the endpoint DP has the same problem. SP-2: q17_0 with t17_6 and t17_3 (`work/score-parity/sub3`, `--comp-based-stats 0 --masking 0`) reports t17_6 437 in the batch and 506 alone.
- R9-RR-2 (`work/round8-review/qrep`): the query is three copies of a repeat, so the same target gets three HSP bands, and all three run in one batch. The batch effect cuts the later bands from 1849/1848 to 1699/1698, so above the default sensitivity upstream keeps band 1 (1847, qstart 1). At the default sensitivity, with score-only fields, it reports the reversed-pass score 1848 for band 3.
- Local modes (corrected in round 26, SWP-2): the zero floor absorbs the pre-start cells, but not a wider band. In the protein `banded_swipe.h` the shared band only adds rows below a lane's own band, and the release build defines `STRICT_BAND` (`CMakeLists.txt:33`, `option(STRICT_BAND ... ON)`), whose part masks hold those rows at the out-of-band boundary; so local blastp scores do not depend on the batch at the kernel level. A build without `STRICT_BAND` would run every lane in the batch's widest band, which can admit a better local path. The 3-frame kernel has no such mask (DIAMOND-B109). The round 26 audit repro (`s16_q_32769` vs `s17_t0_32800`, `--comp-based-stats 1 --masking 0`: 3258 alone, 3265 next to 11 other targets of `sat/d0`, also at `-p 1`) is not a band effect: the pre-round-23 port build, whose local kernels mask the extra rows like upstream, reproduces both upstream values, and the build after the switch to stable sorts in chaining (round 23, no kernel change) gives 3258 in every batch. The mate changes the libc++ tie order of the chaining sorts and with it the target's HSP band.
- The port scores each target as if it were alone in its batch (round 9 decision in AUDIT_DECISIONS.md). With `--very-sensitive` (first round without the endpoint pass), all 852 `--ext global` rows of `work/score-parity` equal upstream run on each target alone. With traceback fields, all 784 rows where upstream does not stop with "Traceback error." also match.

### DIAMOND-B109: Score-only 3-frame SWIPE (`blastx -F`) scores depend on the batch
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_3frame_swipe.cpp:436-449
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: BP-2 (round 10), SWP-2 (round 26)

The 3-frame kernel (`banded_3frame_swipe.cpp:436-449`, blastx `-F`/`--long-reads` score-only DP) has no such mask: every lane runs `d_begin = d_end - band` with the batch's widest band, so its score-only scores and query-range estimates depend on the batch (round 10 BP-2: t3_15 863 or 907).

Protein SWIPE does not have this problem in local modes, as its `STRICT_BAND` masks hold the extra rows at the out-of-band boundary (DIAMOND-B108). The port reproduced upstream here until round 26; since then it masks the rows above each lane's own band. Its output for the 32 blastx configurations that were compared is byte-identical before and after, and to upstream, as these scores only feed ranking and range culling before the traceback (AUDIT_DECISIONS.md, round 26, SWP-2).

### DIAMOND-B110: Semi-global score reported with coordinate fields is the reversed-pass score
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/swipe_wrapper.cpp, recompute_reversed; src/align/extend.cpp:248
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SP-3, SP-4, SP-5 (round 9)

- Cause: `dp/swipe/swipe_wrapper.cpp` (`recompute_reversed`) and `align/extend.cpp:248`. At the default sensitivity, when no output field needs a traceback (e.g. `-f 6 qseqid sseqid score evalue`), the first round uses the endpoint DP. Its reversed pass reruns the DP on the reversed query and on the subject truncated at the forward end, and its score replaces the forward score. In semi-global mode the two DPs maximise different things: the forward DP anchors the path at the matrix/band start, the reversed DP at the forward end. So the reported score depends on the requested fields.
- Reproduction (verified on upstream arm64 and x86): t0_7 alone (`sub1/s1.faa`) scores 208 with `score evalue`, but its forward and traceback score is 203. q2_0/t2_9 alone: 785 (qstart 82) with coordinate fields, 763 (qstart 86) with `pident`. Of 220 `--ext global` target-alone runs where upstream's traceback succeeds, 88 report a different score or range with coordinate fields than with `pident`.
- The port reports the forward score for every field set (round 9 decision).

### DIAMOND-B111: Semi-global byte tier aborts on bands of 128 to 254 diagonals
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h:208, src/dp/swipe/swipe_wrapper.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed
- Old ID: SP-1 (round 9)

- Cause: `dp/swipe/banded_swipe.h:208` throws "Band size exceeds row counter maximum." when the band exceeds the score type's row counter. `swipe_wrapper.cpp` only checks the band against 255 when it picks the 8-bit tier, but in semi-global mode the 8-bit counter is signed (max 127).
- Reproduction (verified on upstream arm64 and x86): `diamond blastp -q q11_0.faa -d t11_3.faa --ext global` (`work/score-parity/pq1/q11_0.faa`, t11_3 from `d1/db.faa`) aborts the whole run. The port prints `q11_0 t11_3 243 4.03e-28` (the 16-bit tier result) for every field set. Before round 9 the port aborted too, except with traceback fields.

### DIAMOND-B112: Semi-global targets in the 32-bit tier are aligned locally
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_swipe.h, src/dp/score_vector.h:209
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R11-RV-1 (round 11), R12-RV-4 (round 12)

- Cause: `dp/swipe/banded_swipe.h` and `score_vector.h:209`. `saturate(int32_t&)` floors every cell at 0 whatever the mode, so the 32-bit tier always computes a local score. Semi-global targets reach it when a byte/word lane overflows, when the query is longer than the word range, or with traceback fields when the DP exceeds `--max-swipe-dp` (1,000,000 cells by default).
- With traceback fields upstream stops with "Traceback error." when the semi-global walk cannot reproduce the score (DIAMOND-B085 to DIAMOND-B087); a promoted lane then gets a local alignment and score.
- Reproduction (round 11, R11-RV-1, verified on upstream arm64): `diamond blastp -q q3.faa -d t3_2.faa --ext global --very-sensitive --comp-based-stats 0` (3000 aa query, 8226 aa target, DP 8.4M cells; `tests/data/round11`): score-only fields give the semi-global score 626, `pident`/`btop` give the local 688 (with default cbs 613 vs 674). The same hit gets a different score depending on the output fields.
- Since round 11 the port's 32-bit traceback tier is semi-global in semi-global mode (`trace_semi_global_i32`: the narrow semi-global recurrence and walk in 32-bit cells), and semi-global targets above `max_swipe_dp` take it for every field set (627, the score of the printed alignment). Score-only semi-global requests no longer use the 32-bit score kernel (they run the traceback tiers since round 10).
- Round 12 (R12-RV-4, verified with an instrumented upstream arm64 build that prints each banded SWIPE call's band and best score): above `max_swipe_dp` upstream can also be wrong while looking self-consistent. Its score-only and coordinate fields report the reversed pass (DIAMOND-B110), which is free at the alignment start, and its traceback fields take this local tier. Both are at least the forward semi-global score, and they agree whenever the local optimum ends at the semi-global end cell. `tests/data/round12` q3/t3_0 (`--ext global --comp-based-stats 0 --masking 0`, 3716 x 3813 aa, DP 1.34M cells): upstream's forward 16-bit kernel gives 5942 (the port's score), its reversed pass and its 32-bit local traceback both give 5944, so it prints 5944 for every field set, with an alignment that starts at 14/14, off the region boundary. The port prints the semi-global alignment, 5942 at 9-3715 / 1-3786. On 200 random target-alone pairs (`work/fix20/pairs`), upstream agrees with itself on 137; the port matches 133 of them in score and coordinates, and the other 4 are all this case (upstream's DP above `max_swipe_dp`, forward score below the printed one). Where the port's score differs from upstream's forward DP score, it is higher and equals the printed alignment's score (the boundary-gap rule of DIAMOND-B087); it is never lower.

### DIAMOND-B113: XML (`-f 5`) escaping reads out of bounds for title bytes >= 0x80
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/util/escape_sequences.h:53-56, src/output/xml_format.cpp:57,62,65,69,127,149
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OP-3 (round 11)

- Cause: `util/escape_sequences.h:53-56`: `escape(char c)` returns `seq_[(size_t)c]`. `char` is signed on macOS arm64 and on x86, so a byte >= 0x80 becomes an index near 2^64 and reads memory before the table; the table has only `UCHAR_MAX` (255) rows (`seq_[UCHAR_MAX][7]`, filled for `c < UCHAR_MAX`), so even an unsigned 0xFF is past the end. Every XML title goes through it (`output/xml_format.cpp:57/62/65/69/127/149`: BlastOutput_query-def, Iteration_query-def, Hit_id, Hit_def), in search, blocked search and `view`.
- Reproduction (verified on upstream arm64, round 11): query title `q1 café \xff end` (`work/output-parity/x8`), `diamond blastp -q q.faa -d r.faa -f 5`: upstream prints `q1 caf` followed by about 30 bytes of unrelated memory for each of the two UTF-8 bytes of `é` and an empty string for 0xFF; the result is not well-formed XML text.
- The port escapes only `<`, `>`, `&`, `"`, `'` and copies every other byte (`q1 café \xff end`), which is valid XML for UTF-8 titles. Every `-f 5` comparison with non-ASCII titles therefore differs from upstream.

### DIAMOND-B114: DAA written to standard output is silently corrupt with `>>`, existing bytes, or `-v`
- Type: logic
- Effect: false-success
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/daa/daa_write.cpp:106,123,148,152
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R12-RV-1 (round 12)

- Cause: `output/daa/daa_write.cpp:106/123/148/152` use `f.tell()` and `f.seek(sizeof(DAA_header1))` as absolute file offsets. The effect of `-v`/`--log` is due to DIAMOND-B115.
- Reproduction (verified on upstream arm64, round 12): `diamond blastp -q q.faa -d db.dmnd -f 100 --quiet >> empty_file` exits 0; the header patch is appended at the end and `view` says "Invalid DAA file. DIAMOND run has probably not completed successfully." `( printf 'PREFIX\n'; diamond blastp ... -f 100 ) > f` exits 0 with the patch 7 bytes too early ("Input file is not a DAA file."). `diamond blastp ... -f 100 -v > f` (or `--log`) exits 0 with `\e[0;39m` before the DAA magic.
- The port refuses append mode and a stdout positioned after existing bytes before writing anything (clear error, exit 1).

### DIAMOND-B115: The release-age warning resets the colour on stdout, inside the result data
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/basic/config.cpp:924-930
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed

- Cause: `basic/config.cpp:924-930`: `set_color(Color::YELLOW, true)` and the warning go to stderr, then `reset_color()` writes `\e[0;39m` to `cout`.
- Reproduction (verified on upstream arm64, round 12; the warning appears once the binary is more than 180 days old): `diamond blastp -q q.faa -d db.dmnd -f 6 -v > out.tsv`: `out.tsv` starts with the 7 bytes `1b 5b 30 3b 33 39 6d`. The same bytes end up in DAA output to stdout (DIAMOND-B114) and before `view` output on stdout.
- The port writes the reset to stderr, after the warning it ends. Stdout carries only result data.

Found in audit round 12.

### DIAMOND-B116: JSON output (`-f 104`): non-finite values are written as `inf`/`nan`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:614
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R12-RV-3 (round 12)

- Cause: normalized_bitscore is printed with `%lf` (`inf`/`nan` for non-finite values).
- Reproduction (verified on upstream arm64, round 12): `diamond view -a d.daa -f 104 qseqid normalized_bitscore` prints `"normalized_bitscore":inf` for every record (a DAA stores no self scores, so the value is bitscore/0). `json.load` fails.
- The port writes `null` for a non-finite number in JSON (tabular output keeps `inf`).

### DIAMOND-B117: JSON output (`-f 104`): `--header` lines are written before the document
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:764-786
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R12-RV-3 (round 12)

- Cause: the verbose or simple header is written before `[`.
- Reproduction (verified on upstream arm64, round 12): `diamond blastp ... -f 104 qseqid sseqid score --header simple` starts with `qseqid\tsseqid\tscore` before `[`. `json.load` fails.
- The port does not write header lines in JSON mode (tabular output keeps the headers).

### DIAMOND-B118: `--seqidlist`: entries naming a sequence that another entry already matched are reported missing
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/blastdb/pin.cpp:134-147, src/data/blastdb/blastdb.cpp:375-404
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: DB-2 (round 12)

- Cause: `data/blastdb/pin.cpp:134-147` (`acc_filter` returns at the first list entry that names the OID); `blastdb.cpp:375-404` then reports any entry left unmarked, iterating an `unordered_map`.
- Reproduction (verified on upstream arm64, round 12): a list with `XP_000011` and `XP_000011.1` (unversioned and versioned forms of one accession) fails with "Accession not found in database: XP_000011.1. Use --skip-missing-seqids to ignore." The same happens with a gi and an accession of one defline, or two seq-ids of one defline. With several missing entries, the one reported depends on the hash order.
- The port marks every entry that names one of the sequence's seq-ids, and reports the first missing entry in file order.

### DIAMOND-B119: BLAST alias with TAXIDLIST hangs unless taxonomy output is requested
- Type: logic (CWE-835)
- Effect: hang
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: confirmed
- Evidence: reproduced
- Location: src/data/blastdb/blastdb.cpp:67-85, src/data/blastdb/pin.cpp:112-113
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: DB-3 (round 12)

- Cause: `data/blastdb/blastdb.cpp:67-85`: the constructor loops `do { load_parallel(...) } while (!done)` and never sees an empty block for this alias; each pass spawns new worker threads (`pin.cpp:112-113`).
- Reproduction (verified on upstream arm64, round 12, `work/dbtools-parity/a/b2`): `tl.pal` = `TITLE x`, `DBLIST ncbi`, `TAXIDLIST tids.txt`. `timeout 15 diamond dbinfo -d b2/tl` and `timeout 20 diamond blastp -q q.faa -d b2/tl -f 6 qseqid sseqid` are killed by the timeout (rc 124, 100% CPU); `-f 6 qseqid sseqid staxids` finishes with 23 rows.
- The port answers dbinfo and blastp at once (the same 23 rows as upstream's staxids run).

### DIAMOND-B120: A `.dmnd` title containing a NUL byte crashes upstream
- Type: validation
- Effect: memory-error
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/data/dmnd/dmnd.cpp, skip_id_data
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed

- Cause: DMND titles are NUL-terminated. `makedb` never writes an interior NUL (`load_onepass` stores `id.c_str()`, so a FASTA title ends at a NUL), but the readers do not check: the title extent computed from the SeqInfo offsets disagrees with the NUL scan of `skip_id_data`, and the reader runs out of step.
- Reproduction (verified on upstream arm64, round 12): a `.dmnd` built by the port before round 12 from `>A nul\0after` (`work/round11-review/mk/nul.B.dmnd`): `diamond blastp -q plain.faa -d nul.B.dmnd -f 6 qseqid score` exits with SIGSEGV (rc 139).
- Since round 12 the port's `makedb` ends the title at the NUL, as upstream (byte-identical database). Reading such a malformed file, the port either works or fails with a clean error ("Invalid sequence letter in database file." from getseq).

Found in audit round 12.

### DIAMOND-B121: A `--shape-mask` ending in `0` silently reports no alignments
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/search/left_most.h:103-107
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MS-2 (round 13), R14-RV-1 (round 14)

- Cause: `src/search/left_most.h:103-107`. The left-most filter checks the window `len_left = window_left + seed_len - 1`, which leaves out only the last position of the current seed, because a valid shape ends in `1`. When the mask ends in `0`, the seed's own pattern lies inside that window, so every seed hit counts as an earlier occurrence of itself and `left_most_filter` rejects all of them (`-v`: "Seed matches: 154955 (raw) -> 0 (left-most)"). `basic/shape.h` accepts the mask (see DIAMOND-B008).
- Reproduction (common setup data of the masking audit; verified on upstream arm64, round 13): `diamond blastp -q s1_q.faa -d s1 -o out.tsv --evalue 10 --shape-mask 110110` gives 0 rows; `--shape-mask 11011` gives 135 rows and `011011` (leading zero) 136. `0110110` and `1101100000` also give 0 rows. `--algo ctg`, which skips the filter, finds hits with `110110`.
- Expected: "Invalid shape mask: the last position must be 1" (or trailing zeros stripped).
- The port refuses such masks with "Invalid shape mask '110110': the last position must be 1." where the filter runs, before any search work (every `--iterate` round is checked up front). Since round 14 (R14-RV-1) it accepts them in the modes that skip the filter (`search/stage2.h:98`: a minimizer window or sketch size, from the option or the sensitivity preset as with `--faster`, and `--linsearch`, `--lin-stage1`, `--lin-combo`), where upstream works and the port's output is byte-identical (36 rows with `1110110 --faster` or `--sketch-size 20`, 11 with `11111111110 --linsearch`/`--lin-stage1`, 10 with `--lin-combo`). Leading zeros stay accepted.

### DIAMOND-B122: `--target-indexed` with `-g` or `--lin-combo` attributes every query seed to query 0
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/seed_array.cpp:206-216
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IR-1 (round 14)

- Cause: `src/data/seed_array.cpp:206-216`. `OnePassBuildCallback::operator()` calls `it->push(seed, pos, range)` and drops `block_id`, so `OnePassBufferedWriter` stores block id 0 in every entry; the histogram `BuildCallback` (lines 117-126) passes it. The one-pass builder makes the query seed array in target-indexed mode, and the entries keep the id (`PackedLocId`) whenever `Search::keep_target_id` holds (`-g`, `--lin-combo`, min_length_ratio, self-search; `search/hamming/stage1_2.cpp:70-76`). `query_data` then reads query 0 for every seed and computes the query position from the wrong sequence start (out-of-bounds pointer arithmetic).
- Reproduction (verified on upstream arm64, round 14; `work/fix22/tiu.sh`, 308 queries against 1270 sequences with a `makeidx` index): `blastp -q q.faa -d db -c1 --target-indexed -g 10` gives 0 rows (631 without `--target-indexed`); `--lin-combo` gives the 3 rows of query 0 (541 without). blastx behaves the same.
- The port panicked here (slice out of range) since it trusted the id. It now stores the real block id (`OnePassBufferedWriter::push`); `--target-indexed` output with `-g 1/10`, `-g 10 -k 1` and `--lin-combo` (blastp and blastx, `-p 1/2`) is byte-identical to the same search without `--target-indexed`, which is upstream's output. Plain `--target-indexed` (no retained ids) is unchanged.

### DIAMOND-B123: `--linsearch` and `--iterate` schedules with a linear round crash when no target titles are loaded
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:115-117,329-330, src/data/block/block.cpp:239-249
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IR-2 (round 14)

- Cause: `src/run/double_indexed.cpp:115-117` length-sorts the reference block when `cfg.lin_stage1_target` (target-linear stage 1: `--linsearch` and the `faster_lin`/`fast_lin`/`default_lin` rounds of `--iterate`, including its default schedule) or `cfg.min_length_ratio > 0`. `Block::length_sorted` (`src/data/block/block.cpp:239-249`) always runs `b->ids_.reserve(ids_.length(j))` and `b->ids_.assign(i, ids_.ptr(j), ids_.end(j))`, but the reference is loaded without titles when the output needs none (`double_indexed.cpp:329-330`: only `sseqid`-type fields or `--no-self-hits` set `TITLES`), so `ids_` is empty and both calls read out of bounds.
- Reproduction (from the round-14 audit, `work/iterate-ranking/b1.sh`, outputs in `out_d1/`, `out_d2/`; not rerun here because the garbage reservations reached 4-33 GB of resident memory): `blastp -q q.faa -d db -f 6 qseqid evalue --linsearch` exits with SIGSEGV (rc 139, `-p 1`) or SIGBUS (rc 138); `-f 6 qseqid sstart --iterate`, `--iterate faster_lin` and `--iterate fast_lin --sensitive` crash the same way (SIGBUS during "Length sorting reference"), also with `--sensitive`/`--very-sensitive`/`--ultra-sensitive`, `-k 1`, `--top`, `-b`, `--query-cover`. Several runs first reach 8-33 GB "maximum resident set size"; `--iterate --mid-sensitive` on one set prints "Error: vector". Adding `sseqid`, or `-f 0`, makes the same runs succeed. Code path verified by reading the source.
- Expected: skip the `ids_` reserve/assign when the block has no ids.
- The port's length sort does not depend on loaded titles: rc 0, and its `qseqid sstart evalue --linsearch` rows equal upstream's `qseqid sseqid sstart evalue --linsearch` rows with `sseqid` removed.

### DIAMOND-B124: blastx `-F` with `--iterate <levels>` fails with "Sequence set index out of bounds."
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/string_set.h:128
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IR-3 (round 14)

- Cause: the frameshift pipeline of an iterated run; the exception comes from `src/data/string_set.h:128` while "Joining output blocks". Not traced further. (`--iterate` without levels is refused by both programs with `-F`: "Frameshift alignment does not support full matrix extension.")
- Reproduction (verified on upstream arm64, round 14, `work/fix22/ir3.sh`; 79 back-translated reads with frameshifts, 538 targets): `blastx -q reads.fna -d db -p 2 -F 15 --iterate faster` exits with rc 1, "Error: Sequence set index out of bounds.", after a maximum resident set size of 1.6 GB. The audit saw the same with `--iterate faster --fast` (`-p 1`) and `--iterate fast`.
- The port completes (132 rows). Rows of reads aligned in round 1 equal upstream's `--faster -F 15` rows; rows of round 2 equal upstream's plain `-F 15` rows (see DIAMOND-B125 for the one HSP whose length differed before round 14).

### DIAMOND-B125: blastx `-F`: HSP length counts frameshifts in blocked, iterated and `view` output only
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/basic/hssp.cpp:72-99, src/dp/swipe/banded_3frame_swipe.cpp:378-389
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed

- Cause: `HspContext::parse` (`src/basic/hssp.cpp:72-99`) increments `length` for every transcript op, including `op_frameshift_forward`/`op_frameshift_reverse`; the HSP builders do not (`dp/swipe/banded_3frame_swipe.cpp:378-389` pushes the frameshift op without `++length`, as do `Hsp::splice` and the chaining code). `parse` recomputes the statistics when the HSP is read back from the transcript: in runs with more than one reference block, in iterated runs and in `view` of a DAA file. A single-block run prints the builder's value.
- Reproduction (verified on upstream arm64, round 14; `tests/data/round14/frameshift-read.fna` against `frameshift-targets.faa`, `-F 15`): the single HSP with two frameshifts prints length 809, pident 43.4; the same search with `-b 0.0000001`, and `view` of its DAA output, print 811 and 43.3 (same score, coordinates and BTOP).
- The port matched both values until round 14. It now counts only alignment columns in `parse` too, so all paths print 809/43.4. This changes `length`/`pident` (and fields derived from `length`) of frameshifted HSPs in blocked, iterated and `view` output relative to upstream.

Found in audit round 14.

### DIAMOND-B126: `--taxon-k` has no effect unless the database is split into several blocks
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/target_culling.h:61-111, src/align/extend.cpp, src/align/align.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: TX-2 (round 15)

- Cause: the only code that reads `config.taxon_k` is `TargetCulling` (`src/output/target_culling.h:61-111`), used by `src/output/join_blocks.cpp:230-245` (runs with several reference blocks, iterated runs, multiprocessing) and by the legacy frameshift mapper (`src/align/legacy/query_mapper.cpp:160,196-249`). The default single-block path (`src/align/extend.cpp`, `src/align/align.cpp`) writes the extension's targets without consulting it.
- Reproduction (verified on upstream arm64, round 15; the audit's d1 set in `tests/data/round15/`, database built with `map_full.tsv`: 40 references, 31 protein and 15 DNA queries): `blastp -q q.faa -d r.dmnd -f 6 qseqid sseqid staxids --taxon-k 1` prints 52 rows, the same as without `--taxon-k` (q22 reports three targets, two of them taxid 9606). With `-b 0.000001 -c 1` (one sequence per block) the same command prints 48 rows, at most one per species and query. blastx behaves the same (25 vs 23 rows). Results therefore depend on `-b` and on the database size.
- The port applies `--taxon-k` in single-block runs too: the block goes through the same join as a multi-block run, and the extension keeps every target (as one-sequence blocks do) so that `-k`/`--top` are applied after the species cap. Single-block output equals upstream's `-b 0.000001 -c 1` output. Frameshift runs (`-F`) already culled by species in the legacy mapper and are unchanged.

### DIAMOND-B127: `--taxon-k` drops targets without a taxonomy mapping, unless they are a query's first target
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/target_culling.h:61-69,80-88
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: TX-3 (round 15), R16-RV-2 (round 16)

- Cause: `src/output/target_culling.h:61-69` and `80-88`. A target is skipped when `taxons_exceeded == taxon_ids.size()`; for a target with no taxid mapping the species set is empty, so the test is `0 == 0` and the target is skipped as soon as any target was reported. A target mapped to a taxid without a species ancestor gets species `0` and is capped at k like any other species.
- Reproduction (verified on upstream arm64, round 15; `tests/data/round15/` with `map_partial.tsv`, where ACC033 is not mapped): `blastp -q q.faa -d r.dmnd -f 6 qseqid sseqid staxids -b 0.000001 -c 1 --taxon-k 18446744073709551615` (a cap that is never reached) prints 51 rows; without `--taxon-k` 52. The missing row is `q13 ACC033.1` (its second target); q0 and q19 keep ACC033 because it is their first target.
- The port (round 16, R16-RV-2, superseding round 15's "never capped") treats a target without species as species `0`, the group of mapped targets without a species ancestor, so unmapped targets are capped at k as one group instead of dropped after the first. On the round-16 review's `sp5` set (10% of targets unmapped, 5 species, 300 queries, `--taxon-k 1`) the port prints 1800 rows (one per species plus one unmapped-or-genus-only target per query) with every `-b`; upstream prints 1525 with `-b 0.0005`.

### DIAMOND-B128: `view` of a frameshift (`-F`/`--long-reads`) DAA prints the wrong `qseq_translated`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:575-585
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: FD-1 (round 16)

- Cause: `src/output/blast_tab_format.cpp:575-585`. `qseq_translated` walks the transcript (skipping deletions and frameshift ops) only when `config.frame_shift` is set; otherwise it prints `query[frame][query_range]`, a single-frame slice. `view` cannot set `-F` ("Option is not permitted for this workflow: F"), so every frameshifted HSP of a DAA is printed as the contiguous translation of its first frame, and an HSP whose frameshifts move its end past the frame reads past the frame's end.
- Reproduction (verified on upstream arm64, round 16; `tests/data/round16/chim3.fna` against the frameshift-deep `u.dmnd`): `blastx -F 15 -f 100` then `view -f 6 qseqid sseqid qstart qend qframe qseq_translated`: all 25 rows differ from the same search with `-f 6` (`VQMINKWHWQPQTHLKMSSKWNFTTANKITPRQ...` in the search, `VQMINKWHWQPQTHLKMSSKWNFTTPIRSPRGS*RNA...` in `view`). On the audit's 520-read set, 1472 of 3360 `view` rows differ from upstream's own direct output; the frame -3 HSP of chim3 that ends at letter 361 of a 360-letter frame prints a byte past the frame.
- The port walks the transcript whenever the HSP contains a frameshift op (without one, the walk gives exactly the range), so `view` prints the search's `qseq_translated`. Before round 16 it aborted with "Source query-character output dereferences an empty or out-of-range translated sequence context." on the out-of-frame case. The remaining `view` differences are the masked letters (`X`) that the search prints and `view` cannot know, as for blastx without `-F`.

### DIAMOND-B129: `--custom-matrix`: missing values, missing last rows and a bad last cell are accepted
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/stats/score_matrix.cpp:124-150
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: F3-1 (round 16)

- Cause: `src/stats/score_matrix.cpp:124-150`. The loop stops at the end of the file without checking that every row was read, and a failed `ss >> score` in a row's last column is never detected (the stream's fail state is only seen by the next extraction, if any). Missing rows keep their initial values, a bad cell is 0.
- Reproduction (verified on upstream arm64, round 16; `work/fuzz3/mat/`): a BLOSUM62-format file with the header and rows A R N D C and no final newline (`r5nonl.txt`): `blastp ... --custom-matrix r5nonl.txt --gapopen 11 --gapextend 1` exits 0 and reports 0 hits (5 with the full matrix). The full matrix with its last cell replaced by `-` (`lastdash.txt`) exits 0. With a final newline the truncated file is refused, because the empty line fails the row-letter check.
- The port refuses both ("Invalid custom scoring matrix file format."): a file that ends before all header letters have a row, an empty header, and a row whose last cell is not a number. Complete matrices are unaffected.

Rows that are too short were found in round 1, listed with the truncation of large scores (DIAMOND-B018), where `matrag.txt` is made:

- Cause: when a row has fewer values than the header, `ss >> score` fails and the uninitialised `score` is stored.
- Observed (upstream 2.1.24): `matrag.txt` (row Q cut short) is accepted with exit 0 and no warning.
- Expected: an error for rows with missing values.
- Suggested fix: check `ss` after each extraction.

### DIAMOND-B130: Sequence bytes >= 0x80 index the letter table out of bounds
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/basic/value.h:43-48
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: F3-3 (round 16)

- Cause: `src/basic/value.h:43-48`, `CharRepresentation::operator()(char c)` reads `data_[(long)c]`; `char` is signed, so bytes 0x80-0xFF read up to 128 bytes before the 256-entry table.
- Reproduction (verified on upstream arm64, round 16): `printf '>a\nMKVLL\xff\xff\xff\xffAAW\n' > h1.fa; diamond makedb --in h1.fa -d h1; diamond getseq -d h1.dmnd` stores `MKVLLXXXXAAW`; with `\xe9\xe9` it stores `MKVLLAAAAW`; other bytes give "Invalid character in sequence: ASCII -128" and similar. `diamond cluster -d b1.fa` (a protein FASTA with one 0xB1 byte, `work/fuzz3/m5`) crashes with SIGSEGV (exit 139).
- The port indexes with the unsigned byte and rejects every such byte ("Invalid character in sequence: ASCII 177"); the message shows the unsigned value.

### DIAMOND-B131: Records with an empty sequence are skipped without advancing the OID
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/sequence_file.cpp:301-308
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: F3-4, F3-2 (round 16)

- Cause: `src/data/sequence_file.cpp:301-303`: `if (seq.size() == 0) continue;` skips the record without the `++oid` of the filter branch (`:304-306`) and of the push (`:308`). Every later record of the block gets the previous OID, while the sequence count and the accession list still contain the skipped record.
- Such records come from a header followed by two or more blank lines (`>a\n\n\n`), or a CRLF file whose blank lines leave a lone CR (`>a\r\n\r\n`). A single LF blank line (`>a\n\n`) is refused ("Missing fields in input line").
- Reproduction (verified on upstream arm64, round 16; `work/fix24/empty2.sh`, `>b\n<55 aa>\n>a\n\n\n>c\n<58 aa>\n`): `cluster -d c.fa` prints `b b`, `c a`, `c c` (the empty `a` is reported as a member of `c`); `blastp -q q.fa -d c.fa --unaligned-targets u.fa` writes `c` (the unaligned target is `a`). The CRLF form `>a\r\n\r\n` gives the same, and single-block `blastp` against it can fail with an empty "Error: " while joining (fuzz3 F3-4).
- The port numbers records by their position in the file: a FASTA database keeps the empty record's OID (it cannot align; the database count includes it, as upstream's does), so `cluster` prints `b b`, `a a`, `c c` and `--unaligned-targets` names `a`. makedb and query input drop the record, as upstream. A CRLF blank line is treated as the LF one (round 16 F3-2): `>a\r\n\r\n` is "Missing fields in input line" in every path, where upstream accepted it.

### DIAMOND-B132: XML (`-f 5`) is not well-formed when a title contains C0 control characters
- Type: injection (CWE-116)
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/util/escape_sequences.h, src/output/xml_format.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: F3-5 (round 16)

- Cause: `src/util/escape_sequences.h` (XML table: only `<`, `>`, `&`, `'`, `"`), used for every XML title (`output/xml_format.cpp`).
- Reproduction (verified on upstream arm64, round 16): a database title `s1 desc\x1fone\x0btwo` (`work/fuzz3/x/ctl.fa`), `blastp -q q.fa -d ctl.fa -f 5`: `<Hit_def>desc^_one^Ktwo</Hit_def>`; `xml.dom.minidom` reports "not well-formed (invalid token)". Query titles and `view -f 5` are affected the same way.
- XML 1.0 cannot contain bytes 0x00-0x08, 0x0B, 0x0C, 0x0E-0x1F at all, not even as character references. The port writes U+FFFD (REPLACEMENT CHARACTER) for each of them in XML titles; TAB, LF and CR and every other byte are written as before.

### DIAMOND-B133: Low `-F` penalties: valid frameshift HSPs rejected with "Query sequence index out of bounds" in `view` and blocked searches
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/basic/hssp.cpp:77-80
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R17-RV-1, DV-1 (round 17)

- Cause: `src/basic/hssp.cpp:77-80`, `HspContext::parse`: `if (!query.in_bounds(i.query_pos)) throw` runs before every transcript op, frameshift ops included. The 3-frame DP can end an alignment with `.../1`: a reverse frameshift whose query position is `(frame, len(frame))`, one codon past the end of a shorter frame, then a final match in the longer frame. The frameshift op reads no query letter, so the alignment is valid (the single-block search prints it), but `parse` rejects it. `parse` runs in `view` and in the join of runs with several reference blocks (also `--iterate`). It needs a frameshift penalty below about 11; `-F 15` does not hit it.
- Reproduction (verified on upstream arm64, round 17; `tests/data/round17/r6.fna` against `r6_targets.faa`): `blastx -F 1` prints 25 rows; the same with `-b 0.000001 -c 1` exits 1 with "Error: Query sequence index out of bounds." and no output; `-f 100` then `view` fails the same way (with threads upstream aborts, rc 134). The audit saw it with `-F 1/2/3/5` on 12 of 200 and 3 of 40 reads of two read sets.
- The port checks bounds only for ops that read or advance the query and keeps the end-of-alignment check (end position `<=` frame length), so corrupt DAA records are still refused. `view` and blocked output now equal the single-block search.

### DIAMOND-B134: XML `BlastOutput_query-def` is cut inside an entity
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/xml_format.cpp:125-128
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R17-RV-2 (round 17)

- Cause: `src/output/xml_format.cpp:125-128`, `escaped.substr(0, fqn.find('\1'))`: the position of the first `\x01` in the raw first query title is applied to the escaped title, which is longer when an `&`, `<`, `>`, `'` or `"` precedes the `\x01`.
- Reproduction (verified on upstream arm64, round 17): query title `q1 prot A&B\x01q2 other`, `blastp -f 5` prints `<BlastOutput_query-def>q1 prot A&a</BlastOutput_query-def>` (the `Iteration_query-def` is right); `xml.dom.minidom` reports "not well-formed (invalid token)" at that line. With the port's round-16 control-character replacement (U+FFFD, 3 bytes) the same cut could split a UTF-8 sequence.
- The port cuts the raw title at the first `\x01` and escapes the result. Titles without an escapable or control byte before a `\x01` are unchanged.

### DIAMOND-B135: `view` prints wrong `qnum`, `snum`, `corrected_bitscore` and an empty `full_sseq`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/daa/daa_record.h:59-70
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: DV-2 (round 17)

- Cause: `src/output/daa/daa_record.h:59-70`: the view `HspContext` gets query OID 0 and the DAA target-dictionary index as subject OID; the DAA match never sets `corrected_bit_score`, and a DAA stores no subject sequences.
- Reproduction (verified on upstream arm64, round 17; `tests/data/round17/chim3_1083.fna` against `chim3_targets.faa`, plain blastx): the search prints `qnum`/`snum`/`corrected_bitscore` `0 11 126` and `0 16 126` for the first two rows; `view` of its DAA prints `0 0 0.0` and `0 1 0.0`, and an empty `full_sseq`. `snum` is the order of first appearance in the DAA (it also changes with `-b` and `--iterate`). A DAA holds only aligned queries and not their input positions, so `qnum` is 0 for every row.
- The port refuses `qnum`, `snum` and `full_sseq` in `view` ("Output field qnum is not supported for the DAA format."), as both programs refuse taxonomy fields, and computes `corrected_bitscore` from the score and the frame and subject lengths, as the search does.

### DIAMOND-B136: `view` computes blastx e-values with the frame +1 length for every frame
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: src/output/daa/daa_record.cpp:94
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: DV-3 (round 17)

- Cause: `src/output/daa/daa_record.cpp:94`, `score_matrix.evalue(score, parent_.context[0].size(), subject_len)`. The search uses the HSP's own frame length (the 3-frame `-F` DP uses the strand's first frame, whose length equals frame +1's).
- Reproduction (verified on upstream arm64, round 17; `chim3_1083.fna`, 1083 nt, frame -1 361 letters, frame -3 360): the frame -3 HSP has e-value 2.89e-21 in the search and 2.92e-21 in `view` of the DAA. On the audit's 200-read set, 475 of 1228 rows differ (all in frames 2/3/-2/-3; `view` always larger).
- The port uses the HSP's frame length, except for `-F` searches. A `-F` DAA written by the port records the frameshift penalty in header2 `reserved1` (upstream writes 0 there and ignores it); for DAAs without it, an HSP with a frameshift op counts as `-F`. `view` e-values then equal the search for port-written DAAs. Frameshift-free frame 2/3 HSPs of an upstream-written `-F` DAA get the own-frame e-value (a one-codon length difference).

### DIAMOND-B137: Single-block blastx `-F` prints `corrected_bitscore` and `approx_pident` as 0.0
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/banded_3frame_swipe.cpp, src/align/legacy/banded_swipe_pipeline.cpp
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed

- Cause: the 3-frame builder (`src/dp/swipe/banded_3frame_swipe.cpp`, called from `src/align/legacy/banded_swipe_pipeline.cpp`) never sets `corrected_bit_score`; the join of several reference blocks rebuilds the HSP with `Hsp(IntermediateRecord)`, which computes it from the score and the frame and subject lengths. `approx_id` is not set either, so `approx_pident` is also 0.0 (seen in round 2).
- Reproduction (verified on upstream arm64, round 17; `chim3_1083.fna` against `chim3_targets.faa`, `-F 15 -f 6 qseqid sseqid qframe evalue corrected_bitscore`): `chim3 p143 -2 2.17e-44 0.0`; with `-b 0.000001 -c 1`: `... 150`.
- The port computes it in the single-block `-F` path too (same formula as the join), so single-block, blocked and `view` agree. Same class as the round-2 decision for `normalized_bitscore` (DIAMOND-B165) and `approx_pident` with `-F`.

Found in audit round 17.

### DIAMOND-B138: comp-based-stats 2-4 with `--max-hsps` other than 1 fail with "Traceback with adjusted matrix not supported"
- Type: logic
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/dp/swipe/full_swipe.h:103-104
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-29); reported: unknown
- Port: fixed
- Old ID: SWP-1 (round 26)

- Cause: `src/dp/swipe/full_swipe.h:103-104` throws for a target with a composition-adjusted matrix. With `--max-hsps` != 1 the alternative-HSP search reaches the full-matrix traceback also without `--ext full` (DIAMOND-B093, R5-3, covers `--ext full`).
- Reproduction (verified on upstream arm64, round 17; the blastp-parity-final `d2/qs.faa` against `d2/db.dmnd`, `-p 4`): `--comp-based-stats 2 --max-hsps 0`, `--comp-based-stats 2 --max-hsps 3`, `--comp-based-stats 3 --max-hsps 0` and `--comp-based-stats 4 --max-hsps 0` exit 1 with that message and no output; `--comp-based-stats 1 --max-hsps 0` and `--comp-based-stats 2` complete.
- The port completes (236 rows for `--comp-based-stats 2 --max-hsps 0`).
- With more than one thread upstream does not exit cleanly (round 26, SWP-1): the exception is thrown on an alignment worker thread while the other workers keep running, and the process dies with SIGABRT (rc 134) or SIGSEGV (rc 139), sometimes without printing the message (the log ends at "Computing alignments... "). Reproduction (verified on upstream arm64; data from the round 26 `gen_sat.py` 90/91 sets, `work/swipe-parity-fuzz/sat/d0`, `sat/d1`, script `crash.sh`): `blastp -q sat/d1/q.faa -d sat/d1/u --ext full --fast --comp-based-stats 4 --gapopen 9 --gapextend 2 --max-hsps 0 -k 25 -e 1e-50` and `blastp -q sat/d0/q.faa -d sat/d0/u --ext full --comp-based-stats 2 --max-hsps 1 -k 25 -e 1e-50`, with the 18-field `-f 6` list: `-p 1` gives rc 1 with "Error: Traceback with adjusted matrix not supported" every time; `-p 2` gave rc 134 or 139 in all 8 runs. The port completes with rc 0 at every thread count.

### DIAMOND-B139: Single-block runs drop the unaligned records of queries without seed hits
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/align.cpp:186-189
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: D18-1 (round 18)

- Cause: `src/align/align.cpp:186-189`, `align_worker`: `if (h->begin == nullptr && !single_query()) { output_sink->push(h->query, nullptr); continue; }`. `HitIterator::fetch` (align.cpp:100-125) yields the queries without seed hits on purpose, but they never reach `generate_output`, which writes the unaligned record of a query whose hits all fail extension (`align/output.cpp:46, 64, 118`). The blocked join prints a record for every query without hits (`output/join_blocks.cpp:310-316, 378-384`, under `config.report_unaligned != 0` and not DAA). So only queries with no seed hit at all, and only in single-block runs, lose the record; the output depends on `-b`/`-c`.
- Reproduction (verified on upstream arm64, round 18; `tests/data/round18/q.faa`, whose `rnd_a`/`rnd_b`/`rnd_c` are random 28-32-mers, against `tests/data/round18/db.faa`): `blastp -k 1 -f 6 qseqid sseqid evalue --unal 1` prints only the `hom3` and `hom7` rows; with `-b 0.000002 -c 1` it also prints `rnd_a * -1`, `rnd_b * -1` and `rnd_c * -1`. The same for the format defaults (`-f 0` "No hits found", `-f 5` `<Iteration>`, `-f 101` flag-4 records, `-f 102`/`103`), and for blastx with and without `-F 15` (`tests/data/round18/reads.fna` against `tests/data/round17/r6_targets.faa`). On the audit's 687-query set, `-f 102` prints 659 lines single-block and 687 blocked. `--un`/`--al`, DAA and `--unal 0` agree in both modes.
- The port prints the unaligned record of these queries in single-block runs too, under the join's condition (`--unal` not 0, or the format's default, and not DAA), so single-block output equals blocked output. Aligned records are unchanged.

### DIAMOND-B140: `--unal 1` with `hspnum`, `corrected_bitscore`, `normalized_bitscore` or `normalized_nident` fails with "Invalid output field"
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/blast_tab_format.cpp:597-619,736-742
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: R19-RV-1 (round 19)

- Cause: `src/output/blast_tab_format.cpp:597-619`. These four fields have only a `match` callback and no `query_intro` callback, so `TabularFormat::print_query_intro` (:736-742) throws "Invalid output field: <name>" for the first unaligned record. Whether a run fails therefore depends on the data (whether some query has no hits) and on `-b`/`-c`: upstream single-block runs drop the records of queries without seed hits (D18-1) and only fail when a query's seeds all fail extension.
- Reproduction (verified on upstream arm64, round 19; `work/io-streams/b/q.faa` against `b/db.faa`): `blastp -f 6 qseqid sseqid hspnum --unal 1 -b 0.0000001 -c 1` exits 1 with "Error: Invalid output field: hspnum" and no rows; single-block prints 3 rows (the aligned ones only).
- The port prints `-1` for these fields in unaligned records, as upstream does for every other numeric field (`evalue`, `bitscore`, `approx_pident`, ...), in single-block and blocked runs alike (6 rows in both). Aligned rows are unchanged.

### DIAMOND-B141: A FASTA database given as a FIFO hangs, `-d /dev/stdin` reports an empty file
- Type: logic
- Effect: hang
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/sequence_file.cpp:463-475, src/data/dmnd/dmnd.cpp:435-447
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-1 (round 19)

- Cause: `data/sequence_file.cpp:463-475` (`SequenceFile::auto_create` probes `DatabaseFile::is_diamond_db`, `data/dmnd/dmnd.cpp:435-447`, which opens the path and reads the magic) and then opens the same path again as `FastaFile`.
- Reproduction (verified on upstream arm64, round 19; `work/io-streams/t6.sh`): `mkfifo f; cat db.faa > f & diamond blastp -q q.faa -d f -o out` hangs (also blastx); `diamond blastp -q q.faa -d /dev/stdin -o out < db.faa` (or from a pipe) fails with "Error detecting input file format. Input file seems to be empty." The probe consumes the stream, and the FIFO reopen waits for a writer that never comes.
- The port does not probe stream inputs (FIFO, character device, socket, `-`, or `/dev/stdin`, `/dev/fd/N`, `/proc/self/fd/N` naming one of these) for the DIAMOND magic (a `.dmnd` cannot be read from a stream: its reader seeks) and reads them once into a temporary copy; the output equals the run from the file. A descriptor alias that names a regular file is probed with a positional read (round 20, R20-RV-1), so a `.dmnd` there is found (upstream finds it on Linux, where each open starts at offset 0; on macOS upstream's sequential probe moves the offset shared with the inherited descriptor and fails with "Unexpected end of input").

### DIAMOND-B142: realign/recluster/reassign hang with `--clusters <FIFO>` and fail with `--clusters -`
- Type: logic
- Effect: hang
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/cluster/helpers.cpp:55,84
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-2 (round 19)

- Cause: `cluster/helpers.cpp:55` and `:84` (`Util::Tsv::count_lines(file_name)` before the `TextInputFile` open of the same path).
- Reproduction (verified on upstream arm64, round 19; `work/io-streams/t16.sh`, `t17.sh`): `mkfifo f; cat clusters.tsv > f & diamond realign -d db.faa --clusters f -o out` hangs (recluster and reassign too); `cat clusters.tsv | diamond realign -d db.faa --clusters - -o out` fails with "Error opening file -: Bad file descriptor".
- The port skips the counting pass for stream inputs (the count only sizes a reservation) and reads `-` as standard input, like upstream's other inputs; the output equals the run from the file.

### DIAMOND-B143: FASTQ files with blank lines between or after records are rejected
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/util/string/tokenizer_dyn.h:264-267,299-305
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-4 (round 19)

- Cause: `util/string/tokenizer_dyn.h:299-305` (`read_record(TextInputFile&)`: `if (file.line.empty() || file.line[0] != '@' ...) throw`) and `:264-267`.
- Reproduction (verified on upstream arm64, round 19; `work/io-streams/t22/one.fq`, a valid 5-record FASTQ plus one trailing `\n`, and `t21.sh`): `blastp -q one.fq` and `makedb --in one.fq` fail with "Malformed FASTQ record on line 21". The FASTA equivalent with trailing or separating blank lines is accepted.
- The port skips lines that are empty (after CR trimming) at FASTQ record boundaries in every FASTQ reader (query, makedb, FASTA-format database, cluster), as for FASTA. A non-blank line that does not start with `@` is still "Malformed FASTQ record on line N".

### DIAMOND-B144: `blastp -d -` from a pipe reports 0 alignments
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-5 (round 19)

- Reproduction (verified on upstream arm64, round 19; `work/io-streams/t6.sh`, case "-d - pipe"): `cat db.faa | diamond blastp -q q.faa -d - -o out -p 1` exits 0 with "Reported 0 pairwise alignments" and an empty output; the same data redirected from a file (`< db.faa`) gives 3 hits. Not traced further (`data/sequence_file.cpp:463-475`, `data/fasta/fasta_file.cpp`).
- The port gives the 3 hits of the file run in both cases.

### DIAMOND-B145: `-q - -d -` aborts
- Type: error-handling (CWE-248)
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-6 (round 19)

- Reproduction (verified on upstream arm64, round 19): `diamond blastp -q - -d - -o out < db.faa` prints "Bad file descriptor" and aborts (SIGABRT, rc 134).
- The port exits 1 with "Error: Error opening file -" (standard input can only be read once).

### DIAMOND-B146: cluster/linclust abort on FASTA records with an empty or blank-only header
- Type: logic
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IO-7 (round 19)

- Reproduction (verified on upstream arm64, round 19; `work/io-streams/t8/one.faa` = `>a\n<30 aa>\n>\n<60 aa>\n`, and `sp.faa` = `>   \n<30 aa>\n`): `diamond cluster -d one.faa -o out -p 1` and `linclust` abort (SIGABRT, rc 134, no message) after "Generating output...".
- The port exits 0 and prints `a a` / `N/A N/A` (the `fix_title` blank-title convention). blastp with the same file as query or FASTA database matches upstream (empty `qseqid`/`sseqid`).

### DIAMOND-B147: Short-query ungapped cutoff converts ceil(+inf) to int when its e-value is 0
- Type: numeric
- Effect: none
- Trigger: option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: src/util/scores/cutoff_table.h:31-35, src/stats/score_matrix.h:136-137, src/search/stage2.h:41-53
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OF-1 (round 20)

- Cause: `util/scores/cutoff_table.h:31-35` (`CutoffTable(double evalue)` stores `score_matrix.rawscore(score_matrix.bitscore_norm(evalue, 1 << (b - 1)))`, i.e. `(int)ceil(...)`, `stats/score_matrix.h:136-137`), used by `search/stage2.h:41-53` (`ungapped_cutoff`: `cutoff_table_short` for translated queries with `short_query_max_len < len <= 85`). With an e-value of 0, `bitscore_norm` is +inf and the conversion of `ceil(+inf)` to `int` is undefined behaviour.
- Reached when `ungapped_evalue != 0` and `ungapped_evalue_short == 0`: `--fast`, `--faster`, `--shapes-6x10`, `--shapes-30x10`, `--linclust-20` (sensitivity trait ug_ev_s = 0, `search/setup.cpp:40-52`) together with an explicit `--ungapped-evalue`; an explicit `--ungapped-evalue-short 0` in any mode; the FAST round of `--iterate` with `--ungapped-evalue`.
- Observed (verified on upstream arm64 and x86 under Rosetta, round 20; `work/fix30/of1.sh`): the arm64 build converts through int64 (`fcvtzs.2d` gives INT64_MAX, narrowed to -1) and x86 `cvttpd2dq` gives INT_MIN. Both negative values accept every ungapped hit (`scores[j] > score_cutoff`), so the results are the same on both platforms (e.g. `blastx -q reads.fna --fast --ungapped-evalue 1e-8`: 35 rows on both). That matches the meaning of an e-value of 0 elsewhere (`ungapped_evalue == 0` disables the filter, `stage2.h:46`) and the fast-mode traits, which pair ug_ev 0 with ug_ev_s 0, so "no short-query filter" is the evident intent.
- The port's saturating `as i32` gave i32::MAX, which rejects every hit: those queries silently lost all hits (30 of 35 rows; 44 of 50 with `--ungapped-evalue-short 0`; `--iterate` then found them in a later round and added extra rows). `CutoffTable::new` now maps a raw score of +inf to -1 (the arm64 value; INT_MIN gives the same results for the non-negative ungapped scores). NaN (a negative e-value) keeps 0, as both upstream builds give. Row counts and bytes match upstream for every repro, including `--iterate`.

### DIAMOND-B148: `-g/--global-ranking` approx_pident depends on whether a traceback field is requested
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/basic/hssp.cpp:68
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OF-2 (round 20)

- Cause: global ranking keeps the DP-time `Stats::approx_id(score, ...)` value unless the transcript is parsed (`basic/hssp.cpp:68`), which happens only when a traceback field such as `length` or `pident` is requested.
- Reproduction (verified on upstream arm64, round 20; `work/option-fuzz/data`): `blastp -q q.faa -d db -g 5 -f 6 qseqid sseqid qlen slen qstart qend sstart send score approx_pident` prints `q_fam0_1 fam0_m0 ... 98 96.8`; adding `length` to the field list prints 100 for the same identical HSP, as does the run without `-g`. blastx `--sensitive --id2 8 -g 5 -f 6 approx_pident` prints 93.4 and 98.2 where the alignments are identical (100).
- The port recomputes approx_pident for global-ranking HSPs (`global_ranking.rs` clears the DP value) and prints 100 regardless of the other fields, the value upstream prints with a traceback field. Same class as R5-4.

### DIAMOND-B149: `--soft-masking seg` crashes (SIGBUS/SIGSEGV) or hangs in SEG on mask-flagged letters
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: src/lib/blast/blast_seg.cpp:1675-1682
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: OF-3 (round 20), CF-3, BXF-1 (round 22)

- Cause: `lib/blast/blast_seg.cpp:1675-1682` (`s_ShiftWin1`: `alphaflag[j = win->seq[0]]`, `comp[alphaindex[j]]` with a negative `j`), reached from `Block::soft_mask` -> `mask_seqs(..., SEG)` (`data/block/block.cpp:165-173`, `masking/masking.cpp:172-193`; `--soft-masking seg` ORs SEG into `cfg.soft_masking`, `search/setup.cpp:369-371`).
- Mechanism (verified round 22 with an instrumented upstream that counts non-alphabet letters at SEG entry, `work/fix32/buildmask.sh`): `Block::soft_mask` reruns SEG on every seed enumeration (query histogram, each shape and each index chunk) as long as the block's soft-masking table is blank, i.e. SEG found nothing on the first pass. After the first index chunk, `Search::mask_seeds` (`search/seed_complexity.cpp:82-105`, the low-complexity seed cut that every sensitivity sets, `search/setup.cpp:367-368`) has ORed `SEED_MASK` (0x80) into query letters, so the rerun reads them as negative `char` indices. The round-20 statement that motif masking supplies the flagged letters, and that there are no failures without `--more-sensitive`, was wrong: motif masking is one source, the seed-complexity mask is another, and `--motif-masking 0` does not help.
- Reproductions (round 22): `blastp -q cf3.faa -d cf3.faa --sensitive --soft-masking seg --motif-masking 0 -p 1` (`work/cluster-fuzz/repro/cf3.faa`, 3 sequences): SIGBUS (rc 138) in 3/3 runs on arm64, SIGSEGV (rc 139) on x86 under Rosetta; the same for `cluster -d cf3.faa --soft-masking seg --cluster-steps sensitive`. The instrumented build shows 0 flagged letters at SEG entry in index chunk 1 and 1-9 per sequence from chunk 2 on, also at the default sensitivity and `--fast` (which happened not to crash on this input) and at `--mid-sensitive`. blastx: `blastx -q work/blastx-fuzz/segcase/q.fna -d data/db --mid-sensitive --soft-masking seg --motif-masking 0 -p 1`: SIGBUS in 8/8 runs (arm64), SIGSEGV in 2/4 (x86). Hang variant: `blastx -q run12/c0132/q.fna -d data/db --mid-sensitive --masking none --ext banded-fast --query-gencode 22 --soft-masking seg -p 2` on arm64 gives rc `138 124 138 138 124 138 124 138` (124 = killed by `timeout 30` at 0% CPU). The original round-20 repro (`--more-sensitive --soft-masking seg`, `work/option-fuzz/data`) is the motif-masking instance of the same read.
- The port's SEG (`masking/blast_seg.rs`) runs on letters without the mask bits and treats letters >= 20 as non-alphabet; it never indexes out of bounds. Its output equals every non-crashing upstream run (arm64 and x86).

### DIAMOND-B150: `--target-indexed` memory grows with the number of reference blocks
- Type: resource
- Effect: resource-exhaustion
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:176-206, src/search/stage0.cpp:145-146, src/data/seed_array.cpp:229-251
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: IM-2 (round 20)

- Cause: `run/double_indexed.cpp:176-206` loads and frees the `.seed_idx` once per reference block and builds the one-pass query `SeedArray` (`search/stage0.cpp:145-146`, `data/seed_array.cpp:229-251`) per block. The leak site is not proven: the index mmap is released by `unique_ptr`, `HashSet(fp*, size)` does not own its data and `query_idx` is deleted; per-block retention of the `Deque`/`OnePassBufferedWriter` buffers is the likely cause.
- Reproduction (verified on upstream arm64, round 20 index-modes audit; `work/index-modes/c.sh`): a 0.4 MB database with a 1 MB index and an 87 KB query file, `blastp --target-indexed -c1 -p 2 -b X`: max RSS 63 / 216 / 504 / 582 MB for `-b` 0.001 / 0.00005 / 0.00002 / 0.00001 (the same runs without `--target-indexed`: about 20 MB). The upstream `--log` shows "Current RSS" rising by about 1.8 MB per reference block. Outputs are correct.
- The port's RSS stays at 13-15 MB for all of these runs (output identical).

### DIAMOND-B151: `blastp -f 104 --iterate` fails with "Sequence set index out of bounds."
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed

- Reproduction (verified on upstream arm64, round 21; `work/option-fuzz2/data`): `blastp -q q.faa -d db.dmnd -f 104 --iterate -p 1 -o out` and `--iterate faster` exit 1 with "Error: Sequence set index out of bounds." and an empty output file; `-f 0/5/6/101/103` with `--iterate`, and `-f 104` without it, succeed. Same message class as IR-3 (blastx `-F --iterate`); not traced further.
- The port writes the JSON output (66 records on that data).

Found in audit round 21.

### DIAMOND-B152: Clustering `--masking seg`: the soft-mask table undoes SEG hard masking in the shared self-search block
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/run/double_indexed.cpp:125-127,317-321,398-399, src/masking/masking.cpp:91-101
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: CF-2 (round 22)

- Cause: in a clustering self-search the target block is the query block (`run/double_indexed.cpp:398-399`, `options.target = options.query`). `--masking seg` means target-only SEG hard masking (`run/config.cpp:123-126`), applied in `run_ref_chunk` ("Masking reference", `run/double_indexed.cpp:125-127`). By then the block's soft-masking table (clustering's default `--soft-masking tantan`) has already been built by "Building query histograms" (`run/double_indexed.cpp:317-321`), and it stores the original letters of each tantan span. Every later enumeration calls `Block::soft_mask` (table not blank: `MaskingTable::apply`) and `remove_soft_masking`, which copies the saved pre-SEG letters back (`masking/masking.cpp:91-101`). SEG's hard mask inside tantan spans is therefore undone before any seed or alignment sees it. In an ordinary search the target block is masked before its own table is built, so the restored letters are the SEG-masked ones.
- Verified (round 22, instrumented upstream `work/fix32/upm`): SEG sees clean letters (no mask bits, so this is not the OF-3 out-of-bounds read that the fuzz report suspected); every `remove` after "Masking reference" writes back a 29-letter span with no `X` into a range that SEG had masked.
- Reproduction (`tests/data/round22/cf2_pair.faa`: two identical 138-aa sequences ending in a 32-residue poly-R run): `cluster -d cf2_pair.faa --masking seg -p 1` (also `linclust`, `deepclust`, any step, `--member-cover` up to 100): upstream arm64 and x86 put both in one cluster, because the R run is aligned unmasked. With `--soft-masking none`, or as `blastp -q pair -d pair --masking seg --soft-masking tantan` (separate blocks), both programs mask it, align 103 columns, and keep two singletons (103/138 = 74.6% < 80%).
- The port hard-masks the target with SEG on clean letters and keeps the mask (two singletons), as upstream does outside self-searches. Not changed.

### DIAMOND-B153: `view -f 101` (and `-f 0`) divides by zero on a DAA record with an empty transcript
- Type: validation (CWE-369)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/output/sam_format.cpp:133, src/output/blast_pairwise_format.cpp:35
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: DF-1 (round 23)

- Cause: `src/output/sam_format.cpp:133` computes the `ZI:i:` tag as `r.identities() * 100 / r.length()`, and `percentage<unsigned,unsigned>` (`src/output/blast_pairwise_format.cpp:35`) divides the same way, with no zero check. A DAA record whose transcript holds only the terminator decodes to length 0. The rest of the file is well formed (the record size and block size are fixed up), so every structural check passes.
- Verified (round 23): upstream x86_64 (under Rosetta) ends with SIGFPE (rc 136) on `view -f 101` and on `view -f 0`. Upstream arm64 exits 0 and prints `ZI:i:0` (arm64 integer division by zero gives 0), and `-f 6 pident` prints `-922337203685477580.-8`. Reproduction: `work/daa-fuzz/craft_empty_tx.py` turns a one-record DAA (`blastp -q repro/q1.faa -d data/db.dmnd -k 1 --max-hsps 1 -f 100`) into `repro/empty_tx.daa`.
- The port printed `Error: attempt to divide by zero` (rc 1) for `-f 101`. It now prints `ZI:i:0`, the arm64 value; apart from the `@PG` command line its SAM output is byte-identical to upstream arm64. Its `-f 0` percentages and `-f 6` `pident`/`ppos`/`qcovhsp` were already guarded (0 / `0.0`).

### DIAMOND-B154: MCL cluster numbering depends on thread scheduling and `-p`
- Type: nondeterminism
- Effect: wrong-result
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/contrib/mcl/mcl.cpp:418-509
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MC-1 (round 24)

- Cause: `contrib/mcl/mcl.cpp:418-509` (`MCL::run`). Worker `iThr` starts at `cluster_id = iThr` and adds `nThreads` per cluster (`:495`, `:501`), so it hands out the IDs `iThr, iThr+T, iThr+2T, ...` in the order it claims components. After its first chunk, a worker claims the next components with `component_counter.fetch_add` (`:509`), so which worker clusters which component, and therefore every cluster's ID, depends on scheduling. The IDs are not dense either: they can skip numbers. The partition is the same in every run (the sparse convergence norm aside, DIAMOND-B155). Only the labels change.
- Could not be run: the reference binary is built without `WITH_MCL`. Seen in the port, which modelled the lanes: on the round-23 `work/fix35` set, two runs of the same binary at `-p 2` differed in 44 of 119 outputs. Even the 3-sequence `tests/data/cbs/reference.faa` gives IDs 1,2,4 or 1,2,3.
- The port numbers clusters after all workers finish. It goes through the components in their sorted order (largest first, ties by first member) and through each component's clusters in local order. That is upstream's `-p 1` numbering, at any `-p`.

### DIAMOND-B155: The MCL convergence norm depends on the number of busy threads
- Type: nondeterminism
- Effect: wrong-result
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/contrib/mcl/mcl.cpp:448, sparse_matrix_get_norm
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MC-1 (round 24)

- Cause: the sparse Markov loop's convergence norm (`sparse_matrix_get_norm`) adds per-thread partial sums over strided columns. The thread count comes from `getThreads` (`:448`), which depends on how many workers have finished. So the f32 norm, and in a borderline case the `> epsilon` convergence test, can differ between runs.
- Could not be run: the reference binary is built without `WITH_MCL`.
- In the port the norm is summed sequentially (upstream's single-thread sum).

### DIAMOND-B156: EXTRA builds advertise a 56-byte Header2 record but write 52 bytes
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/data/dmnd/dmnd.cpp:61-85,410
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: GS-1, RR-2 (round 24)

- Cause: `data/dmnd/dmnd.cpp:61-70`. `operator<<(Serializer&, const ReferenceHeader2&)` writes the size prefix `sizeof(ReferenceHeader2)`. With `EXTRA`, the struct holds `char[16]`, four `uint64_t` and a 4-byte `SequenceType`, so `sizeof` is 56 because of tail padding. Only 52 bytes are written. The reader (`:72-85`, `DynamicRecordReader ... >> Finish()`) consumes the advertised 56, which takes 4 bytes from the first sequence record. `init_seq_access` (`:410`) seeks to `sizeof(ReferenceHeader) + sizeof(ReferenceHeader2) + 8`, which is the same wrong offset. Sequential readers such as `getseq` and the MCL/seqid list therefore skip the first record's start marker and its first 3 residues, then read the 4th residue as the marker, so the first 4 residues are lost. Indexed readers seek through the position array and are not affected. Non-EXTRA builds write correct files (`sizeof` is 48, as written). A non-EXTRA reader of an upstream EXTRA file is wrong too: its `DynamicRecordReader` consumes the advertised 56 bytes, not its own 48, so it also drops the first 4 residues (`work/round23-review/dmnd/db_UX.dmnd`, prefix 56: upstream `getseq` prints `AAGIVG...` for `MKVLAAGIVG...`; round 24 RR-2 corrected an earlier statement here that this case was correct). Only a 52-byte-prefixed EXTRA record, as the port's `extra` build now writes, is read correctly by an upstream non-EXTRA reader.
- Seen in the port, which replicated it under the `extra` feature (`mcl` implies `extra`): `makedb` then `getseq` printed `AAGIVG...` for a sequence `MKVLAAGIVG...` (`native_round16_cli::empty_sequence_records_keep_numbering`).
- The port writes the size of what it writes (52 with `extra`). When it reads a record advertised as exactly 56 bytes (an upstream EXTRA file), it reads only the 52 bytes present. Its sequential readers start at the end of the Header2 record they read, not at a fixed `sizeof` offset, so files from either build read correctly in both builds.

### DIAMOND-B157: `random-seqs` index computation overflows signed `int`
- Type: integer (CWE-190)
- Effect: none
- Trigger: option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: src/run/tools.cpp:75
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: ES-4 (round 24)

- Cause: `run/tools.cpp:75`, `n.insert((rand()*RAND_MAX + rand()) % r.size())`. With glibc's `RAND_MAX = 2^31-1`, `rand()*RAND_MAX` overflows `int`, which is undefined behaviour; the result is then converted to `size_t` and stored in a `std::set<unsigned>`. The selected subset depends on the compiler's treatment of the overflow and on the C runtime's `rand()`.
- The port (`extra` feature only) combines two 31-bit draws of its process-global MT19937-64 generator as `(first * 2^31 + second) % count` in `u64`, with no wrap. The subset is deterministic on every target but is not upstream's (which is not portable either).

### DIAMOND-B158: `--un`, `--al` and `--unaligned-targets` are wrong with more than one `--multiprocessing` worker
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/align/align.cpp:160-206, src/run/double_indexed.cpp:552-560,750-752
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MP-2 (round 25)

- Cause: `align/align.cpp:160-206` sets `query_aligned` and `aligned_targets` only from the worker's own alignments, and every worker writes these files for every query block (`run/double_indexed.cpp:552-560, 750-752`) to the same paths. With several workers, whichever worker writes last decides the content, and concurrent truncation and writes can interleave.
- Not runnable here (upstream multiprocessing does not run on macOS). Seen in the port, which had the same design: q.faa against db.dmnd at `-b 0.00005 -c 1` with three workers gave `--un` 123, `--al` 33 and unaligned-target 1409 lines, against 57, 93 and 1259 in a single-process run.
- The port records, per reference chunk, the queries with an alignment and the targets returned by extension (`ref_aligned_<q>_<c>` in the parallel tmpdir). The join of each query block merges them and writes the block's records to pieces (`aux_un_<q>`, `aux_al_<q>`, `aux_targets_<q>`). The join that completes the last query block writes the final files from all pieces, under the lock of `aux_done`. The files are byte-identical to a single-process run with any number of workers.

### DIAMOND-B159: Multiprocessing workers do not check that they match the `--mp-init` run
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/run/double_indexed.cpp:374-376,513-518
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MP-3 (round 25)

- Cause: the join token is pushed when the done list's length equals the worker's own `db_file.get_n_partition_chunks()` (`run/double_indexed.cpp:374-376`), and the join reads the worker's own chunk count (`:513-518`); query blocks are recomputed from the worker's own `-q`/`-b`. Nothing compares them with what `--mp-init` wrote.
- Seen in the port (same structure): workers with `-b 0.0001` after an init with `-b 0.00005` (15 chunks, 8 in the workers) joined after 8 chunks and wrote 279 of 513 lines, exit 0. Two jobs that share a `--parallel-tmpdir` wrote 127 of 513 and 0 of 319 lines.
- The port's `--mp-init` writes `mp_manifest`: the database (sequence and letter counts), the reference partition (chunk count and hash), the query mode, the output format, `--mp-self`, which of `--un/--al/--unaligned-targets` are set, and the count and content hash of every query block, plus a job id. The values are content-based, so workers on other hosts can use their own copies of the inputs. A worker fails on a missing manifest or on any mismatch, and a join fails if another `--mp-init` replaced the manifest. `--mp-init` refuses to reset a directory whose manifest belongs to different inputs while that run is unfinished.

### DIAMOND-B160: An interrupted multiprocessing join cannot be recovered
- Type: error-handling
- Effect: wrong-result
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: src/data/sequence_file.cpp:493-497, src/run/double_indexed.cpp:526
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-28); reported: unknown
- Port: fixed
- Old ID: MP-5 (round 25)

- Cause: `SequenceFile::load_dictionary` calls `close_and_delete()` on each `ref_dict` file as it loads it (`data/sequence_file.cpp:493-497`), before `join_blocks` writes the output (`run/double_indexed.cpp:526`). `--mp-recover` moves the `join_wip` token back to `join_todo`, but the dictionaries are gone, so the redone join fails and the block's output is lost.
- Seen in the port (same order): a join whose output could not be created left `join_wip_0` = TOKEN and no dictionaries; after `--mp-recover` the next worker failed with `No such file or directory`.
- The port removes the dictionaries together with the block files after the join has succeeded. A worker that ends while a join is listed as in progress with no running owner warns that the block is incomplete.

### DIAMOND-B161: Tantan masking depends on the SIMD build and the CPU
- Type: portability
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/masking/tantan.cpp:55-100, src/util/simd/vector8_avx2.h:136,143, src/util/simd/vector8_neon.h:141, src/util/simd/vector_generic.h
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-30); reported: unknown
- Port: fixed

- Affects: tantan masking (the default `--masking`, `--soft-masking tantan`, clustering) at positions whose repeat posterior lies within float rounding of `--tantan-minMaskProb`. Impact: output depends on the CPU's SIMD tier and on build flags
- Cause: `masking/tantan.cpp:55-100` (`forward_step`, `backward_step`) with the per-architecture `fmadd`/`hsum` of `util/simd/vector8_*.h`: the SSE4.1 dispatch target multiplies and adds separately and sums four lanes pairwise; the AVX2 target sums eight lanes (`vector8_avx2.h:143`) and fuses only when the build defines `__FMA__` or uses MSVC (`:136`); the NEON build fuses (`vfmaq_f32`, `vector8_neon.h:141`); the generic build sums sequentially (`vector_generic.h`). One x86 binary therefore masks differently on SSE4.1 and AVX2 CPUs; the natural-boundary fixture (`tests/data/tantan_mask/natural_boundary.tsv`) shows six records of a 1.1-billion-residue database that the default and `-march=native` AVX2 objects mask differently.
- The port uses one contract on every CPU: unfused, four-lane pairwise group sums added in order (upstream's SSE4.1 order; AUDIT_DECISIONS.md "SIMD migration round 7"). It equals upstream's SSE4.1 build; it can differ from upstream's NEON, AVX2 and generic builds at such boundary positions.
- Suggested fix: use one reduction order and no FMA in every dispatch target.

Found in SIMD migration round 7.

### DIAMOND-B162: `--tile-size 0` makes the search loop forever
- Type: validation (CWE-835)
- Effect: hang
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: src/search/hamming/kernel.h:59-65, src/search/hamming/kernel_lin.h, src/search/hamming/kernel_mutual_cov.h:89-95, src/search/hamming/kernel_self.h, src/basic/config.cpp:422
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: fixed

- Affects: searches and clustering with `--tile-size 0`. Impact: hang
- Cause: the stage-1 kernels loop with `i += tile_size` and `j += tile_size`. `--tile-size` is an unsigned option without a range check, so with 0 the loops never advance.
- Suggested fix: reject 0 when the options are checked.

The port parses the value as unsigned and rejects 0 (round 2). The notes say that upstream hung, but not whether that was seen in a run.

Found in audit round 2.

### DIAMOND-B163: An empty first volume of a BLAST database gives 0 hits
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: src/data/sequence_file.cpp:165-175, src/data/blastdb/pin.cpp:98-118, src/data/blastdb/blastdb.cpp:60-62,228-236
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: fixed

- Affects: searches against a multi-volume BLAST database (`.pal`) whose first volume has no sequences. Impact: no hits, exit 0
- Cause: the database is opened at `volumes[0]`. For a volume without sequences `raw_chunk` returns an empty chunk, and `load_parallel` takes an empty chunk as the end of the database. A later empty volume is skipped, as the next volume is looked up by sequence number there.
- Suggested fix: skip empty volumes when opening the database.

The port skips empty volumes (round 2).

Found in audit round 2.

### DIAMOND-B164: Asymmetric custom matrices are used in two orientations
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: src/dp/swipe/target_iterator.h:142,158,252,268, src/dp/swipe/banded_swipe.h:67,165, src/dp/swipe/full_swipe.h:110, src/dp/ungapped_align.cpp:42-67, src/dp/swipe/banded_3frame_swipe.cpp:375
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: fixed

- Affects: `--custom-matrix` with a matrix that is not symmetric. Impact: scores depend on the stage that computed them
- Cause: the SWIPE kernels read `M[subject][query]`, while the ungapped stages and the 3-frame traceback read `M[query][subject]`. Nothing rejects an asymmetric matrix.
- Suggested fix: use one orientation everywhere, or reject asymmetric matrices.

The port uses `M[query][subject]` everywhere (round 2). Another bug with asymmetric matrices is DIAMOND-B043.

Found in audit round 2.

### DIAMOND-B165: Single-block blastx `-F` prints `normalized_bitscore` as `inf`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: src/align/legacy/query_mapper.cpp:283-293, src/basic/match.h:300-301, src/output/blast_tab_format.cpp:614
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-26); reported: unknown
- Port: fixed

- Affects: `blastx -F <n> -f 6 ... normalized_bitscore` with one reference block. Impact: wrong output
- Cause: the legacy pipeline builds the `HspContext` without the self-alignment scores, which keep their default of 0.0. The field is the score divided by the larger of the two, so it becomes `inf`. A run with several reference blocks computes them.
- Observed (round 2): `inf` without blocking. The exact command was not recorded.
- Suggested fix: compute the self scores in this pipeline too, if the field is requested.

The port uses the self score of the frame of the alignment in every path (round 2). `approx_pident` is 0.0 in the same runs, with the cause in DIAMOND-B137. Wrong self scores without `-F` are DIAMOND-B069.

Found in audit round 2.

### DIAMOND-B166: Queries above 65535 letters crash `--swipe` and `--ext full` on x86-64
- Type: memory
- Effect: memory-error
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2026-12-27); reported: unknown
- Port: fixed

- Affects: `--swipe` and `--ext full` with a query longer than 65535 letters, x86-64 build. Impact: crash (SIGSEGV)
- Cause: not traced.
- Observed (round 7): the x86-64 build under Rosetta, which has no AVX2, segfaults with the audit's `long_q.faa` against `ldb`. Nothing is recorded for upstream on arm64.

The port finishes, with the same output on arm64 and x86-64. It aligns such queries with the scalar code (round 7).

Found in audit round 7.

### DIAMOND-B167: NaN is accepted for identity and coverage thresholds
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: src/align/culling.cpp:161-166,195, src/basic/hssp.cpp:391-394, src/dp/swipe/swipe_wrapper.cpp:372
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: fixed

- Affects: `--id`, `--approx-id`, `--query-cover`, `--subject-cover`, `--member-cover` and `--mutual-cover` with the value `nan`. Impact: the filter has no effect; undefined behavior
- Cause: the values are not checked. Every comparison with NaN is false, so no alignment is removed. `Hsp::min_range_len` also converts a value computed from the coverage to an integer, which is undefined for NaN.
- Suggested fix: reject NaN when the options are checked.

The port rejects NaN for these options (round 2). The same mistake in `--top` is DIAMOND-B005.

Found in audit round 2.

### DIAMOND-B168: One large taxid in names.dmp or nodes.dmp allocates a table of that size
- Type: resource (CWE-770)
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: src/data/taxonomy_nodes.cpp:51,53, src/data/taxonomy.cpp:72
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: partial

- Affects: `makedb` with `--taxonnodes` or `--taxonnames`. Impact: resource exhaustion
- Cause: the tables are indexed by taxid and resized to `taxid + 1`. One row with a taxid near 2^31 makes them that long. Each element is a parent, a rank or a name, the last one a `std::string`.
- Suggested fix: use a map, or an upper bound for taxids.

The port uses a vector only for taxids below 2^23 (8,388,608), and a map for the others (`src/data/taxid_table.rs`). NCBI taxids are below 4 million, so ordinary taxonomies only use the vector. Taxids up to 2^31 - 1 are still accepted, as some taxonomies have hashes for taxids. The same table is used for databases when they are read, for the taxonomy output fields, and for the parents from BLAST databases, which had the same problem. What remains: the `.dmnd` format has an entry for each taxid up to the largest one (5 bytes for a node, 1 for an empty name). A taxid near 2^31 thus still gives a database of up to 13 GB, as upstream's, which also takes time to read. Related bugs are DIAMOND-B060 and DIAMOND-B061.

Found in audit round 2.

### DIAMOND-B169: `makedb` first writes a header with an uninitialized field
- Type: uninitialized (CWE-457)
- Effect: none
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: src/data/dmnd/dmnd.h:41-52, src/data/dmnd/dmnd.cpp:100,344
- Upstream: found in 23d27d1bd210; latest checked: 23d27d1bd210 (2027-01-01); reported: unknown
- Port: fixed

- Affects: `makedb`. Impact: eight undefined bytes in a database that was not finished
- Cause: the constructor of the header does not set `pos_array_offset`. The header is written before the sequences, and again with the right value at the end. Only a file from an interrupted run keeps the undefined value.
- Suggested fix: initialize the field.

The port writes zero (GAPS.md).

### DIAMOND-B170: Searching a BLAST database reads shifted sequences and titles (after 2.1.24)
- Type: memory (CWE-125)
- Effect: wrong-result
- Trigger: default
- Input: database
- Severity: high
- Security: possible
- Evidence: reproduced
- Location: src/data/string_set.h:89-101, src/data/sequence_file.cpp:144-147
- Upstream: found in 1d162b4fefb5; latest checked: 1d162b4fefb5 (2027-01-01); reported: unknown
- Port: fixed

- Affects: searches with a BLAST database as reference, in commit 1d162b4fefb5 (2026-03-28). The tag v2.1.24 (23d27d1bd210) does not have this bug. Impact: wrong output
- Cause: `load_parallel` appends each decoded chunk to the block. `StringSetBase::append` first removes `PERIMETER_PADDING` letters from the end of the destination, and copies as many extra letters after the end of the source. An empty destination only has its leading padding, which is lost although the offsets still count it. The decoded chunk has no trailing padding, so the copy reads past its end. In v2.1.24 `append` does neither.
- Observed (2026-10-12, VALIDATION_RESULTS.md "NCBI BLAST database search audit"): a database with two sequences gives blank subject IDs and the scores 1324/179/1369/531, instead of 1480/1409/1706/1406 with the same sequences as FASTA. Fields that need a traceback fail with `Traceback error`.
- Suggested fix: restore the old `append`, or give the decoded chunks the padding.

The port copies the records and adds the padding itself (round 2).
