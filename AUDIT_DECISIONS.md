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

## Round 2 (2026-12-26)

### Fixed
- **BLAST-db search crashed** (`StringSetBase::append` assumed trailing padding
  the decoded chunks lack). Now copies records and re-pads (upstream semantics).
- **.pal aliases:** nesting depth limited to 32 (self-reference overflowed the
  stack); an alias resolving to 0 sequences is an error instead of an assert;
  empty volumes are skipped instead of ending the load (source stopped at the
  first empty volume, silently giving 0 hits).
- **Taxonomy files:** tables only grow (descending taxids shrank them); taxids
  outside 32 bits are rejected (source wrapped 4294967306 to 10); lineage walks
  stop at upstream's MAX_LINEAGE=256 with "Path in taxonomy too long" (a cycle
  looped forever; the port had also used 64 in the LCA, which is now 256).
  A mapped taxid absent from nodes.dmp is left out of the output tree instead
  of failing `-f 102` (as upstream). *Kept:* `--taxonlist`/`--taxon-exclude`
  still treat such a taxid as "not in list" where upstream errors.
  *Deferred:* one huge taxid in nodes/names still allocates a table indexed by
  taxid (up to ~2^31 entries). Revisit with a sparse map or a sanity bound.
- **blastx -F:** min ORF length is 1 when frameshift is enabled and --min-orf
  is unset (upstream `Config::min_orf_len`); the port used the 20/40 defaults,
  truncating alignments at frameshifts.
- **blastx --un/--al** keep the full query title.
- **FileStack** window is max_line_length+1 (round-1 fix rejected a line that
  exactly filled the window).
- **--tile-size** is parsed as unsigned and 0 is rejected (source hung).
- **Cascaded clustering `current_ref_block`** (uninitialized upstream) is now 1
  in every round; this reproduces observed upstream output byte-for-byte for
  cluster/deepclust/linclust at -p 1/2 on the audit inputs. The previous
  `round == 1 => 0` diverged when a `_lin` step was round 2. *Revisit* if
  upstream fixes the uninitialized field to a different value.
- **NaN for --member-cover/--mutual-cover/--approx-id/--id/--query-cover/
  --subject-cover** is rejected (source: float→int UB; port: silently 0).
- `.dmnd` taxonomy name/node counts no longer reserve memory up front.

### Decisions (kept Rust behavior, documented)
- **greedy-vertex-cover with duplicate edges:** upstream's `neighbor_count`
  swaps iterators instead of elements and over-counts; Rust does the intended
  swap. Results differ only for edge lists with duplicate pairs.
- **blastx -F normalized_bitscore/approx_pident:** upstream prints inf/0.0
  in non-blocked frameshift mode (never computed); Rust prints real values
  (upstream's blocked mode computes them too).
- **comp-based-stats 5 with --ext full:** upstream errors "Traceback with
  adjusted matrix not supported"; Rust produces the same output as banded.
  *Revisit:* restore the error for strict parity?
- **ALP Lambda/K for custom matrices** differ slightly from upstream (likely
  FMA contraction in the upstream arm64 build); deterministic. Not changed.
- **Asymmetric custom matrices:** Rust uses M[query][subject] everywhere;
  upstream SWIPE uses M[subject][query] but its ungapped stage M[query][subject]
  (self-inconsistent). Kept Rust's consistent orientation.

### Round 2 deep fixes
- **JSON (-f 104) is valid JSON.** Every record is written with a leading
  comma and the single ordered writer after the `[` header drops the first
  one (`format::JsonFirstRecord`; search/blocked join via `NativeBlockOutput`,
  `view`). Upstream's extra ',' between join tasks is not written. Records
  are otherwise byte-identical; header/footer unchanged (`--header` comment
  lines still precede `[`, as upstream). Not covered: `--unal 1` (writes a
  tabular line inside the JSON in both builds) and `--multiprocessing` chunk
  files (each chunk starts with a comma; the chunks are not one document).
- **blastx normalized_bitscore** uses the self score of the HSP's own frame
  (`query*6 + frame`) in the normal, blocked-join, MPP and frameshift paths,
  so the value no longer depends on the other queries. Blocked join derives
  the frame from `query_begin`, which upstream does not store when no
  coordinate field is requested (qframe then decodes as garbage, e.g. -3 for
  -1, in both builds); with normalized_bitscore the intermediate records now
  keep the query start, so `qframe` is also correct in that combination.
  blastp is unchanged (byte-identical to upstream).
- **realign row order** matches upstream. Cause: on hosts without the AVX2
  endpoint kernel, the scalar fallback of the FULL_MATRIX COORDS pass never
  promoted saturating 8-bit/16-bit lanes (it computed exact scores), so the
  upstream overflow re-run order was lost. It now promotes `score >= 255/65535`
  like the vector kernels (dp/swipe.rs). realign r5 and fams: identical;
  big/big2: 0/1 differing rows (was 113/251; the 1 is the known FMA
  approx_pident rounding).
- **Stage-2 ungapped saturation:** when the cutoff is >= 255, lanes saturated
  at 255 by the byte kernels are rescored with the exact scalar window score
  (`rescore_saturated`), so hits no longer depend on how many subjects share
  a seed. Cutoffs < 255 (all built-in matrices at default e-values) are
  untouched; default runs byte-identical.
- **`--custom-matrix` with `-F`** works: the frameshift penalty is passed into
  the custom matrix (`ScoreMatrix::with_frame_shift`). Upstream reads an
  uninitialized value. Same alignments/raw scores as built-in BLOSUM62 -F
  (e-values differ by the ALP Lambda/K note above).
- **Linearized stage 1 (`--linsearch`, `--lin-combo`, `_lin` iterate rounds)**
  skips the left-most filter like upstream stage2.h (only the query-linear
  mode did); lost hits (incl. identical self hits) are back, byte-identical to
  upstream on scop.faa (blastp and blastx).
- **Full-matrix band cost:** the NEON/SSE kernels (narrow i8/i16 and i32
  trace/score) compute only the rows inside the query (<= qlen per column) and
  store the trace with a stride of min(band, qlen)+2, so FULL_MATRIX (band
  qlen+tlen) is O(qlen*tlen) in time and memory like upstream. 300 aa vs
  80 kaa `--ext full`: 5.2 s/1.49 GB -> 0.21 s (RSS = the ~135 MB process
  baseline). Byte-identical to upstream for --ext full, --swipe,
  --global-ranking, --iterate, --linsearch (arm64 and x86_64-SSE via Rosetta).
  *Open:* the x86 AVX2 trace kernels (`simd_trace_upstream.rs` trace_i8/i16,
  `simd_trace.rs` i32) still loop over and store the whole band; not changed
  because no AVX2 host was available to verify. `--swipe` on arm64 is still
  ~10x upstream because its score-only FULL_MATRIX pass uses the scalar
  `full_score_endpoint` (no NEON endpoint kernel); that is linear, not
  quadratic.

### Open (queued for a dedicated fix pass)
- x86 AVX2 FULL_MATRIX trace kernels: band-wide loops/trace (see above).

## Round 3 (2026-12-26)

### Fixed
- **approx_pident** prints the alignment-time value (against the masked
  target), as upstream; the normal output path had recomputed it against the
  unmasked target (55.0 vs 100 on self hits of repeat-rich proteins, and
  contradicting --approx-id filtering). Blocked join still computes it when no
  DP value exists; global ranking recomputes (as upstream re-derives it).
- **blastx blocked qframe:** joined blastx records always store the query
  start, so the frame is decoded correctly (upstream decodes garbage from an
  uninitialized query_begin when no coordinate field is requested).
- **SAM with blastx -F** clamps a range ending one letter past the frame
  (upstream reads it out of bounds; the port failed the whole run).
- **E-value multiplication order** matches upstream (`area * (K * exp)`),
  which matters only below ~1e-308.
- **realign/recluster/reassign multi-block merge** uses an exact port of
  libc++'s priority_queue heap algorithms, so rows that tie on the key come
  out in upstream's order.
- **merge-daa** rejects inputs whose mode, matrix, gap penalties, database
  letters or Lambda/K differ from the first input (the source silently
  rescored rows with the first file's matrix or wrote a corrupt file).
  Reward/penalty are not compared (upstream writes uninitialized values).
- **File-buffer RSS:** the default 64 MB I/O buffers became fully resident.
  Size probes (`try_reserve`) and closed streams freed 64 MB blocks, and
  macOS calloc then re-zeroed them for the next `vec![0; n]` buffer;
  std's `BufReader` also zero-fills its whole capacity over our own readers.
  Buffers of 1 MiB or more (`InputStreamBuffer`, `Serializer`) are now
  anonymous mappings (`util::io::io_buf`; zero pages that become resident only
  when touched, as upstream's `new char[]`). The FASTA `BufReader` over an
  already buffered `InputFile` is capped at 1 MiB. `OutputStreamBuffer` passes
  whole-buffer writes straight through without copying them into a second
  buffer. Read and write sizes at the file level do not change. Peak RSS for
  one-sequence runs: cluster 285 -> 16 MB, blastp 142 -> 8 MB (upstream 12-34
  and 23 MB on this machine). Outputs of makedb/getseq/blastp/cluster on a
  94 MB input match the previous build byte for byte.
- **`--max-hsps != 1` alternative-HSP cost:** each round realigns every
  target that found an HSP in the last round (full matrix), often hundreds
  of times for long targets. Upstream does less only because of its alt_hsp
  copy bug (UPSTREAM_BUGS); upstream with that bug patched (`out.reserve`)
  gives the same output as the port. The port's per-row work in the narrow
  traceback kernels was scalar per lane, and late rounds run one lane at a
  time. Fixed by: vectorized flags, substitution profiles and best-cell
  tracking in the narrow kernels (one vector store per row, like upstream's
  traceback matrix); a scalar single-target path (and every i32-tier target,
  as upstream's one-channel int tier) that gives identical results, including
  the narrow tiers' promotion of saturating lanes (unit test against the SIMD
  tiers); and a rectangle fast path in the scalar recurrence. `blastp --swipe
  --max-hsps 0 --evalue 1e5 --masking 0 -p 1` on d1: 280 s -> 75 s (btop
  format; patched upstream 55 s) and 268 s -> 102 s (default format; patched
  upstream 98 s). Output is byte-identical to the previous build and to
  patched upstream.
- **--ext none** rejected (not a 2.1.24 mode; produced empty columns).
- **--unal** parsed as signed (upstream default -1); **--bin** parsed as a
  double >= 1 and truncated, like upstream.

### Decisions
- **Cascaded clustering `current_ref_block`:** upstream reads it
  uninitialized when deciding query length sorting, and audit round 3 showed
  upstream's own choice varies with dataset, thread count and super-block (its
  -p 1 and -p 2 outputs disagree on some inputs). Tried: using a real index of
  0 everywhere except the sort decision — diverged on every measured input.
  Kept the stand-in 1 for all reads: byte-identical on the round-2 inputs,
  small differences remain on some round-3 inputs. Exact parity is undefined
  here; revisit only if upstream initializes the field.
- Strictly parsed integer options reject `1e3`, `0x10`, `5.0`, `""` (upstream
  silently reads 1, 0, 5, 0 — e.g. `-k 1e3` becomes 1 target).
