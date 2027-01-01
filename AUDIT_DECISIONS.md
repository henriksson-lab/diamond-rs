# Audit decisions (to revisit)

Judgment calls made while removing replicated source bugs, UB and panics.
Policy: behave like DIAMOND 2.1.24 except where the source crashes, invokes UB,
hangs or silently produces garbage. Verified source bugs are listed in
`UPSTREAM_BUGS.md`, and deviations that are not due to them in `DEVIATIONS.md`
(both keep the IDs used here as `Old ID`). Checks that cost hot-path time or reject input the source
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
  at most 64 masks. High-weight masks (≥ ~18) were *not* rejected even though
  they exhaust memory in both implementations. *Later:* weights above 16 are
  rejected (DIAMOND-B012).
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
  on drop (not unlinked-while-open like the source). *Resolved in round 8
  (EP-1):* they are now unlinked at creation, as upstream.

### validateinput feature (opt-in)
- FASTQ quality length must equal sequence length (source never checks).
  *Later:* checked in all builds (DIAMOND-B025).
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
  *Later:* checked in all builds (DIAMOND-B025).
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
  first empty volume, silently giving 0 hits; DIAMOND-B163).
- **Taxonomy files:** tables only grow (descending taxids shrank them); taxids
  outside 32 bits are rejected (source wrapped 4294967306 to 10); lineage walks
  stop at upstream's MAX_LINEAGE=256 with "Path in taxonomy too long" (in the
  port a cycle looped forever, upstream's walks are bounded; the port had also used 64 in the LCA, which is now 256).
  A mapped taxid absent from nodes.dmp is left out of the output tree instead
  of failing `-f 102` (as upstream). *Kept:* `--taxonlist`/`--taxon-exclude`
  still treat such a taxid as "not in list" where upstream errors.
  *Deferred:* one huge taxid in nodes/names still allocates a table indexed by
  taxid (up to ~2^31 entries; as upstream, DIAMOND-B168). *Later:* large taxids are in a map.
- **blastx -F:** min ORF length is 1 when frameshift is enabled and --min-orf
  is unset (upstream `Config::min_orf_len`); the port used the 20/40 defaults,
  truncating alignments at frameshifts.
- **blastx --un/--al** keep the full query title.
- **FileStack** window is max_line_length+1 (round-1 fix rejected a line that
  exactly filled the window).
- **--tile-size** is parsed as unsigned and 0 is rejected (source hung;
  DIAMOND-B162).
- **Cascaded clustering `current_ref_block`** (uninitialized upstream) is now 1
  in every round; this reproduces observed upstream output byte-for-byte for
  cluster/deepclust/linclust at -p 1/2 on the audit inputs. The previous
  `round == 1 => 0` diverged when a `_lin` step was round 2. *Revisit* if
  upstream fixes the uninitialized field to a different value.
- **NaN for --member-cover/--mutual-cover/--approx-id/--id/--query-cover/
  --subject-cover** is rejected (source: float→int UB; port: silently 0;
  DIAMOND-B167).
- `.dmnd` taxonomy name/node counts no longer reserve memory up front.

### Decisions (kept Rust behavior, documented)
- **greedy-vertex-cover with duplicate edges:** upstream's `neighbor_count`
  swaps iterators instead of elements and over-counts; Rust does the intended
  swap. Results differ only for edge lists with duplicate pairs.
- **blastx -F normalized_bitscore/approx_pident:** upstream prints inf/0.0
  in non-blocked frameshift mode (never computed); Rust prints real values
  (upstream's blocked mode computes them too). DIAMOND-B165 and DIAMOND-B137.
- **comp-based-stats 5 with --ext full:** upstream errors "Traceback with
  adjusted matrix not supported"; Rust produces the same output as banded.
  *Revisit:* restore the error for strict parity?
- **ALP Lambda/K for custom matrices** differ slightly from upstream (likely
  FMA contraction in the upstream arm64 build); deterministic. Not changed.
  *Round 4:* the 1% difference was a port bug (wrong random generator and
  root finder, FZ-5); only ULP-level FMA differences remain.
- **Asymmetric custom matrices:** Rust uses M[query][subject] everywhere;
  upstream SWIPE uses M[subject][query] but its ungapped stage M[query][subject]
  (self-inconsistent; DIAMOND-B164). Kept Rust's consistent orientation.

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
  DP value exists; global ranking recomputes (upstream re-derives it only
  when a traceback field is requested; see round 20 OF-2).
- **blastx blocked qframe:** joined blastx records always store the query
  start, so the frame is decoded correctly (upstream decodes garbage from an
  uninitialized query_begin when no coordinate field is requested).
- **SAM with blastx -F** clamps a range ending one letter past the frame
  (upstream reads it out of bounds; the port failed the whole run).
- **E-value multiplication order** matches upstream (`area * (K * exp)`),
  which matters only below ~1e-308.
- **realign/recluster/reassign multi-block merge** uses an exact port of
  libc++'s priority_queue heap algorithms, so rows that tie on the key come
  out in upstream's order. *Superseded* by "Round 23 policy: no C++ library
  emulation" (BinaryHeap, ties in block order).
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
  copy bug (UPSTREAM_BUGS.md DIAMOND-B077); upstream with that bug patched (`out.reserve`)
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
  *Round 5 re-check:* those comparisons were made against the arm64 upstream
  build, which also has the NEON seed-mask bug (D5-1). Re-run of the c3.sh
  set (11 configurations x `-p 1`/`-p 2`) against upstream with only the
  NEON mask fix (`upmask`) and with only `current_ref_block = 1` (`upcrb`):
  all 11 `-p 2` runs are byte-identical to `upmask`; at `-p 1` every
  remaining difference disappears with one of the two fixes (cl1/cl3 equal
  `upcrb`; dc1 equals `upmask`), except deepclust on b.faa (dc2 `-p 1`), which
  needs both fixes at once (6 lines vs upmask, 8 vs upcrb) and was not
  verified because no upstream build with both exists. No unexplained
  difference remains.
- Strictly parsed integer options reject `1e3`, `0x10`, `5.0`, `""` (upstream
  silently reads 1, 0, 5, 0 — e.g. `-k 1e3` becomes 1 target).

## Round 4 (2026-12-27)

### Fixed
- **blastx -F output aborted at a frameshift after the last codon of a frame
  (P2-1).** The query position there equals the frame length. Pairwise (-f 0)
  and XML (-f 5) looked up the midline score for every op although
  `midline_char` reads it only for substitutions; `sseq` indexed the query
  letter. The score is now looked up for substitutions only
  (`HspContextIterator::midline_score`), so -f 0/-f 5 match upstream byte for
  byte. Upstream read one letter out of bounds there.
- **blastx -F `sseq` printed a query letter for every frameshift (P2-2).**
  Frameshift ops consume no subject letter; `sseq` now skips them and equals
  `full_sseq[sstart-1..send]` (65 of 196 rows on parity2/v1 at -F 15 had an
  extra letter). This diverges from upstream on purpose (UPSTREAM_BUGS.md DIAMOND-B081).
- **Default-build `view` skipped upstream's output-format checks (P2-4).**
  `qqual`/`full_qqual` print `*` (a DAA holds no quality), and taxonomy fields
  and `-f 102` fail with "Taxonomy features are not supported for the DAA
  format.", as upstream's `init_output`.
- **`--ext global` "Traceback error." (R4-1).** Upstream walks back while
  `score < end_score` and fails when it stops above the end score; that rule
  is only exact for local alignment. Two causes, both handled in the narrow
  traceback kernels (portable and AVX2):
  - a semi-global path can have a prefix with a negative total, so the walk
    overshoots. The walk now stops at the first point where the sum equals
    the end score. That is the same point whenever upstream succeeds; when
    upstream overshoots, the walk continues to the next such point.
  - the narrow tiers saturate at their minimum, so a path through very
    negative cells gets too high a score and no point of the walk reproduces
    it. Such a lane is promoted to the next score width, like a lane that
    saturates at the maximum. A semi-global lane that reaches the i32 tier is
    aligned locally there (that tier has no semi-global mode); no case was
    seen.
  Checked: on the round3-review e1/e2 queries (4 option sets, 272
  query runs), every run where upstream succeeds is byte-identical (223); the
  49 where upstream fails now succeed. The local-alignment mismatch stays an
  internal error with upstream's message.
- **Scalar single-target path on AVX2 hosts (R4-3).** Its narrow-tier rules
  copy the portable SSE4.1/NEON kernel. On x86_64 with AVX2 the narrow tiers
  run the AVX2 port instead (saturating bias add, its own promotion rules), so
  a target alone in its batch could get a different result than in a full
  batch. Narrow-tier targets now take the scalar path only where the portable
  kernel is the one selected (`portable_narrow_kernel_selected`); the i32 tier
  is unchanged. arm64 behavior is unchanged.
- **Invalid residue codes in a .dmnd (FZ-1).** Every .dmnd sequence reader
  (`decode_stored_letters`, in the per-letter conversion they already do)
  rejects a stored byte whose low 7 bits are not a letter code (the 0x80 bit
  is makedb's seg mask) with "Invalid sequence letter in database file.".
  This covers search, blocked search, clustering, getseq and makeidx. Codes
  26/27 would also alias the transcript's frameshift encodings. Upstream
  crashes (SIGSEGV) on these files.
- **DAA query letters (FZ-2):** 5-bit codes 26..31 and 3-bit codes 5..7 are
  rejected when the query record is decoded ("Invalid DAA file: corrupt query
  sequence.").
- **DAA query_begin past the query (FZ-3):** `Hsp::parse_with_query` checks the
  begin and end positions also when the transcript is empty, and the `qseq`
  writer no longer slices with begin > end.
- **BLAST .pin offsets (FZ-4):** when the index is loaded, the last header and
  sequence offsets must not exceed the .phr/.psq file sizes ("Invalid BLAST
  database index file."). A 69-byte .pin made getseq/blastp allocate and
  zero-fill 4 GB before failing; now peak RSS stays at 4 MB.
- **`-d -` for cluster/linclust/deepclust (US-1).** The workflows read their
  input several times; for stdin the second open adopted whatever file held
  fd 0 by then (a spill file) and failed. A stream input (`-`, a FIFO/char
  device, a `/dev/...` path) is now copied once into a temporary file
  (removed at the end) and the workflow reads that, so the output equals the
  output for the file itself and upstream's (200-row test: cluster, linclust,
  deepclust, `cluster -M 1M`). `cluster -d /dev/stdin` also works now
  (upstream: "Input file seems to be empty"). Stdin adoption is guarded by a
  claim flag like stdout (a second adoption fails with "Error opening file
  -"), and the fdopen error path no longer closes a descriptor still owned by
  a `File`.
- **Concurrent worker exit (US-2).** `exit_source_worker_error` takes a
  process-wide lock it never releases, so only the first failing join worker
  prints and exits; it calls `std::process::exit` (which also serializes
  against an exit on the main thread on Linux) instead of `libc::exit`.
- The comment at `output/pairwise.rs` claiming exact parity for pairwise
  coordinates now states that upstream truncates at exact powers of 10 and the
  port does not (P2-5, UPSTREAM_BUGS).

### Decisions
- **Mapped taxid missing from nodes.dmp (P2-6).** Upstream fails rank and
  lineage fields (`sskingdoms`, `skingdoms`, `sphylums`, `slineages`,
  `s<rank>`) with "No taxonomy node found for taxon id N"; the port prints `0`
  (sskingdoms/skingdoms/sphylums) or `N/A` (slineages, s<rank>) and exits 0.
  A taxonmap and nodes.dmp from different NCBI dumps are common, and one
  stale accession should not cost the whole run. Kept the tolerant output;
  `staxids`, `sscinames` and `-f 102` are identical to upstream.
- **`--ext global` result where upstream fails:** a valid alignment with the
  reported score is printed (see Fixed); it can differ from what a corrected
  upstream would print, but upstream has no defined result there.
- **A .dmnd piped to `cluster -d -`:** the temporary copy is a regular file,
  so it is detected as a .dmnd and clustered; upstream (like the port
  before) always reads `-` as FASTA. Not compared further.

### Fixed (performance pass)
- **Taxonomy output fields were O(rows x taxa) (P2-3).** `TaxonomyTree::rank`
  and `taxon_scientific_name_bytes` scanned every loaded node per lookup, and
  lineage/rank fields call them once per lineage step and row. The tree now
  keeps two `Vec<u32>` indexes by taxid next to `parent_map` (first node with
  the taxid; first with a non-empty name), as upstream indexes its rank/name
  vectors by taxid, so the lookups are O(1) with the same results. Memory:
  8 bytes per taxid up to the largest loaded taxid (about 24 MB for the full
  NCBI range; peak RSS on the test database unchanged at 190 MB). parity2/tax2
  (77,341 rows, about 160k loaded taxa), `-p 2`: rank/lineage fields
  36.2 s -> 1.06 s (upstream 0.63 s); `sscinames` 11.4 s -> 0.75 s (0.62 s);
  blocked `-b 0.001 -c 1` 12.1 s -> 0.66 s (0.39 s). Output identical to the
  previous build and to upstream, also for `-f 102`.
- **`--max-hsps != 1` / `--swipe` memory and time (R4-2).** Root cause:
  upstream aligns a full-matrix target whose DP exceeds `max_swipe_dp` (1e6
  cells) and whose HSP values need no transcript (bins `SCORE_BINS..BINS`)
  without a traceback matrix: the forward pass carries identities/length in
  `ForwardCell`s, the reversed pass mismatches/gap openings in `BackwardCell`s
  (`stat_cell.h`, `full_swipe.h` with `Matrix<Cell>`). The port ran its
  traceback kernels there, which store one byte per cell and lane: 1.5 GB at
  `--max-hsps 1`, 2-3 GB at 0/3 for a 6 kb query against a 15 kb subject.
  On a memory-limited machine that alone explains the reported 1029 s.
  The port now has those configurations (`dp/swipe/stat_full.rs`): the
  scalar recurrence and a 4-lane NEON kernel (arrays elsewhere) with
  upstream's asynchronous lane refill, O(query length) memory. The narrow
  tiers are emulated in i32 with upstream's promotions: a target is promoted
  when its score reaches 255/65535 or when the statistics of its best cell
  reach the tier maximum (`overflow_stats`; the traceback path never promoted
  on statistics). Targets whose narrow-tier rules are only known for the portable
  kernel (`scalar_lane_plan` returns None: AVX2 hosts, semi-global mode) keep
  the traceback kernels. Unit tests check the lane kernel against the scalar
  one and hand-computed statistics.
  Numbers (round3-review qrest vs e1, `--swipe --matrix PAM30 --evalue 1000
  -p 2`; old -> new, patched upstream in brackets): `--max-hsps 1` 6.2 s /
  1.57 GB -> 4.7 s / 57 MB [2.1 s / 43 MB]; `--max-hsps 3` 18.8 s / 2.05 GB
  -> 11.5 s / 71 MB [8.2 s / 44 MB]; `--max-hsps 0` 252 s / 2.89 GB ->
  204 s / 67 MB [195 s / 45 MB]. Unpatched upstream takes 3-4 s at 3/0 only
  because its alt_hsp bug drops HSPs (976/986 lines instead of 1276/2744).
  Output is byte-identical to patched upstream (1, 3, 0) and to the previous
  build there. Comparison suite (35 runs: blastp/blastx, `--swipe`, `--ext
  full`, alt-HSP rounds at `--max-hsps` 0/2/3, BLOSUM62/PAM30/BLOSUM45,
  comp-based-stats 0-4, coverage/identity filters, -f 0/6 with
  IDENT/LENGTH/MISMATCHES/GAPS fields): all 32 runs where patched upstream
  succeeds are byte-identical to it; 34 are identical to the previous build.
  The exception, `--swipe --subject-cover 30 --max-hsps 2`, now has 3 more
  rows, the same as upstream (the previous build's traceback path dropped
  them; the cause was not traced further). (cbs 2-4 with `--max-hsps 3`: upstream fails "Traceback with
  adjusted matrix not supported", unchanged.) SIGTERM: the port has no
  SIGTERM handler or signal mask; `timeout 10` ends both the old and new
  build after 10.0 s (rc 124), so the 1029 s run was not ignoring the signal
  (most likely the machine was swapping the 2-3 GB process).
- **ALP (custom matrix Lambda/K) followed a different random stream (FZ-5).**
  Two port bugs, found by tracing the port against upstream's ALP built as a
  harness: (1) `alp_data::ran2` returned C `rand()` (pvalues `ran3`) and the
  NJN generator was never seeded; upstream's `ran2` is
  `Njn::Uniform::variate<double>(0,1)`, seeded with the ALP seed in
  `init_main_class_members`, and `simulate_next_alp` also drew its
  importance-sampling steps from `ran3`. (2) `calculate_lambda` inlined a
  bisection with a different stopping rule (`width > eps` instead of
  `half-width > eps`) and tie test instead of calling
  `alp_reg::find_tetta_general`, moving the root by up to 1e-10, which feeds
  the realization-count decisions. With a different stream the simulation
  took a much longer branch for the one-cell-off BLOSUM62 matrix (2.4 GB,
  14 s). Both now follow upstream, and the final parameters
  are equal to upstream's built without FMA contraction (lambda bit-identical;
  K and a/alpha/sigma within a few ULP of the FMA-contracted upstream binary,
  e.g. K 0.0477969337287748805 vs 0.047796933728774887). asym.txt:
  2445 MB / 14.0 s -> 115 MB / 0.4 s (upstream 90 MB); printed Lambda/K and
  the search output equal upstream for seeds/mat.txt, asym, sym_EF, asym_AR
  and asym_WW at `--comp-based-stats 0` and 1 (Lambda/K were off by up to 1%
  before, so custom-matrix e-values change toward upstream). Upstream's ALP
  also decides some realization counts from wall-clock time; on a much slower
  machine both can take another branch.

### Open
- R4-2 on x86_64 AVX2 hosts: the narrow full-matrix tiers there still use
  the traceback kernels (memory O(cells)) because the scalar emulation of the
  AVX2 narrow-tier rules is not verified; the i32 tier uses the new path.

## Round 5 (2026-12-27)

### Fixed
- **Stream `-d` for realign/recluster/reassign (R5-1, R5-2).** Round 4 copied
  a stream input (`-`, a FIFO, a `/dev/...` path) to a temporary file only in
  the cluster/linclust/deepclust loader. These three commands open the
  database through `NativeDatabase::open_source_with_buffer_owned_path`,
  which makes a metadata pass, rewinds and reads again, so the second read
  saw an empty stream: realign/recluster panicked in `Block::oid_begin`
  (`unwrap` on an empty block), reassign failed with "Subdatabase OID out of
  range.", `-d /dev/stdin` failed with "Input file seems to be empty.". The
  copy helper (`is_stream_input`/`copy_stream_input`, now in
  `commands/cluster_database.rs` and shared with `cluster_cmd.rs`) runs in
  that open path; the copy lives as long as the database and is removed with
  it (kept with `--no-unlink`). Output from `-d -`, `-d /dev/stdin` and gzip
  on stdin equals the output for the file; realign and recluster from the
  file equal upstream (upstream gives SIGSEGV on `-d -`; its reassign fails
  with "Block::ids()" on this input, from the file and from stdin).
  `Block::oid_begin`/`oid_end` return an error for an empty block and
  `oid2block_id` no longer unwraps, so an empty block is a clean error.
- **Huge `-c/--index-chunks` (F2-1).** The seed-partition count is
  2^bit_length(4 x threads x chunks); `-c 2147483647` used 36 GB. Values above
  1024 (`MAX_INDEX_CHUNKS`) are clamped where the option is read. Results do
  not depend on the chunk count (checked 1, 4, 100, 1024, 10^4, 10^6,
  2^31-1, 2^32-1: identical to upstream's default output). `-c 10^6`:
  225 MB / 18.9 s -> 7 MB / 0.02 s; `-c 2^31-1` (blastp and blastx): 7 MB.
- **Huge `-g/--global-ranking` (F2-2).** The ranking table holds `queries x N`
  entries, but each query keeps at most one entry per database sequence
  (merge_hits deduplicates by OID), so `N` is capped at the database sequence
  count (`effective_global_ranking_targets`; native, cluster and DNA
  drivers). Every table read and the culling test `n < N` give the same
  result. A width above PTRDIFF_MAX/8 (2^60-1) is not capped, so `-g 2^63-1`
  still fails with upstream's "cannot create std::vector larger than
  max_size()". The 2x peak was `ExtendConfig { ranking_table: table.to_vec() }`
  in `commands/global_ranking.rs`; the table is now moved. `-g 10^7` on
  5 queries: 770 MB -> 7 MB (upstream 392 MB); `-g 2^31`: 7 MB; d dataset
  (687 queries x 2902 targets) `-g 2902`: one table (+16 MB, upstream
  +14 MB), `-g 100000`: 54 MB (upstream 549 MB). Output identical to
  upstream for `-g` 5/1000/10^7 and 100/2902/100000.
- **ALP for custom matrices: speed (F2-3).** Profiled with `sample`: the
  time went to `increment_H_weights_*` and `increment_W_weights` (per-element
  `self.` Vec reloads, bounds checks, `Vec<Vec>` score lookups), to
  `array::increase_elem_by_1` (not inlined; its left-growth rebuilt the buffer
  through a zeroed vector and a per-element copy) and to `set_elems`. The
  inner loops now work on local slices with a cached score-matrix row/column
  (same arithmetic in the same order; no FMA contraction in Rust); array
  growth is out of line and uses bulk copies. CPU (user): mat.txt 11/1
  0.45 -> 0.22 s (upstream 0.22), 1000/100 0.24 -> 0.11 s (0.11),
  10000/1000 1.70 -> 0.73 s (0.72), m_x2 15/3 1.62 -> 0.70 s (0.74),
  20000/2000 3.47 -> 1.17 s (1.13).
- **ALP for custom matrices: memory counter (F2-3, root cause of the
  divergence).** Upstream sizes its realization counts from
  `alp_data::d_memory_size_in_MB` (`limit_by_memory`, and the `d_max_mem`
  = 1024 MB stop in the preliminary and killing loops); every `alp` object
  and `array` updates it through a shared `alp_data*`. The port's `alp`
  objects own clones of `alp_data` and its arrays had no accounting, so the
  counter stayed near zero: from gap penalties of about 15000 upstream took
  the memory-limited branch and the port did not (mat.txt 15000/1500:
  Lambda 0.321046 vs upstream 0.320929; 20000/2000: 0.321046 vs 0.320851),
  and at 100000/100000 the port ran past the time budget and failed where
  upstream succeeds. The counter is now an `Arc`-shared `MemoryCounter`;
  arrays count growth/`set_elems` and release on drop (clones do not
  count); `alp` releases its vectors, states and array objects on drop as
  `~alp` does; `d_alp_obj`/`d_alp_states` growth, `alp_data`'s own tables
  and C++ `sizeof` values (alp 576, state 136, array_positive 32, array 48,
  measured with upstream's headers) are used. Checked with an upstream build
  that traces the counter (`work/fix7/buildalpinst.sh`): at 11/1, 15000/1500
  and 20000/2000 all 1434/2896/1778 trace values are bit-identical (only the
  wall-clock `limit_by_time` differs). Lambda/K and search output now equal
  upstream for 13 matrix/penalty cases (mat.txt 11/1, 20/2, 1000/100,
  10000/1000, 15000/1500, 20000/2000; asym, sym_EF, asym_AR, asym_WW 11/1;
  round-4 m_b62 9/2, m_x2 15/3, m_d1 15/3) and for the fix6 matcmp set at
  cbs 0 and 1. RSS at 20000/2000: 2239 -> 1873 MB (upstream 1814 MB);
  1000/100 unchanged at 282 MB (upstream 160 MB). 100000/100000 (5-6 GB in both) was not run on this
  machine.
- **blastx `--lin-stage1` message.** "Translated query length sorting indexes
  uninitialized source-query metadata..." is now "Option --lin-stage1 is not
  supported for translated searches (blastx)." (upstream: "Error: vector",
  SIGSEGV with -F).
- Doc comment of `window_ungapped_best` (`dp/ungapped_simd.rs`) states that
  the scalar path below four subjects is upstream's x86 behavior, not arm64.

### Decisions
- **Ungapped stage-2 window on arm64 (D5-1).** Upstream's NEON kernel scores
  seed-masked subject residues as 0 and aarch64 always takes it; x86 masks
  them. The port follows the x86 semantics on every platform. Self-searches
  (cluster, deepclust rounds) differ from the upstream arm64 build (deepclust
  on determinism/d: 12-35 rows) and match upstream with the mask fixed
  (`upmask`: deepclust `-p 2/4`, cluster/linclust `-p 2` byte-identical;
  normal blastp is unaffected).
- **`--ext full` with cbs 2/3 (R5-3).** Upstream's full-matrix score/stat
  path (`full_swipe.h:166`, `CBSBuffer(..., 0)`) adds the Hauser query bias
  also to lanes that use a composition-adjusted matrix; the banded kernel
  (`banded_swipe.h:245`, `cbs_mask`) and the traceback do not. The port's
  `stat_full.rs` masks those lanes like the other paths, so `--ext full
  --comp-based-stats 2|3` differs from upstream (+~30 bits on long targets,
  some identity/length values) wherever a target gets an adjusted matrix in
  the stat path. The round-4 byte-identity claim for cbs 0-4 holds only when
  no such target occurs. Same reasoning as "cbs 5 with --ext full".
- **`--swipe` approx_pident without identity fields (R5-4).** Upstream picks
  the score-only bin (`swipe_wrapper.cpp:100`) and its forward-only round
  never fills `approx_id` (`full_swipe.h:52-58`), so it prints 0.0; the port
  prints the computed value (as for blastx -F approx_pident).
  `--swipe --approx-id` filtering and `--ext full` are identical to upstream.
- **Upstream `cluster -d -` (R5-5)** clusters worse than from the same file
  (14 of 48 members left as singletons; also deepclust and
  `--cluster-steps faster_lin fast`). The port's stdin output equals its file
  output and upstream's file output; a stdin-vs-stdin comparison with
  upstream differs.
- **`-c` above 1024 is clamped, not rejected**: upstream accepts any value and
  results do not depend on it, so a value up to 1024 behaves exactly as
  before and a larger one behaves like 1024 (except for time/memory).

### Open
- `--global-ranking` is ~3x slower than upstream on the determinism/d set
  (687 queries x 2902 targets, `-p 2`: 2.6 s vs 0.8 s user; default mode
  0.54 s vs 0.49 s). Not investigated in this round.
- ALP at 100000/100000 (F2-3's failing case) was not re-run: both
  implementations need 5-6 GB. With the counter and the speed now matching
  upstream it should take upstream's branch; ALP's time thresholds remain
  wall-clock based in both, so a very slow or suspended host can still change
  the result.
- deepclust b.faa `-p 1` (needs both D5-1 and `current_ref_block` fixed in
  upstream) not verified.

## Round 6 (2026-12-27)

### Fixed
- **`--taxon-k` kept one target per query in blocked and `--iterate` runs
  (OD-1, High).** `requested_search_taxonomy_flags` (`commands/blastp.rs`)
  added `TAXON_MAPPING | TAXON_NODES` for `--taxon-k` but not `TAXON_RANKS`,
  which upstream adds for taxon culling (`run/double_indexed.cpp:794`).
  Without the rank table `species_rank_ids` found no species, and
  `TargetCulling::cull_records` (`taxons_exceeded 0 == taxon_ids.len() 0`)
  rejected every target after the first. Hidden when an output field needs
  ranks (`sphylums`, ...). The same function feeds every search path
  (unblocked, blocked join, multiprocessing, blastx); clustering never sets
  `taxon_k`, and `run/double_indexed.rs` already had the upstream rule.
  `work/options-diff/taxk.sh` (blocked `-b 0.00002 -c 1`, `-b 0.001`,
  `--taxon-k 2 -k 50`, `--top 20`, `--iterate`, `-f 0`, `-f 102`, `-f 100`
  viewed) is now byte-identical to upstream in all 12 cases (was 200/5000
  rows etc.). Regression test `blocked_taxon_k_without_rank_fields_matches_upstream`
  (`tests/native_block_taxonomy.rs`, upstream-generated expected files,
  blastp and blastx, `--taxon-k 1/2`).
- **`--swipe --iterate` repeated every hit once per round (OD-2).** Deliberate
  divergence (UPSTREAM_BUGS.md): upstream applies the already-aligned mask
  only to seed enumeration, so the full-matrix path re-aligned every query in
  every round. The port now skips queries in the round's `round_query_skip`
  mask in the SWIPE path too (`process_query` and `process_translated_query`
  in `commands/blastp.rs`). `--swipe --iterate` and `--swipe --iterate fast`
  are byte-identical to `--swipe` (156 rows on parity-sweep/d1, was 617/312);
  on a set with equal-score hits only the order of tied rows differs (the
  iterated run goes through the join, as without `--swipe`). Test `swipe_iterate_reports_each_hit_once` (`tests/native_round6_cli.rs`).
- **Stream detection treated every `/dev/` path as a stream (R6-2).**
  `is_stream_input` (`commands/cluster_database.rs`, used by
  realign/recluster/reassign and cluster/linclust/deepclust) returned true
  for any path under `/dev/`, so a regular file on a RAM disk such as
  `/dev/shm/db.faa` was copied byte for byte into the temporary directory
  first (double disk use; a read-only or small tmpdir failed). Now only `-`,
  `/dev/stdin`, `/dev/fd/N` and `/proc/self/fd/N` count by name (they may
  share the file offset with an inherited descriptor); every other path is
  classified by metadata (FIFO, character device, socket = stream; regular
  file or directory = opened directly). Unit test `stream_input_classifier`
  (aliases, nonexistent `/dev/shm/...`, `/dev/null`, a regular file, a
  directory, a FIFO).
- **ALP kept a deep copy of the `alp_data` tables per realization (R6-1).**
  Each `alp` object owns a clone of `alp_data` (C++ holds an `alp_data*`);
  the clone copied `d_smatr`, the `d_RR*` vectors and sums, `d_is`
  (importance sampling tables, `d_exp_s`) and `d_r_i_dot`/`d_r_dot_j`, about
  19 KB per object and ~20,500 live objects for the asymmetric matrix at
  11/1. These read-only tables are now `Arc`-shared (`stats/sls_alp_data.rs`;
  built once, `Arc::make_mut` only while the sole owner sets them up), so a
  clone copies only scalars and the small randomization record. The
  `MemoryCounter` accounting is untouched (it charges C++ `sizeof` constants,
  not Rust sizes). Max RSS, before -> after (upstream): asymr 11/1
  954 -> 448 MB (351), diag 11/1 437 -> 283 (251), diag 15/2 134 -> 52 (47),
  dbl 30/5 111 -> 48 (46), trip 45/2 140 -> 53 (46); the memory-limited
  dbl 15000/1500 and trip 18000/1800 cases use the same RSS as upstream
  (1674/1675 MB, 1431/1435 MB). Lambda/K and output are unchanged and equal
  upstream for all of these (asymr differs from upstream only through the
  tantan bug) and for the fix7 matcmp set (5 matrices x cbs 0/1). The
  remaining ~100 MB in the asymr case are per-object states and allocator
  overhead, which C++ has too in a different layout.
- **`--masking` is matched exactly, as upstream.** Rust accepted `SEG`,
  `NONE`, `Tantan` (case-insensitive); upstream's
  `EnumTraits<MaskingMode>::from_string` is an exact-case map and rejects
  them. Decision: reject like upstream (no reason to accept more), and list
  the permitted values in upstream's order ("none, seg, tantan"; `0`/`1`
  are accepted but unlisted, as upstream). Applies to search, cluster and
  view (`dispatch_os.rs`, `view.rs`, `MaskingMode::parse`).
- **P6-1: score-only endpoint DP ran scalar on arm64.** The SWIPE endpoint
  kernels (`dp/swipe/simd_endpoint.rs`) existed only for AVX2, so on arm64
  `--swipe`, `--global-ranking`, `--ext full`, realign and score-only
  output used the scalar fallback (~20x slower than upstream). Added
  `dp/swipe/simd_endpoint_neon.rs` (now `simd_endpoint_pair.rs`, XP-1): a generic kernel over NEON register
  pairs (32 x i8 or 16 x i16, the AVX2 lane counts). It copies upstream
  swipe: the DELTA bias, saturating arithmetic, the wrapping row counter,
  "best == lane MAX" overflow (then promotion 8 -> 16 -> 32 bit, C-2), and
  ties (last row within a column, first column across columns). The
  standard profile uses `vqtbl2q_s8` on the (low, high) matrix rows, which
  matches the AVX2 `pshufb`. CBS and custom profiles are gathered. Banded
  and batched full-matrix entry points use the existing dispatchers. A new
  `endpoint_full_many` refills lanes over any number of targets, like
  upstream's AsyncTargetBuffer. Results do not depend on lane assignment,
  and `full_matrix_output_order` already replays upstream's order. The
  parallel swipe path on arm64 fetches `channels * 4` targets per call, so
  the refill keeps all lanes busy. x86 keeps its chunked AVX2 path
  (`cargo check --target x86_64-apple-darwin` passes, including tests).
  Unit tests compare every kernel with a scalar saturating model on random
  input: BLOSUM62/45, PAM30, CBS-adjusted matrices, semi-global, and the
  8/16-bit saturation limits. CPU (user+sys) old -> new, upstream in
  brackets:
  - q20 `--swipe` 48.3 s -> 1.68 s [2.12 s];
  - q50 swipe variants (p1/2/4, score-only/coords, cbs 0/2/3/4, BLOSUM45,
    PAM30, gap 7/2, custom 22/2) ~120 s -> ~4.1 s each;
  - long sequences 67 s -> 2.7 s; short sequences 7.8 s -> 0.75 s;
  - blastx `--swipe` 1623 s -> 44 s;
  - `--global-ranking` 3.02 -> 1.57 s [1.32 s];
  - `--ext full` 2.87 -> 1.50 s;
  - all-vs-all score-only 11.0 -> 6.8 s;
  - realign 4.93 -> 3.02 s.

  All outputs are byte-identical to the old build. These cases also equal
  upstream: swipe q20, `--global-ranking`, `--ext full`, score-only,
  coordinates, blastx score-only and default. Same results for cbs 0-4,
  custom matrices, blastx, cluster, deepclust, linclust and realign. Cases
  that fail do so identically in old, new and upstream (ALP failure for an
  11/1 custom matrix, global ranking with cbs 3).
- **P6-2: blastp captured a whole query block before writing.** The direct
  (non-iterated, no global ranking, all targets) blastp path collected every
  query's matches in `NativeSearchCapture` and wrote them in
  `finish_query`, so an all-vs-all run held every alignment of the block.
  `run_impl` now takes an optional per-query stream callback
  (`StreamedQuery`, `QueryStream`). `LiveSink` already emits in query order
  under its lock. `native_double_indexed::run_reference` uses the callback
  for that case and writes each query immediately: unaligned-target marks,
  aux `aligned` flags, `remap_direct_query`, incremental taxonomy load and
  `write_query_bytes` with the oid and self-alignment scores
  `finish_query` used. The dictionary and taxonomy are built incrementally
  in query order, so ids and output are unchanged. Capture remains for
  `--iterate`, global ranking, prepared/target-subset queries and blastx.
  Clustering's direct case (`cluster_double_indexed`) now converts each
  query's matches to edges as they arrive instead of capturing them. The
  alias path moves its records instead of cloning them. All-vs-all peak RSS
  (db.faa): -p 1/2/4 151/152/153 MB -> 80/81/84 MB, DAA 154 -> 94 MB. With
  the P6-3 allocator it is 75 MB [upstream 66-70 MB]; output equals
  upstream. Verified old vs new: formats 0/5/6 (also many fields)/100/101
  (only the `@PG CL` binary path differs)/102/103/104, DAA + view, `--unal`,
  `--un/--al` (+ formats), `-p 1/2/4`, blocked (`-b`, `-c 1`, DAA), several
  query blocks, `-k 1/0`, `--top`, `--max-hsps`, `--query-cover`,
  `--no-self-hits`, `--iterate`, `--global-ranking`, FASTA database,
  stdout, gzip, blastx (`-F`, `--un`), sensitive.
- **P6-3: cluster/deepclust peak memory ~2x upstream.** After P6-2 the
  remaining difference was mostly the allocator, not live data. On current
  macOS, freed large and small blocks stay dirty in the process footprint
  ("Malloc Large/Small (empty)"), and `malloc_zone_pressure_relief`
  returns 0 bytes (checked with a C test that freed 800 MB and got none
  back). The search frees seed arrays and join buffers of a different size
  after every index chunk, shape and clustering round. Upstream reuses
  fixed seed buffers instead. In the last cascade round only 20 MB were
  live but the footprint was 146 MB. The binary now installs
  `util::system::ReleasingAllocator` (macOS only, `main.rs`): blocks of
  1 MiB or more are `mmap`ed and `munmap`ed on free. Realloc first tries to
  extend in place through an address hint, never with MAP_FIXED. Smaller
  blocks use the system allocator. A 64 KiB threshold measured worse
  (126 MB). Output does not depend on addresses, and CPU is unchanged
  (self-search 9.3-10.8 s in both). Peak RSS old -> new [upstream]:
  - cluster 194 -> 135 MB [90];
  - deepclust 173 -> 130 MB [79];
  - all-vs-all blastp 150 -> 75 MB [70].

### Decisions
- **Upstream-only bugs recorded, port unaffected:** `--iterate` with more
  than one round and `-f 102` (SIGBUS) or `-f 100` ("Unexpected end of
  file.", empty DAA); blocked/iterated blastp `full_sseq` (empty `Error: `);
  `-g` >= 2^61 (size_t wrap, SIGSEGV; R6-3); realign/recluster/reassign hang
  on a FIFO `-d` (R6-4); the PAM250 tantan entry now also covers asymmetric
  custom matrices. All in UPSTREAM_BUGS.md.
- **Kept as is (low severity, options-diff):**
  - `getseq --seq 0` fails "Invalid sequence number: 0" (upstream prints
    nothing; `atoi - 1` wraps): strict-parsing policy.
  - The `-o` file is not created/truncated when option validation fails
    (upstream truncates it before failing): no valid run is affected and
    keeping the old file is safer.
  - gzip header OS byte 0x03 vs upstream 0x13: the decompressed content is
    identical; the byte is informational.
  - Multiprocessing work-file names (`align_todo_0` vs `align_todo_000000`):
    the worker formats cannot be mixed between the builds anyway, and the
    upstream macOS build hangs (U2).

### Open
- **x86 endpoint DP has no lane-refill kernel.** `endpoint_full_many` is
  arm64-only. x86 keeps the chunked AVX2 batches (already SIMD), so swipe
  on x86 may idle lanes on mixed lengths. The output order is the same.
- **blastx still captures the query block.** Translated queries need the
  per-frame merge in `finish_query`, so streaming is not used for blastx.
- **Cluster memory gap (~45 MB over upstream).** The remaining live data
  is three copies of the input records (load_query, cascaded round,
  search; ~2.4 MB each), separate query/target blocks (as upstream),
  ~50 MB of retained small-block regions from the hash-join hit arrays
  (below the 1 MiB threshold), and seed arrays plus join output at the end
  of each join, which upstream also has.
- **Cluster runs almost single-threaded.** (Resolved in Round 7, PAR-2.) `cluster -p 2/4` wall time is
  about equal to CPU time (13-14 s; upstream 5 s wall, 10 s CPU), mostly
  in the Linclust40 round. Not part of P6; needs its own profile.
- **All-vs-all blastp CPU is ~1.8x upstream** (9.3-10.8 s vs 5.4-5.6 s,
  db.faa -p 2) and unchanged by this round.

## Round 7 (2026-12-27)

### Fixed
- **R7-RR-1 (High): full-matrix SWIPE wrapped large gap penalties into the
  8/16-bit lanes.** Upstream `full_swipe.h:156` splats `gap_open+gap_extend`
  and `gap_extend` into the score lane type. With penalties above
  `i8::MAX` (or `i16::MAX`), the splat wraps, so the 8/16-bit tiers return
  wrong scores, and the saturation check misses them. Example: 250/10 gave
  1334 rows instead of 381, with wrong scores. Fix (`dp/swipe.rs`
  `full_matrix_gaps_fit`): `swipe_bin` skips a tier whose lanes cannot
  hold the penalties. Every target goes straight to the next tier's
  overflow list, before the kernel and before the scalar replay. The x86
  AVX2 kernels and the arm64 lane-refill kernels also have a defensive
  guard (`EndpointBatch::all_overflow`). Score-only now equals traceback
  for 11/1 ... 40000/10. Sampled scores match an independent Gotoh oracle.
  CPU at 120/10 went from 1.31 s to 0.2 s, because the scalar replay no
  longer runs. Test: `tests/native_round7_cli.rs`. See UPSTREAM_BUGS.md.
- **Port bug: the 32-bit score-only tier had no zero floor.** Upstream's
  `saturate(int32_t&)` (score_vector.h:209) floors cells at 0. The scalar
  `full_score_endpoint` did not, so scores were too low when penalties
  were huge (550 vs 553 at 40000/10). Fixed.
- **PAR-1 / R7-RR-2: one global STATISTICS lock per seed hit.**
  `filter_query_candidates_impl` merged into the global mutex for every
  call. Now a thread-local accumulator (`add_pending_stage2`) is flushed
  once per partition, as in upstream. Statistics counters are identical.
  Self search: at -p 4, sys time went from 6.9-7.3 s to 0.07 s. At -p 8,
  sys went from 20.4 s to 0.12 s and wall from 4.3 s to 0.8 s.
- **PAR-2: stage 0 / cluster was single-threaded.** These steps now run in
  parallel:
  - seed enumeration (non-hashed codes, per shape partition);
  - `mask_seeds` (decide in parallel, set `SEED_MASK` serially);
  - the hash join (per partition);
  - per-partition stage 1, through `ordered_parallel_for` (a rayon
    in-place scope with a reorder buffer, consumed in partition order).

  Output is byte-identical. cluster -p 4 went from 13-14 s to 4.1 s
  (upstream arm64: 3.7 s). Phases at -p 1 vs -p 4: stage 1 4.7/1.3 s,
  mask 0.9/0.26 s, seed enumeration 0.96/0.29 s per side, join 0.86/0.27
  s. cluster, linclust and deepclust at -p 1/2/4 are identical to
  upstream x86.
- **Alignment batch partitioning.** Small alignment batches were one task,
  because the batch had fewer trace points than `min_task_trace_pts`. The
  minimum is now `min(min_task_trace_pts, points/(4*workers))`, so each
  worker gets about 4 tasks. The output sink keeps query order. On the
  cluster tail this saves about 1 s at -p 4.
- **PAR-3: multi-block self search (`-b 0.0005`).** At -p 4: 10.4-10.7 s
  wall with 5.4-6.6 s sys before, 4.3 s with 0.27 s sys after (upstream
  arm64: 7.3-7.5 s). Resolved by PAR-1/PAR-2. No further contention was
  found.
- **XP-1 (Medium): `--swipe` on x86 without AVX2 (SSE4.1 only) was 25-55x
  slower than upstream's SSE4.1 build.** The refilling full-matrix kernel
  existed only for NEON and the AVX2 kernels return `None` without AVX2,
  so every target ran the scalar `full_score_endpoint`. The cause and the
  fix:
  - The NEON kernel file is now `dp/swipe/simd_endpoint_pair.rs`
    (`mod pair`). The kernels are generic over a small `Vector` trait
    (saturating add/sub, max, and, compare-select, profile build, lane
    set). Only `V8`/`V16`, pairs of 128-bit registers (32 x i8, 16 x i16,
    the AVX2 lane counts), are per architecture: NEON on AArch64, SSE4.1
    on x86 (`adds/subs_epi8/16`, `max_epi8/16`, `blendv_epi8`, two
    `pshufb` lookups like the AVX2 `standard_profile_*`). Tiers, promotion
    order, lane refill, ties, row counters and the `full_matrix_gaps_fit`
    guard are shared code.
  - On x86 the entry points are `unsafe` with
    `#[target_feature(enable = "sse4.1")]`. All `#[inline(always)]`
    kernels and methods inline into them. The binary has no out-of-line
    `core_arch` intrinsic symbols.
  - Dispatch: AVX2 hosts keep the 256-bit kernels. Without AVX2, when
    SSE4.1+SSSE3 are detected, `endpoint_full_many` and the batched
    full/banded `endpoint_*_avx2_*` use the 128-bit kernels. So the
    banded score-only endpoint (`banded_sw_cbs_endpoint` fallback) is also
    SIMD on SSE4.1 hosts now.
  - The target-parallel SWIPE work queue hands out `4 x channels` targets
    per call on every non-AVX2 host, not just AArch64. With 16 targets per
    call, half of the 32 byte lanes were idle (blastx `--swipe` 3.8 s ->
    1.9 s).
  - `stat_full.rs` `I4` lanes use SSE2 on x86 (`max`/`>=` via `cmpgt`),
    not plain arrays.

  Results under Rosetta 2 (SSE4.2, no AVX), user CPU, Rust x86 old -> new
  [upstream x86 SSE4.1 | Rust arm64]:
  - blastp `--swipe` 10 q: 24.97 -> 0.44 s [0.48 | 0.30];
  - blastx `--swipe` 20 reads: 66.9 -> 1.94 s [1.97 | 1.31];
  - set-1 `p_swipe`: 177.4 -> 2.64 s [3.28 | 2.06];
  - `x_swipe`: >238 s (timeout) -> 8.61 s [8.71 | 6.14];
  - e1/e2 `--swipe` cbs 0-4: ~30 -> ~17.5 s [~12.5 | ~6.3];
  - e1/e2 `--ext full` cbs 0/1: 6.1-6.8 -> 4.5-4.7 s [4.5-5.4 | 2.4].

  The kernel benchmark (`bench_full_many`) runs at 11 / 6.3 Gcells/s
  (byte / word) under Rosetta, vs 17 / 8.3 natively on arm64.

  Verification:
  - Rust x86 is byte-identical to Rust arm64 on all 146 set-1 runs, run2
    (makedb/makeidx/view/realign/recluster/blastx variants), set 2, and
    about 60 extra runs. The extra runs cover length-1 sequences,
    sequences over 65535 letters, gap penalties at the byte/word limits
    (120/7, 121/7, 126/1, 127/1, 250/10, 32760/7, 40000/10), custom
    matrices (b62, x10, lo), and `--swipe` with cbs 0-4, BLOSUM45, PAM30
    and -p 1/2/4.
  - Against upstream x86, only the already documented divergences
    remain: R7-RR-1 gap wrap, cbs 2-4 `--ext full` errors, `--ext global`
    errors, XP-2, recluster, `-f 101`/`-f 104`, and the `--target-indexed`
    hang. The former `x_swipe` timeout is now identical.
  - Unit test `pair_kernels_match_scalar_model_directly` calls the
    128-bit kernels directly, so it also runs on AVX2 hosts. It covers
    refilling and batched full-matrix kernels vs the scalar saturating
    model, with single letters, empty subjects, gap penalties at the byte
    limit, adjusted lanes, CBS and saturation. It also checks banded vs
    the dispatcher and the oracle, and that gaps beyond the byte tier
    promote everything. The existing endpoint tests now also run on
    SSE4.1-only hosts. All pass under Rosetta.

### Decisions
- **R7-RR-1: tier skip instead of upstream's wrap.** This is an upstream
  bug, so the port does not copy it. For gap penalties that fit in 8 bits,
  nothing changes, so all default and common runs stay identical to
  upstream.
- **Alignment partitioning finer than upstream's `min_task_trace_pts`.**
  Only the scheduling changes. Output is identical at -p 1/2/4 across the
  verify suite.
- **XP-2: blastx `-F` `full_sseq` masked X.** Upstream legacy
  `query_mapper.cpp:275-285` prints the masked subject (1 of 47 rows in
  the repro). The port prints the unmasked sequence. This is an upstream
  bug and is documented in UPSTREAM_BUGS.md. No code change.
- **`--log` wall time.** `MessageStream` opens diamond.log on every write,
  which adds about 6 s of wall time and no CPU on a cluster run. Upstream
  `log_stream.h:49` does the same, so it is kept. Benchmarks use
  `--quiet`.
- **Verification set:** base vs new (byte-identical output and log
  statistics counters) for:
  - at -p 1/2/4: cluster, linclust, self, self_ti, self_fm, bp, bp_sens,
    bp_ti, bp_fm, bp_sk, bp_lin, bx, bx_ti;
  - at -p 1/4: deepclust, multi-block self, -f 0/5/6 full, iterate,
    global, ext full, swipe, realign, recluster, blastx -F 0;
  - f100 DAA.

### Open
- **Single-thread efficiency of stage 0 and alignment.** cluster at -p 1
  takes 12.5-12.9 s (upstream arm64: 7.6 s). deepclust at -p 1 takes
  21.6-22 s (upstream: 14.8-15.3 s); at -p 4 it takes 6.9-10.6 s with
  high variance (upstream: 6.1-6.3 s). At -p 4, cluster CPU is about 14 s
  vs upstream's about 10 s.
- **Self search CPU at -p 1:** 5.1-5.4 s vs upstream 4.3 s. Wall at -p 4
  is 1.24 s vs 1.20 s (perf-sweep db.faa).
- **The 32-bit scalar tier is slow for huge penalties** (gap ≥ 32767:
  2.8-3 s CPU on the repro). Such penalties are unrealistic, so no SIMD
  i32 kernel was added.
- **Hashed seed enumeration stays serial.** It writes `SEED_MASK` while
  enumerating.
- **XP-1 remainder (x86 SSE4.1, few long targets).** e1/e2 `--swipe` is
  still about 1.4x upstream x86 CPU (17.5 vs 12.5 s). This is not
  x86-specific SIMD: the arm64 profile is dominated by the scalar
  lone-target / i32 traceback `banded_sw_table_range` (about 50%), which
  is the same code on both architectures, and Rosetta translates it about
  2.5x slower than native. The pair kernel is about 27% of that profile.
  With few live targets, half-width (16/8-lane) variants of the pair
  kernel would cut the idle-lane work at the tail. Not done.
- **Queries over 65535 letters** (round6 `long_q.faa` vs `ldb`,
  `--swipe`/`--ext full`): Rust x86 takes 62-73 s, Rust arm64 29-33 s,
  identical output. They run through the scalar path on both
  architectures. Upstream x86 segfaults on these inputs (DIAMOND-B166).
  Not investigated further here.
- ~~**Upstream prints nothing for the x10 custom matrix**~~ (`--gapopen 110
  --gapextend 10`) with `--ext full` or `--global-ranking`. *Closed in
  round 8:* the port is right. This is the documented upstream bug
  "Stage-2 ungapped filter: saturated byte scores can never pass a cutoff
  >= 255" (UPSTREAM_BUGS.md DIAMOND-B071, found in round 2). It is not specific to
  `--ext full`/`--global-ranking`: upstream prints 0 rows in default mode
  too. With `--ungapped-evalue 1e8 --short-query-ungapped-bitscore 8`
  (cutoffs < 255) upstream and the port are byte-identical (299 rows).

## Round 8 (2026-12-27)

### Fixed
- **R8-RR-1 (High, port regression): `--ext global` score-only scores
  depended on the batch.** The banded score-only kernels (AVX2
  `endpoint_i8/i16_impl`, the NEON/SSE4.1 `simd_endpoint_pair.rs` kernel)
  added a "live" gap mask to the gap terms of a lane whose subject had not
  started yet in the current column. Upstream's TargetIterator
  (`banded_swipe.h`) keeps such a lane active with the SUPER_HARD_MASK
  letter, so it gets only that letter's substitution, and the
  STRICT_BAND part masks; nothing else. In local mode the extra penalty
  was absorbed by the zero floor, so only semi-global mode (no floor)
  changed: a target whose band starts later than the others in its batch
  lost points (repro t0_3: 701 in a batch, 707 alone/traceback/upstream).
  Fix: the pre-start columns now look up SUPER_HARD_MASK (letter 25) and
  only the part masks are added, exactly as upstream; ended lanes still
  stop updating their best score. The 32-bit tier is always local
  (floor 0) and was already right.
  - A portable (non-SIMD) instance of the pair kernel (`P8`/`P16`) is now
    the fallback when neither AVX2 nor the pair SIMD backend is available,
    instead of the scalar per-target model (which had no batch semantics).
  - Tests: `simd_endpoint.rs`
    `banded_kernels_match_batched_upstream_model_with_delayed_lanes` (all
    kernels vs a scalar model of upstream's batched semantics, local and
    semi-global, with/without cbs, >500 delayed lanes) and
    `semi_global_target_scores_the_same_alone_and_in_a_batch` (fails with
    the old code); CLI `tests/native_round8_cli.rs`
    (score-only == traceback, alone == batch, t0_3 = 707, t0_5 = 460).
  - Verification: Rust arm64/x86 and upstream arm64/x86 give 707/460 on
    the repro. On round6 `q.faa` vs `db.dmnd --ext global` Rust vs upstream
    went from 56 differing rows to 3 (see the decision below); local modes
    (default, `--swipe`, `--ext full`, `--global-ranking`, sensitive,
    `--comp-based-stats 4`) stay byte-identical to upstream.
- **EP-1: named temp files were left behind on SIGINT/SIGTERM/SIGPIPE or
  any `process::exit` path.** Upstream unlinks every TempFile right after
  mkstemp. New `util/io/scratch_file.rs` (`ScratchFile`: mkstemp, unlink,
  positional reads through the descriptor). Converted: the hit-buffer bins
  (`search/hit_buffer.rs`, loader threads get `try_clone`d handles), the
  `cluster -M` spill files (`cluster_cmd.rs`), the join intermediate files
  (`search_blocks.rs` `IntermediateFile`), and the FASTA reference cache
  (only for compressed/stream input now, see EP-2). `--no-unlink` keeps the
  names as before. The one file that must be reopened by name, the stream
  copy of `-d -` for cluster/linclust/deepclust/realign/recluster/reassign
  (the database layer reopens it), is registered in a small async-signal-
  safe registry: an `atexit` hook and SIGINT/SIGTERM/SIGHUP/SIGPIPE
  handlers unlink the registered paths and re-raise the signal. The C-ABI
  handlers live in the binary's reviewed `source_signals.rs` (the library
  installs nothing; `main.rs` passes the installer), are installed lazily
  on the first registration, and only where the inherited disposition is
  SIG_DFL (an ignored SIGPIPE stays ignored). Verified with the auditor's
  `i/n/o/h/j/r` scripts: Rust leaves nothing, as upstream; normal runs
  (`c.sh`) leave nothing and give the same outputs as before.
- **EP-2: a FASTA `-d` was copied in full into the tmp dir.** For a
  regular, uncompressed FASTA/FASTQ file the reference now keeps record
  byte ranges into the original file (counted by a `BufRead` adapter
  during the one scan) and re-parses one record from its range on access
  (`data/fasta.rs` `for_each_prepared_sequence_reader_bytes_with_ranges`,
  `parse_sequence_record_bytes`; `commands/fasta_reference.rs` `Store::
  Direct`). Compressed and stream inputs still use the (now unlinked)
  cache. No tmp file during the run; max RSS 44 MB vs upstream 56 MB on
  big.faa; outputs byte-identical to upstream for plain, multi-block
  (`-b 0.1 -c 1`), CRLF/blank-line, gz FASTA databases and full_sseq/
  stitle fields; the auditor's `ulimit -f 300` case now succeeds.
- **EP-3: `-o` equal to an input was truncated before it was read.** The
  dispatcher now refuses, before anything is opened, an `-o` that is the
  same existing file (device + inode, so hard links and `./x` count) as
  `-d` (also `-d` + `.dmnd`) for blastp/blastx/getseq and the clustering
  workflows (cluster, linclust, deepclust, realign, recluster, reassign,
  greedy-vertex-cover; also `--clusters`), or as `--daa` for view: "The
  output file X is the same file as the input file Y." `-q` is not
  checked: queries are read before the output is opened, and both
  upstream and the port handle `-q x -o x`. makedb writes `<d>.dmnd`, so it
  is not affected.
  - *Decision:* upstream completes `cluster -d x -o x` because its single
    superblock path happens to load the input before `open_out_tsv`; with
    several superblocks or a re-read it would destroy the input as well, and
    for blastp `-d` and view `--daa` upstream fails after truncating. The
    port refuses in all these cases rather than depending on load order.
- **EP-7: non-UTF-8 paths could reach `expect("Non-UTF8 OS path")`.** The
  legacy `file_name()` accessors (`file_source`, `file_sink`,
  `output_file`, `input_file`, `serializer`, `util/io/file.rs`,
  `tsv/file.rs`, `blastdb`, `config::single_query_file`, cluster
  `database_name`) no longer panic: borrowed views return `""` and owned
  ones are lossy. All file operations already use `file_path()`. The
  production caller named in the finding (`search_blocks.rs` `query_owner`)
  already passed a `Path` (`dmnd::DatabaseFile::file_name` returns
  `&Path`), so it never panicked; the remaining `to_str().unwrap()` sites
  are in tests.
- **`--target-indexed` without `<db>.seed_idx`** now says "Error opening
  file <db>.dmnd.seed_idx" instead of a bare "No such file or directory"
  (upstream hangs).

### Decisions
- **[Superseded in round 9: see "Round 9" below.] Semi-global score-only
  stays batch-dependent exactly like upstream.** After R8-RR-1 the kernels mirror upstream, including its quirks: the cbs
  bonus is added to SUPER_HARD_MASK substitutions in a late lane's
  pre-start columns, and its left-edge boundary values come from the
  shared column scan instead of a fresh start. So the score can depend on
  which targets share the batch and on the lane count (upstream: q1_0/t1_4
  678 alone vs 675 in a batch of two). The port keeps the AVX2 lane counts
  (32/16) on every host (C-2), so the remaining 3 of 299 rows vs upstream
  arm64 (NEON 16/8 lanes) are this effect: with 16/8 lanes the port was
  byte-identical, and with `--comp-based-stats 0`/`4` there is no
  difference. Rust x86 equals Rust arm64. *Revisit:* making semi-global
  scores batch-independent would change about 10% of `--ext global` rows vs
  upstream. Recorded in UPSTREAM_BUGS.md, DIAMOND-B108.
- **Low, not changed:** `Target hits (stage 2)` in `--log` counts seed hits
  (`align/target.rs`), where upstream counts targets (29489 vs 5000 on the
  self search). Log text only; pre-existing.
- EP-4/EP-5/EP-6 are upstream-only bugs (the port is correct); see
  UPSTREAM_BUGS.md.

### Round 8 performance
CPU = user+sys (`/usr/bin/time -l`), arm64, `-p 1` unless noted, data in
`work/perf-sweep/d` and `work/round3-review/e1|e2`. Every touched path
(blastp default/`--very-sensitive`/`--ext full`/`--ext global`/self search,
`--swipe` cbs 0/1, blastx with and without `-F 15` on the 10.5k and 70k
databases, cluster/linclust/deepclust, at `-p 1` and `-p 4`) was diffed
against the commit-3391e59 binary: all 23 outputs byte-identical. Peak RSS
unchanged.
- **ST-1: linclust stage 1 allocated per joined seed key.**
  `map_target_indexed_partition` now builds one `WorkSet` per partition task
  and reuses it for every key group. The fingerprint containers, `HitField`
  and the mutual-cover length vectors live in a `Stage1Scratch` in the
  work set; every `stage1*` kernel takes `&mut Stage1Scratch`. The 9-byte
  `PackedLocId` records are decoded into reused Vecs. The query's
  `(block id, offset)` comes from `PackedLocId.block_id` instead of a binary
  search over the sequence limits (upstream `query_data(PackedLocId)`). The
  stage-2 self check reads the target's block id from the group
  (`Stage1TargetSlice::LocId`, `Stage2Subject::subject_block_id`) instead of
  a second `local_position`. Statistics are read and reset per group, so
  the counters are unchanged. Stage-1 subtree: 3992 -> about 1000 samples
  (upstream 809). cluster 11.87 -> 8.89 s (upstream 7.21), deepclust
  20.76 -> 15.61 s (11.96), `linclust --approx-id 50 -p 4` 11.83 -> 8.65 s.
- **ST-2: blastx `-F` rebuilt the OID -> block-id map per query.** The map
  is now built once per frameshift `NativeBackend` and borrowed by each
  query's `CollectedOutput`. 70k-sequence db: 2.76 -> 0.94 s (upstream
  0.79). 10.5k db: 1.02 -> 0.82 s (0.67).
- **Banded score-only SWIPE on NEON (and SSE4.1 without AVX2)** now goes
  through the pair endpoint kernels (`pair::banded_i8/i16`, upstream
  geometry, one profile lookup per cell) instead of the per-lane-gather
  portable score kernels (`banded_score_pair`, `banded_pair_native`). Only
  for local alignment: with `SEMI_GLOBAL` the two families give different
  scores, so those batches stay on the portable kernels. Zero-width lanes
  and bands wider than the row counter also fall back. The test
  `banded_score_pair_matches_portable_score_kernels` compares scores and
  overflow lanes on 3000 random mixed-width batches, with bands inside and
  overhanging the matrix, masked letters and CBS.
- **Narrow traceback profile on NEON.** For all-standard-matrix batches the
  per-column profile is built with `vqtbl2q_s8` (32 lookups) instead of
  32 x lanes scalar `raw_score` calls. Because it is cheap, it is used
  from 4 live rows (`TABLE_PROFILE_MIN_ROWS`) instead of 32, which replaces
  most per-cell gathers. The values are the same.
- **`full_score_endpoint`, 32-bit tier:** `full_score_endpoint_i32` hoists
  the matrix/target-matrix choice into a per-column 32-entry row, drops the
  no-op clamps and walks the rows with zipped iterators. The saturating
  arithmetic and max order are unchanged. The full-matrix traceback
  rectangle loop slices its query letter/bias inputs to the loop length so
  the bounds checks go away.
- Totals, before -> after (upstream): blastp default 0.89 -> 0.72 (0.77);
  `--very-sensitive` 3.37 -> 2.58 (2.45); self search, 12 fields
  6.41 -> 4.88 (4.63); `--ext full` 1.57 -> 1.50 (1.19); `--swipe` e1 cbs 0
  3.11 -> 2.77 (2.24).
- *Deferred / revisit:*
  - The SSE4.1 trace profile is still built with scalar `raw_score` calls.
    A `pshufb` low/high-table version would match the NEON one.
  - `trace_batch_i16` itself (the recurrence plus trace-byte stores) is
    about 1200 samples on the self search, which is the remaining gap there.
  - The `--ext full` gap (1.26x) is in `pair::full_many` plus the scalar
    traceback rectangle.
  - Cluster stage 2 (`filter_borrowed_partition_to_hits_baseline`, about
    770 samples) is still about 2x upstream's inlined stage 2. It still
    initializes the three 32-entry lane arrays on every call.
  - blastx `-F` 3-frame DP (Q4) and `seed_is_complex` (Q5) were not
    changed.

## Round 9 (2026-12-27)

### Fixed
- **SP-3/SP-4/SP-5 (High): `--ext global` scores depended on the batch,
  the lane count and the output fields.** Every banded kernel family now
  holds a lane's cells at zero (score, horizontal and vertical gap) outside
  its own subject and band: before its subject starts, after it ends, and
  in rows below its own band. Only cells with `0 <= pos < len` update the
  best score. With DELTA = 0 this is an AND with a keep mask per part. The
  traceback kernels, the adjusted-matrix kernels and the portable score
  kernels already worked this way; the round 9 changes are:
  - AVX2 `simd_score8::score_impl`, `simd_score::score_batch_avx2_upstream_impl`,
    `simd_endpoint::endpoint_i8_impl`/`endpoint_i16_impl`;
  - the NEON/SSE4.1/portable pair kernels (`simd_endpoint_pair::banded_impl`).

  The pair kernels now also serve the semi-global score-only path on arm64
  (`banded_score_pair`). Repro t0_7 (q0_0): 203 alone and in every batch,
  for score-only, coordinate and traceback fields. Upstream gives
  208/180/187/158/158 and "Traceback error.".
- **SP-2: the reversed (start coordinate) pass scored t17_6 449 next to
  t17_3** (upstream 437, alone 506). This was the same batch effect, in the
  reversed pass, not a separate Rust bug. The exact 449-vs-437 mismatch
  between the old mirror and upstream was not pinned down; it is moot now.
  Fixed by the decision below: 506 in every case.
- **SP-1: semi-global bands of 128..254 diagonals aborted the run** ("Band
  size exceeds row counter maximum.", as upstream does). The AVX2 byte
  endpoint/score entry points return `EndpointBatch::all_overflow`, which
  sends the targets to the 16-bit tier. `banded_score_pair` uses i8::MAX
  (u8::MAX local) as the byte tier limit. q11_0/t11_3: 243 for every field
  set.
- **Semi-global traceback walk: leading boundary gaps.** A path may begin
  with a gap that runs out of the computed region (matrix edge, band top,
  the first row of a lane's own band, before the subject start). The DP
  charges it `(n - 1) * gap_extend` with no opening, so the walk never
  reproduced the score. The lane was then promoted to the local 32-bit
  tier: q20_0/t20_7 reported 237 with score-only fields and 246 with
  `pident`. `semi_global_boundary_gap` (portable `finish_results`, AVX2
  `finish_i8`/`finish_i16`) accepts the walk when the gap reaches the
  boundary and the cost matches, and starts the alignment after the gap.
  The reported score is the DP score, so the printed alignment can score
  up to `(n - 1) * gap_extend` more than the reported score. Upstream:
  "Traceback error.".
- **R9-RR-1: `--un`/`--al` naming the database truncated it.**
  `refuse_output_overwriting_input` checks `out`, `un` and `al` for
  blastp/blastx against `-d` and `-d`.dmnd.
- Tests:
  - `swipe.rs`
    `semi_global_kernels_score_targets_as_if_alone_and_agree`: every family
    reachable on the host (score8/16 AVX2/pair/portable, endpoint, adjusted
    AVX2/portable, trace AVX2/portable). It checks batch == alone per
    family, that the families agree, and that no traceback lane is promoted
    unless its score overflows. A mutation check (walk fix disabled) makes
    it fail.
  - `banded_score_pair_matches_portable_score_kernels` now covers
    semi-global.
  - `simd_endpoint.rs` `banded_model` uses the alone semantics.
  - `tests/native_round9_cli.rs`: t0_7 batch/fields, the q20_0 boundary gap,
    SP-2, SP-1, the qrep repeat at three sensitivities, and the `--un`/`--al`
    refusal.

### Decisions
- **Semi-global scores are batch-independent (supersedes the round 8
  decision).** Owner policy: a score must not depend on unrelated targets
  in the SIMD batch, on the lane count or on the output fields; upstream's
  dependence is an upstream bug (UPSTREAM_BUGS.md DIAMOND-B108). Each target scores as
  if it were alone in its batch.
  - Where upstream's result does not depend on these things, the port
    matches upstream run on each target alone: `--very-sensitive` 852/852
    rows, traceback fields 784/784 rows where upstream does not throw.
  - Rows that differ from upstream run on the full database: on
    `work/score-parity` d1, per query, the port differs in 241 of 275 rows
    with score-only fields (cbs 0), against 81 for the round 8 build. Most
    of this is the reversed-score decision below; the rest is the batch
    effect.
  - *Revisitable:* restoring upstream parity means reverting the keep
    masks in the five kernels listed above, `semi_global_traceback_bins`,
    and the forward-score carry-over.
- **The semi-global score is the forward score.** Upstream's endpoint
  (COORDS) first round reports the reversed pass's score, which in
  semi-global mode is a different quantity: anchored at the end, not the
  start. So upstream's score depends on the fields (t0_7 alone: 208 with
  `score evalue`, 203 with `pident`). The port reports the forward score,
  which is what upstream prints with traceback fields and above the
  default sensitivity:
  - `swipe::semi_global_traceback_bins` sends semi-global endpoint-bin
    targets with DP <= `max_swipe_dp` to the traceback tiers, so their
    coordinates come from the walk.
  - Above `max_swipe_dp` the endpoint path stays (memory), and
    `CarryOver::score` keeps the forward score through
    `recompute_reversed` (`endpoint_hsp`, `traceback_hsp`). The begin
    coordinates still come from the reversed pass.
  - *Revisitable*, as above.
- **R9-RR-2 is the batch effect, not a band-selection bug.** The repeat
  query gives three bands for one target in one batch; upstream's batch
  effect lowers bands 2 and 3, so its band choice depends on the
  sensitivity. The port reports 1849 at 338-674 / 1-337 in every mode.
  Upstream: 1847 at 1-337 above the default sensitivity, and 1848 at
  675-1011 at the default.
- Costs, CPU user+sys, arm64, `-p 1`, perf-sweep q.faa against the fix13
  db, `--ext global`:
  - traceback fields: 1.29 s -> 1.01 s (fewer local promotions);
  - score-only and coordinate fields: 0.77 s. Upstream and the round 8
    build abort there with SP-1; on d1 the old path ran 0.02 s vs 0.04 s.

  647 of 4405 traceback rows changed. All of them are lower: they were
  promoted local scores. Score-only, coordinate and traceback rows are now
  identical on this data and on d1 (cbs 0/1, `-p 4`, `-b` blocks, FASTA
  `-d`, `--very-sensitive`, blastx).
- Local modes are unchanged: blastp default/`--very-sensitive`/
  `--ext full`/`--swipe`, blastx (with and without `-F`) and
  cluster/linclust/deepclust outputs are byte-identical to the round 8
  build. The bench `--ext global` run (q200, btop fields) changed 66 of
  434 rows, all lower (formerly promoted local scores).

### Open
- **Semi-global targets in the 32-bit tier are aligned locally** (upstream
  does the same: `saturate(int32)` floors at 0). They get there by
  byte/word overflow, very long queries, or traceback fields with DP >
  `max_swipe_dp` (1M cells). In the last case, traceback fields can give a
  local score while score-only fields give the semi-global score. This
  needs semi-global 32-bit score/endpoint/traceback paths (scalar
  `banded_sw_table_range`, `full_score_endpoint_i32`). Not seen in the
  test data (the long synthetic cases 4500/4700 aa gave equal scores).
  *Round 11:* reproduced (R11-RV-1, 626 vs 688) and resolved for the
  traceback paths: the 32-bit traceback tier is semi-global in semi-global
  mode and every field set of a target above `max_swipe_dp` uses it (round
  11 decision). Semi-global score-only requests do not reach the 32-bit
  score/endpoint kernels any more (traceback tiers since round 10), so no
  semi-global 32-bit score/endpoint kernel is needed. Remaining: a target
  whose walk cannot reproduce the 32-bit end score falls back to the local
  recurrence (not seen).

### Round 9 performance
Findings in `findings9/resource-limits.md` (RL-1..RL-4). CPU = user+sys
(`/usr/bin/time -l`), arm64; RSS = peak resident. Format: before -> after
(upstream). Inputs are in `work/resource-limits/in`, `work/perf-sweep/d` and
`work/fix13/db`. Every case was diffed against the commit-a34e950 binary:
blastp default, `--very-sensitive`, `--ext full`, `--ext global`, self
search, `--swipe` (cbs 0/1, both query sets), cbs 0-4 (with and without
`--max-hsps 0`), blastx with and without `-F 15` (10.5k and 70k databases,
`--long-reads`), cluster, linclust and deepclust, all at `-p 1` and `-p 4`.
Also the auditor's tiny/repeat/identical/random inputs, `-M 50M` (disk hit
buffer, blastp and blastx), `-b`/`-c` blocks and DAA. 72 outputs are
byte-identical. Three long-read runs timed out with the old binary (`-F`
300 kb and 1 Mb, `--long-reads` 300 kb); their new outputs are identical
to upstream. The x86_64 build (Rosetta, SSE4.1, no
AVX2) passes the new kernel tests, and its outputs for blastx `-F`
(`-p 1`/`-p 4`, 300 kb long reads), cbs 2/3 `--max-hsps 0`, `-M` and `-b`
match the arm64 reference.
- **RL-1: blastx `-F` / `--long-reads` 3-frame SIMD kernels were
  O(qlen x slen).** `banded_3frame_simd::score_batch_{neon,sse2,avx2}_impl`
  looped over every query row of every column and masked outside the band.
  They now keep H/E only for the batch's band window (`BatchBand`: rows
  `min_d - band + j - 1 .. max_d + j`, ring-relative indexing), and loop
  over the rows of that window only. Lane validity is a per-lane relative
  row range [klo, khi], tested with i16 vector compares. Bands wider than
  i16 use a scalar validity mask. The per-column profile is built once per
  column (`column_profile`). The scalar `banded_3frame_swipe_range` and
  the 3-frame traceback were already band-limited. Tests
  `randomized_simd_scores_and_endpoints_match_scalar` (all backends; on
  x86 the SSE2 kernel is called explicitly as well) and
  `wide_band_uses_scalar_row_validity` compare against the scalar kernel.
  Long reads with `-F 15`: 30 kb 1.86 -> 0.04 s (0.03); 300 kb timeout
  (>100 s) -> 0.31 s, 28 MB (0.29 s, 46 MB); 1 Mb timeout -> 0.77 s, 67 MB
  (1.01 s, 159 MB). `--long-reads` without `-F`: 100 kb 21.15 -> 0.25 s
  (0.12). The frameshift reads (`fs_30000`) take 0.86 -> 0.02 s (0.03).
  The 10.5k-read blastx `-F` runs are unchanged (0.78/0.80 s at `-p 1`).
- **RL-3: cbs 2/3/4 with `--max-hsps 0` on long queries.** The profile
  showed the time is not in the banded adjusted-matrix kernels but in the
  alt-HSP full-matrix recompute (`FULL_MATRIX`, DP > `max_swipe_dp`,
  statistics bins): `full_matrix_stat_swipe` ran every target with its own
  composition-adjusted matrix through the scalar one-target
  `stat_full_sw`. Only standard-matrix targets used the 4-lane i32 kernel.
  `stat_full_sw_lane_jobs` now takes per-lane jobs (subject, optional
  target matrix, scaled gap penalties). The lane profile reads the job's
  matrix, and the query bias is masked off for adjusted lanes, as in
  `stat_full_sw`. Every target now goes through the lane kernel. The
  arithmetic per lane is unchanged; the test
  `lane_kernel_with_target_matrices_matches_scalar_kernel` checks it
  against `stat_full_sw` (random matrices, scales 1/2, all three
  statistics kinds, with and without bias). Default format, `-p 1`, query
  `rep_N` vs `db200`, cbs 2: 10k 0.30 -> 0.09 s (0.07); 30k 0.80 -> 0.20
  (0.15); 50k 1.33 -> 0.31 (0.24); 70k 1.84 -> 0.44 (1.25). Also, the
  narrow adjusted traceback score cores (`score_i8_core`/`score_i16_core`
  in `simd_trace_narrow_portable`) now compute the lane masks, bias and
  overflow in vectors instead of per lane. This is a small gain: FULL
  format 50k 0.85 -> 0.76. The test
  `vectorized_score_tiers_match_scalar_row_reference` keeps the old row
  cores as the reference.
- **RL-4: seed-hit-heavy searches.** The hit store and the extension each
  kept a full copy of a query's hits, and the stable sort in `load_hits`
  allocated half of the `Hit` array again. Changes:
  - The query's packed `CompactHit`s are freed once they are copied into
    `Hit`s. The native backend now passes the query's hit vectors as
    `&mut` (each partition gets a disjoint slice), and
    `release_copied_hits` frees vectors above 64k entries. Small ones keep
    their storage for the disk recycler.
  - `extend` takes `&mut Vec<Hit>` and frees the array after `load_hits`
    (`RELEASE_LOADED_HITS`), since nothing reads it afterwards.
  - `load_hits` sorts in place (`sort_unstable_by`, upstream
    `std::sort`). The key adds the score as a tie-break, so equal keys mean
    equal hits and the order is the same as the stable sort's. This relies
    on a seed position's ungapped score depending only on the position. All
    diffs above agree.
  - The in-memory packed bins are stored in 1M-hit chunks
    (`PackedHitBin`), so a bin never holds a doubled copy while it grows,
    and grouping frees each chunk once it is distributed. 64k-hit chunks
    raised the peak (allocator retention), so the chunk is 16 MB.
  - With no memory limit, stage-1 partitions are ingested as they stream
    (`threads * 64` per batch) instead of all being collected first.

  Results: self search, 300k-aa repeat: 759 -> 402 MB (377), CPU 27.1 ->
  25.3 s (33.6). 200k repeat: 350 -> 192 MB (180). 1000 identical
  sequences: 201 -> 177 MB (99). cbs `--max-hsps 0 -p 4`: 33 -> 32-33 MB.
  Other cases are unchanged within noise.
- **RL-2: many short sequences.** Reference chunks are now loaded into a
  contiguous `ByteRecordBlock` (ids, letters and end offsets in four
  arrays) instead of a `Vec<ByteFastaRecord>` with two heap blocks per
  record. The BLAST-db path no longer copies each decoded record with
  `to_vec()`. Consumers read through the `ByteRecords` trait. The
  `ReferenceDictionary` takes `&[u8]`/`&[Letter]`. Paths that still need
  owned records (query-side database chunks, dna_search, the alias case)
  convert with `to_records()`. 300k tiny sequences: self search 190 ->
  168 MB (50); 10 queries vs a 300k-sequence .dmnd 120 -> 98 MB (38);
  `-p 4 --very-sensitive` 89 -> 71 MB. Query-only (86 MB) and cluster
  (242 MB) are unchanged.
- *Deferred / revisit:*
  - RL-2 is only partly fixed. After the reference block is loaded, the
    .dmnd case is still about 47 MB for 300k sequences (about 156 B per
    sequence), against upstream's contiguous `SequenceSet`/`StringSet`.
    Remaining per-sequence costs:
    - IDs are kept twice (`ByteRecordBlock` for output and the block's
      `StringSet`).
    - `SequenceSet.shared` holds one `OnceLock<Arc<[Letter]>>` (24 B) per
      sequence. It is used per (query, target) in `ungapped_stage_target`,
      so making it sparse needs a concurrent map.
    - Query blocks (`QueryChunk.records`) and the cluster paths still use
      `Vec<FastaRecord>`.
    - The 300k-query case also spends about 0.6 s of system time (upstream
      0.22 s CPU in total).
  - RL-4: 1000/2000 identical sequences peak at the end of the seed
    search (10M / 40M retained hits x 15 B in memory: 177/680 MB vs
    99/327). Upstream's default hit buffer writes hits in a 6-byte form
    (score + 32-bit subject, query once per group) to temporary files. A
    query-grouped in-memory encoding, or spilling by default, would close
    this gap. `-M` already spills.
  - The single 1M-aa random self search peaks at 264 MB (141), most of it
    after the extension. This is the known long-sequence case (F2/F2-1).
  - The AVX2 3-frame kernel is compiled and shares the SSE2 template, but
    Rosetta has no AVX2, so it has not run here.
  - The narrow adjusted traceback cores still build the per-lane profile
    with scalar loads (`adjusted.scores[sl * 32 + ql]` per lane and row).

## Round 10 (2026-12-27)

Findings in `findings10/blastx-parity.md` (BP-1, BP-2) and
`findings10/round9-review.md` (R10-RR-1, R10-RR-2). Every affected case
below was compared against upstream arm64 and upstream x86_64 (Rosetta);
the two upstream builds agree on all of them.

### Fixed
- **BP-1 (High): `-F`/`--long-reads` broke score ties between HSPs of one
  target differently from upstream.** `banded_3frame::traceback_to_hsp_with_estimate`
  copied the DP target's `d_begin`/`d_end` into the HSP. Upstream's 3-frame
  traceback never sets them (they stay 0 from `Hsp(bool)`), so
  `Hsp::operator<` (score desc, `d_begin`, query source begin) orders
  equal-score HSPs by their query start. The minus/minus read of
  `tie_1000.fna` against t146 reported its second copy (5686-3494, frame
  -1); it now reports 2493-301 (frame -2) like upstream, with `-F 15`,
  `-F 15 --max-hsps 0` and `--long-reads`.
- **BP-2 (High): `--long-reads` and `-F 15 --range-culling --top 10`
  dropped t3_12 (3192) on `mb_1000000.fna` against `four.faa`.** Root cause:
  upstream's legacy `add_strand` builds the 3-frame `DpTarget`s with qlen 0
  (`// set cols here?`), so `cols = banded_cols(0, ..)`; the port passed
  the real query length. `cols` is a key of the `DpTarget` sort
  (band/24, cols/400, left_i1) that groups the 3-frame SIMD batches, and the
  batch shares one band (`d_begin = d_end - band`). With the other grouping
  t3_15's HSP was scored next to band-78 lanes: 907 instead of upstream's
  863, and its score-only query range moved by about 11 aa. That raised
  t3_12's coverage by stronger ranges from 0.457 to 0.578, above the
  `--range-culling` cut, so it was culled. `QueryTarget::add_strand` now
  passes qlen 0 for both targets; `d_max` still uses the query length. The
  score-only HSP dumps (`score_only_culling`) are now identical to an
  instrumented upstream build, and the 4-target and full-database runs
  (198 rows) match upstream.
- **R10-RR-1 (High): tandem repeats reported a different (equal-score)
  copy.** Root cause: chaining. `Aligner::backtrace` sorted `top_nodes` by
  `rel_score` with a stable sort; upstream uses libc++ `std::sort`, which
  leaves nodes of equal `rel_score` (every copy of a perfect repeat) in a
  different order, and the first traced node decides the reported copy.
  An instrumented upstream build traced nodes 8, 75, 23, 38, 53 on rq3/rt3;
  the port traced them in index order. New `util::algo::libcxx_sort`
  replays libc++ 22's `std::sort` for user comparators (`__introsort`,
  `__partition_with_equals_on_right/left`, insertion sorts, sort3/4/5, the
  heap fallback); the reference binaries are built against Apple libc++
  `_LIBCPP_VERSION` 220106. It is used for `top_nodes`, the two
  `cmp_score` node sorts in `greedy_align::run_with_config` and
  `DiagGraph::sort` (`cmp_subject`). rq3/rt3 now give 17884 1 3000 6701
  9700 (upstream) with all nine option sets of `rep3.sh`
  (`--ultra-sensitive`: 6601); `rep.sh` on p0, p0 truncated to 10k/20k/30k
  and rep50x: 45/45 identical to upstream.
- **R10-RR-2 (Medium): `--ext global` reported a score below the printed
  alignment's** (about 20% of rows; see the decision below). The walk
  (`simd_trace_narrow_portable::finish_results`, AVX2
  `simd_trace_upstream::finish_i8`/`finish_i16`) now reports
  `traceback_score` when it stops at a leading boundary gap
  (`semi_global_boundary_gap`), and `swipe::swipe` runs semi-global
  score-only requests (`HspValues::NONE`) with `HspValues::COORDS`, which
  `semi_global_traceback_bins` sends to the traceback tiers. bg (q6/t6_5):
  97 for every field set (was 81; the alignment scores 97). q20_0/t20_7: 246
  (was 237). `sg.sh` on the round 9 review families (seeds 1-4, and 5 with
  `--very-sensitive`): 0 rows whose score differs from the BLOSUM62 11/1
  score of the printed alignment (was 23/54/58/54/80); score-only,
  coordinate and traceback field sets agree, and `-p 1` = `-p 2`.
- Tests:
  - `tests/native_round10_cli.rs`: BP-1 (`-F 15` and `--long-reads`), BP-2
    (`--long-reads` rows and the `--range-culling` t3_12 row), the rq3/rt3
    tandem repeat (default, `--ultra-sensitive`, `--ext full`), the bg
    score = printed alignment for three field sets, and two targets where
    upstream's walk succeeds (q1/t1_0 128, q14/t14_0 75).
    Data in `tests/data/round10` (the 1 Mb read is gzipped).
  - `util::algo::libcxx_sort` unit tests, including the 87-node tie order
    traced from upstream on rq3/rt3.
  - `banded_swipe_pipeline` test: `add_strand` targets carry
    `cols = banded_cols(0, ..)`.
  - `tests/native_round9_cli.rs`: the q20_0 boundary-gap test now expects
    246.

### Decisions
- **Semi-global score = score of the printed alignment; the DP stays
  upstream's (supersedes the round 9 "the reported score is the DP score"
  part of the boundary-gap fix).** Requirements: the reported score equals
  the printed alignment's score, does not depend on the batch or on the
  output fields, and equals upstream's wherever upstream (run on the target
  alone) does not throw.
  - Upstream semantics: semi-global cells have no zero floor (DELTA = 0),
    and the gap states (E/F) outside the computed region are 0. A path can
    therefore enter the region through a gap that is never opened: 1 letter
    costs 0, `n` letters cost `(n - 1) * gap_extend`. Upstream's walk adds
    up the path from the end and stops when the sum reaches the end score;
    it throws "Traceback error." when the sum misses it. For `n = 1` the
    walk stops at the cell where the gap enters (its prefix is 0) and the
    output is self-consistent. For `n >= 2` the prefix is negative, so the
    walk normally overshoots and throws, but when the rest of the prefix
    happens to total zero it stops early and prints a consistent alignment
    (q14/t14_0: 75).
  - The unpriced `n >= 2` entry is the upstream bug, and the obvious
    principled fix is in the DP: gap states outside the region at the lane
    minimum, plus a zero floor on the cells next to the region boundary
    (which reproduces the `n = 1` entry). That model ("S3") was implemented
    in every kernel family and checked against a Python model of both DPs.
    It met the first two requirements but changed 34 of the 250 rows
    (14%) where upstream's walk succeeds (sg_1/2/3, targets alone; q57,
    below, differs either way). All 34 are the zero-prefix kind above: the
    Python model of upstream's DP gives upstream's score in every case, and
    S3 is 1 to 11 lower. So it fails the third requirement
    and was not kept (patch: `work/fix16/s3_kernels.patch`).
  - Kept instead: the DP is upstream's, so every target where upstream
    succeeds gets upstream's score and alignment (sg_1/2/3 target-alone
    runs: 40/40, 103/104 and 106/106 rows identical, the remaining row is
    q57/t57_4, see Open). Where upstream throws, the walk still stops at
    the boundary gap (round 9) and the hit is reported with the score of
    the alignment it prints (the substitution and gap scores the walk adds
    up; with `--comp-based-stats 0` that is the BLOSUM62 11/1 rescore of
    the printed alignment). That score is up to `(n - 1) * gap_extend` above the
    DP end score, so the score-only kernels cannot produce it; score-only
    requests take the traceback tiers instead. Targets above
    `max_swipe_dp` (1M cells) keep the score-only kernels, as in round 9.
  - Hits are still ranked and filtered on the DP score before the
    traceback round where the pipeline does that (as upstream), so in
    throwing cases the final score can exceed the score that ranked it.
  - *Revisitable:* S3 is the alternative if exact parity with upstream's
    lucky zero-prefix cases is dropped; then the forced traceback for
    score-only requests can go as well.
- **libc++ tie order is replayed, not treated as an upstream bug.** C++
  leaves the order of equivalent elements unspecified, and upstream's
  results are equal-score alternatives (the same alignment of another
  repeat copy). The port matches the reference binaries. Only the four
  chaining sorts above use it; other `std::sort` call sites keep their
  Rust sorts unless a finding shows their tie order reaches the output.
  *Superseded for new sites in round 23* (owner policy: unportable
  library behavior is not recreated, prefer idiomatic Rust; see Round 23
  TO-1..TO-3). The existing `libcxx_sort` users are left for a separate
  pass.
- **[Partly superseded in round 26 (SWP-2): 3-frame SIMD lanes now use
  their own band, see "Round 26".] BP-1/BP-2 follow upstream.** Neither is an upstream bug in the owner's
  sense: BP-1 is a tie order, and in BP-2 upstream's qlen 0 only changes
  which targets share a 3-frame batch. The batch-wide band does make
  3-frame score-only scores depend on the batch (t3_15: 863 or 907), the
  same class as the round 9 semi-global batch effect; the round 9 policy
  was applied to `--ext global` only, so the port keeps upstream's
  batching here. *Revisitable* if the owner extends the batch-independence
  policy to the local 3-frame path (BP-3, the 3-frame row window, touches
  the same kernels).

### Verification
- Against the round 9 binary (a114bf8 tree), 56 bench outputs: blastp
  default/`--very-sensitive`/`--ext full`/self, `--swipe` (cbs 0/1),
  cbs 0-4 with and without `--max-hsps 0`, blastx with and without `-F 15`
  (10.5k and 60k databases, long reads, `--long-reads`, frameshift reads),
  cluster/linclust/deepclust, and the resource-limit inputs. All are
  byte-identical except the `--ext global` run (q200, btop fields): 66 of
  434 rows have a higher score (same alignments; two rows swap places). On
  perf-sweep q.faa, 647 of 4405 `--ext global` rows changed, identically
  for score-only, coordinate and traceback fields. CPU is unchanged within
  noise (q.faa `--ext global` score-only 0.80 -> 0.76 s, traceback fields
  1.00 -> 1.01 s).
- The chaining sort change and BP-1/BP-2 did not change any of the bench
  outputs; they only matter for exact ties and the legacy `-F` batching.
- x86_64 build (Rosetta, SSE4.1): the affected cases (BP-1, BP-2, rq3/rt3,
  bg, q20_0, q1/t1_0) give the same output as the arm64 build and as
  upstream where upstream succeeds; `sg.sh` seeds 1 and 2 are identical to
  arm64 (0 rescore mismatches); `native_round9_cli`, `native_round10_cli`
  and the semi-global, `libcxx_sort` and `banded_swipe_pipeline` unit tests
  pass.

### Open
- **q57/t57_4 (`work/round9-review/sg_2`, `--ext global`, target alone):**
  upstream reports 87 at 88-105/333-350, the port (round 9 and round 10)
  101 at 55-130/38-116. With `--max-hsps 0` upstream throws and the port
  reports 125 at 81-105/326-350 and 101; local mode gives 125 in both. The
  port's single `--max-hsps 1` band is [-45, 76), which does not contain
  upstream's diagonal (-245), so upstream builds or picks a different band
  for this target. Not investigated further in this round.

### Round 10 performance
Findings `findings10/blastx-parity.md` BP-3 and `findings10/cluster-parity.md`
CP-1. CPU = user+sys (`/usr/bin/time -l`), arm64, `-p 1` unless noted; RSS =
peak resident. Format: before -> after (upstream). Every bench output was
compared with the 71b78db binary (`work/fix17/bench.sh`, 345 files: blastp
default/`--very-sensitive`/`--ext full`/`--ext global`/self, `--swipe` cbs
0/1, blastx with and without `-F 15` (10.5k and 60k databases, range
culling, long reads, `--long-reads`, frameshift reads, the BP-3 inputs),
cluster/linclust/deepclust on db.faa and big.faa at `-p 1` and `-p 4`, and
the `cluster-parity` case lists 1, 2 and 4 (cluster options, linclust,
deepclust, realign, recluster, reassign, greedy-vertex-cover) at `-p 1` and
`-p 4`). All are byte-identical. The x86_64 build (Rosetta, SSE4.1, no AVX2)
gives the same output as arm64 for the BP-3 inputs, blastx `-F 15`
`-p 1`/`-p 4`, cluster/deepclust big.faa `-p 1`/`-p 4` and linclust, and
passes the 3-frame, stage-0 and `DoubleArray` unit tests.
- **BP-3: 3-frame SIMD kernels scanned the union of the lanes' diagonals.**
  `banded_3frame_simd::score_batch_{neon,sse2,avx2}_impl` now use
  upstream's per-lane offset layout (`banded_3frame_swipe.cpp`
  `d_begin[c] = d_end - band`, `TargetIterator::pos`): lane `l` enters the
  batch at step `d_end_l - min_d` and scores subject position
  `t - offset_l`, so all lanes share one window of `band` query rows and a
  step costs O(band) whatever the spread of the diagonals. The batch, the
  shared band and therefore the scores are unchanged (3-frame score-only
  scores stay batch dependent, as upstream). Each lane visits its own cells
  in the same order as before (subject position, row, frame), so end points
  and ties are unchanged; the per-lane row-range masks (`klo`/`khi`, the
  scalar wide-band validity) are gone, since every window row is in every
  lane's band. Steps at which no lane has a subject letter (or the window
  is empty) are skipped: such a step leaves every row the next step reads
  at H = 0, E = NEG, so the previous column is reset instead (upstream
  iterates them). Tests: the randomized scalar comparison has a new
  long-query shape (3000 aa query, subjects up to 40 aa, diagonals spread
  over +-2900, so most batches skip steps); `wide_band_uses_scalar_row_validity`
  is now `wide_band_matches_scalar`.
  Results: L300 vs c250 `-F 15` 1.07 -> 0.08 s (0.23); L300 vs r.dmnd 1.80
  -> 0.15 (0.28); L300 `--long-reads` 1.10 -> 0.09 (0.18); mb_300000 `-F 15`
  / `--long-reads` 1.51 / 1.75 -> 0.13 / 0.17 (0.25 / 0.27); mb_1000000
  `-F 15` / `--long-reads` 7.05 / 7.46 -> 0.31 / 0.61 (0.88 / 1.00), RSS 123
  -> 61 MB (53); mb_1000000 vs four.faa `--long-reads -p 4` 3.91 -> 0.20
  (1.31); many_30000_30 2.13 -> 0.65 (0.63); many_10000_100 `-p 4` 1.54 ->
  1.14 (1.67); cds_1000000 `-F 15 --range-culling -p 4` 0.77 -> 0.38
  (0.95). (The finding's 5.3 s for L300/c250 was measured before the round 10
  batch grouping change; this tree started at 1.07 s.) The 10.5k-read
  `-F 15` runs are unchanged (0.81/1.01 -> 0.79/1.02 s at `-p 1`/`-p 4`).
- **CP-1: cluster/deepclust peak memory.** The heap profile of this tree
  differs from the finding's: clustering does not use the prepared seed join
  (`PreparedSeedJoin`, the compact blastp path) but the stage-0 path
  (`search_shape_with_seed_loc`), and the peak (in the first, Fast round,
  and again in the Linclust40 round) was the stage-0 hash-join output:
  `seed_join_worker_with_config` gave every partition of the chunk two new
  `DoubleArray`s, 2 x 18 MB at 2.7M seeds, next to the 2 x 16 MB seed
  arrays. Upstream's `hash_join` writes each partition's output over that
  partition's own seed entries (`DoubleArray out_r((void*)R.data)`). Now:
  - `stage0::seed_join_in_place` consumes the two seed arrays
    (`SeedArray::into_shared_partitions`), joins each partition as before
    and copies its output over the partition's entries; a group of `n`
    entries of `4 + w` bytes becomes `4 + n * w` bytes, so it always fits
    (if not, the array stays owned).
  - `DoubleArray` can be a region of a shared buffer
    (`util::data_structures::SharedBytes`, which owns the seed-array
    vector). Regions are disjoint and only created by `SharedBytes::place`;
    `clone` and `append` copy a region into an owned array. The bytes, sizes
    and iterators are the same as the owned arrays', so masking, frequent
    seeds, k-mer ranking and stage 1 are unchanged.
  - `NativeBlock::run_search` borrows the block's records when the round has
    no filter instead of cloning every record (`Cow`).
  Test `seed_join_in_place_matches_worker` (contiguous and one-pass seed
  arrays, `PackedLoc` and `PackedLocId`) compares the bytes with the worker's;
  `double_array_regions_are_disjoint_views` covers the region semantics.
  Results (big.faa, 10.5k sequences): cluster `-p 1` 8.69 s / 126 MB -> 8.53
  s / 76 MB (6.94 s / 67 MB); `-p 4` 9.51 / 133 -> 9.48 / 84 (13.19 / 87);
  deepclust `-p 1` 15.16 / 123 -> 14.84 / 74 (11.48 / 67); `-p 4` 16.39 /
  132 -> 16.74 / 75 (20.18 / 94); linclust `-p 1` 0.53 / 51 -> 0.51 / 41
  (0.67 / 34). CPU is unchanged within noise. (The finding measured
  upstream at 73/75 MB with `-p 2`.)
- *Deferred / revisit:*
  - CP-1 (a), not storing the prepared join's `MatchBlock`s
    (`PreparedSeedJoin`, blastp's compact path): implemented with a
    per-partition masked-ordinal bitset and a merge-join iterator in the
    consumer (patches `work/fix17/parallel_maskedblocks.patch` and the
    `JoinBlocks` part of `work/fix17/seed_array_joinblocks.patch`). It cut
    blastp self-search RSS 69 -> 52 MB (upstream 53) and `--very-sensitive`
    66 -> 60, but the second join pass cost 2.5% CPU on `--very-sensitive
    -p 1` (2.43 -> 2.49 s, three runs each), so it was not kept. Exact-size
    block vectors (CP-1 (b), per partition) did not lower RSS. Revisit
    together with a cheaper consumer walk.
  - CP-1 (c), contiguous cluster records: the block's `Vec<FastaRecord>`
    (5 + 1.3 MB with `push` slack), the filtered round copy and the copies
    in `DoubleIndexedBackend::load_query`/`run_reference` (about 2.9 MB each
    at 9k sequences) remain. They no longer set the peak.
  - Cluster single-thread CPU (8.5 vs 6.9 s, 14.8 vs 11.5 s for deepclust)
    is the open single-thread efficiency item.
  - The AVX2 3-frame kernel shares the new layout and compiles, but Rosetta
    has no AVX2, so only the NEON and SSE2 kernels have run.

## Round 11 (2026-12-28)

Findings in `findings11/output-parity.md` (OP-1..OP-4),
`findings11/round10-review.md` (R11-RV-1) and
`findings11/features-portability.md` (FP-1, fixed in a7816be, and the
low note on leftover-temp checks).

### Fixed
- **OP-1 (Medium): `-f 104` was not valid JSON** (replicated upstream bug,
  UPSTREAM_BUGS.md). The JSON branch of `write_tabular_context_row_json_bytes`
  now writes:
  - string values (qseqid, sseqid, qtitle, stitle, qqual, full_qqual, btop,
    ...) escaped per RFC 8259 (`json_escape_bytes_into`): `"` and `\` with a
    backslash, U+0000..U+001F as `\u00XX`, valid UTF-8 copied, bytes that
    are not valid UTF-8 as `\u00XX`;
  - `sallseqid`/`sallacc`/`salltitles` elements escaped the same way
    (`print_title_json_bytes`), and `slineages` names;
  - taxon name lists (`sscinames`, `sskingdoms`, `skingdoms`, `sphylums`, the
    dynamic `s<rank>` fields) as quoted, escaped string arrays
    (`print_taxon_names_json_bytes`): `["Genus a sp1","sp B"]` instead of
    `["Genus a sp1"",sp B"]`, `["K one"]` instead of `[K one]`;
  - `staxids` as a numeric array `[7,10]` (upstream `[7;10]`);
  - an empty taxon list as `[]` (upstream `[N/A]`);
  - with a blocked join and `--unal 1`, no tabular line for an unaligned
    query (upstream writes `q0\t*` into the JSON; the unblocked search and
    `view` already wrote nothing);
  - the non-upstream seed-only `N/A` for numeric fields as `null`
    (unreachable from the CLI: `--ext none` is rejected).

  Records without these fields or characters are byte-identical to
  upstream's (apart from the round 2 comma fix). Tests: `format.rs`
  `json_escape_follows_rfc8259` and the updated helper tests;
  `tests/native_round11_cli.rs` parses the output with a minimal RFC 8259
  parser (no serde_json in the tree) and checks every value. The upstream
  fixture helper `tests/support/json_records.rs` maps upstream's raw values
  to the port's (as it maps the commas), so the fixture tests still compare
  every other byte.
- **OP-2 (Medium): `-f 100` without `-o` was refused.** Upstream writes the
  DAA to standard output; it needs a seekable stdout (on a pipe it fails at
  the end with "Illegal seek / Error calling ftell." after writing most of
  the file). The three refusals (`dispatch.rs`, `dispatch_os.rs`,
  `NativeBlockSink::new`) are gone; when the DAA goes to stdout,
  `util::io::require_seekable_stdout_for_daa` checks before anything is
  written that stdout is a regular file and otherwise fails with "Error: DAA
  output to standard output requires it to be redirected to a regular file
  (it is not seekable). Use -o/--out to name the output file." (exit 1, no
  panic). The stdout file is byte-identical to `-o` (blastp, blocked
  blastp, blastx, `--outfmt daa`), and to upstream's except the documented
  reward/penalty header bytes (offsets 77, 81-84); `view` of it is identical
  in both binaries.
- **R11-RV-1 (Medium): `--ext global` scores depended on the output fields
  for targets whose DP exceeds `max_swipe_dp`** (1M cells): q3/t3_2
  (`tests/data/round11`, cbs 0) gave 626 with score-only and coordinate
  fields (semi-global DP), 627 with `pident` and 688 with traceback fields
  (local 32-bit tier). See the decision below. All field sets now give 627
  at 1880-3000 / 5456-8223 (the printed alignment scores 627).
- **Low (features-portability note): leftover-temp checks** in
  `native_round4_cli.rs`/`native_round5_cli.rs` matched only `diamond-tmp*`;
  Windows names temporary files `diamond-{hash}-{n}.tmp`
  (`TempFileData::init_in`). `is_diamond_temp_name` matches both schemes
  (and the other-target `diamond-tmp-{pid}-{n}.tmp`); the tests' own files
  are named otherwise.
- Docs: UPSTREAM_BUGS.md entries for OP-1 (extends the JSON entry), OP-3
  (XML escaping reads out of bounds for bytes >= 0x80; the port is correct),
  OP-4 (visible effect of the arm64 popcount bug: extra hitless-query records
  with taxon filters on arm64 upstream only) and the R11-RV-1 reproduction,
  all verified on the upstream arm64 binary (OP-4 also on x86_64, which
  agrees with the port). `util::algo::libcxx_sort` states that it models
  libc++ `std::sort` for non-arithmetic element types only.

### Decisions
- **JSON values (OP-1).** Unmapped taxon lists are `[]`, not `["N/A"]`:
  `N/A` is not a taxon name, an empty array is the natural JSON for "no
  taxa", and upstream's own JSON already writes `[]` for an unmapped target
  in `slineages`. Bytes that are not valid UTF-8 are escaped as `\u00XX`
  (Latin-1 reading, lossless and keeps the document valid UTF-8) rather
  than replaced by U+FFFD. Tabular output (`-f 6`) keeps upstream's bytes
  (`;`, `N/A`, raw titles). *Revisitable* (e.g. `["N/A"]` if downstream
  tools expect a string).
- **Semi-global targets above `max_swipe_dp` (R11-RV-1; supersedes the
  round 9/10 "targets above `max_swipe_dp` keep the score-only kernels").**
  - The 32-bit traceback tier is semi-global in semi-global mode:
    `simd_trace_narrow_portable::trace_semi_global_i32` runs the narrow
    semi-global recurrence (no zero floor, the same boundary, tie and flag
    rules) and the same walk (`finish_results`, including the round 10
    boundary-gap rule) on one target in 32-bit cells. Where the 16-bit tier
    does not saturate it gives the 16-bit result exactly (unit test
    `semi_global_i32_trace_matches_narrow_semi_global_tiers`, portable and,
    on AVX2 hosts, the AVX2 kernel); above it, it stays semi-global.
    Upstream's (and the port's former) 32-bit tier is always local.
  - Every semi-global request for a target above `max_swipe_dp` (score-only,
    coordinates, statistics, transcript) goes to that tier
    (`semi_global_traceback_bin`), one target at a time. So the score is the
    printed alignment's score and does not depend on the fields, as for
    smaller targets since round 10.
  - Memory: one trace byte per DP cell of the target, the same bound the
    traceback path already had for these targets (upstream's 32-bit
    traceback uses more). Score-only and coordinate requests on such
    targets used O(band) memory before; now they use that byte per cell too
    (8.4 MB for q3/t3_2). Batching them into the narrow SIMD tiers would
    cost a byte per cell of the batch's common band per lane instead.
  - Where upstream gives the same score for score-only and traceback fields,
    the port equals it (big1: 18/18 such rows). Where upstream differs from
    itself, the port gives the semi-global traceback (q3/t3_2 627, upstream
    626/688; t4_0 1812, upstream 1799/1841).
  - If the 32-bit walk cannot reproduce its end score (the narrow tiers would
    promote; not seen), the target falls back to the local recurrence as
    before.
  - *Revisitable:* keep the score-only kernels for score-only requests on
    these targets (O(band) memory) and accept that their score is the DP end
    score, up to `(n - 1) * gap_extend` below the traceback score in
    boundary-gap cases (round 9 semantics).
- **OP-2:** a non-seekable stdout gets a clear error up front instead of
  upstream's late ftell failure and truncated file; the condition is the
  same (a regular file is required).

### Verification
- Against the a7816be binary (`work/fix18/bench.sh`, the round 10 bench
  list): 345 outputs (blastp default/`--very-sensitive`/`--ext full`/
  `--ext global`/self, `--swipe` cbs 0/1, blastx with and without `-F 15`,
  long reads, cluster/linclust/deepclust and the cluster-parity case lists at
  `-p 1`/`-p 4`) are byte-identical; CPU and RSS unchanged within noise
  (`--ext global` q200 0.35/0.36 s, q.faa `-p 4` 1.09/1.09 s).
- The output-parity case lists (807 cases: tabular with every field,
  -f 0/5/6/101/102/103/104, headers, `--unal`, `--un`/`--al`, compression,
  blocks, blastx, taxonomy, view): 796 identical; the 11 that differ are the
  ten `-f 104` cases with titles containing `"`/`\`, FASTQ qualities with
  `"`/`\`, taxon fields or blocked `--unal 1` (only the intended fields
  change; every output parses as JSON) and the DAA-to-stdout case (now exit
  0). DAA files (`-o`, `-a`, blocked) and their `view` output in -f 0/5/6/
  101/103 are identical.
- `--ext global --very-sensitive` on `round10-review/big1` (6 queries of
  3000 aa, 18 targets of 4000-8000 aa, most above `max_swipe_dp`): the
  score-only, coordinate, `pident` and traceback field sets now report the
  same score in all 18 rows (before: 3 rows differed with `pident`, 7 with
  traceback fields), and every printed alignment rescores to the reported
  score (cbs 0). 15 rows are unchanged; q1/t1_2 (11227 -> 11228), q3/t3_2
  (626 -> 627) and q4/t4_0 (1799 -> 1812) changed. CPU (`-p 1`): score-only
  0.25 -> 0.31 s, RSS 15 -> 21 MB; traceback fields 0.55 -> 0.55 s, RSS 36 ->
  21 MB.

## Round 12 (2026-12-28)

Findings in `findings12/round11-review.md` (R12-RV-1..3 and the NUL-title
aside; R12-RV-4/5 are handled separately), `findings12/dbtools-parity.md`
(DB-1..3) and `findings12/cli-parity.md` (CP-1 and the `--ext` help line).

### Fixed
- **R12-RV-1 (Medium): DAA to stdout was silently corrupt** with `>>`, with
  bytes already in the file, or with `-v`/`--log` (replicated upstream bug,
  UPSTREAM_BUGS.md). `util::io::require_seekable_stdout_for_daa` now also
  refuses, before anything is written, a stdout in append mode (`O_APPEND`;
  "cannot be appended to a file (>>)") and a stdout whose position is not 0
  ("requires the output to start at the beginning of the file"); on Windows
  a non-zero position of a disk file (cmd's `>>` seeks to the end). The
  writers to stdout during a DAA run were checked: the only one was the
  colour reset after the release-age warning (`source_config.rs`, upstream
  `reset_color()` defaulting to `cout`), which now goes to stderr; message,
  verbose and log streams already write to stderr/`diamond.log`. The
  `--log-extend` traces (hidden option, `extra` builds) also write to stdout,
  as upstream; DAA to stdout with `--log-extend` is refused.
- **R12-RV-2 (Medium): DAA to `> /dev/null` was refused.** Seekability is
  now probed (`lseek(1, 0, SEEK_CUR)`) instead of requiring a regular file;
  terminals are refused first (macOS lets `lseek` succeed on a tty), pipes
  fail the probe. On Windows a non-console character device (`NUL`) is
  accepted, a disk file must be at position 0, anything else is refused.
- **R12-RV-3 (Medium): JSON was still invalid in two cases** (replicated
  upstream bug). A numeric cell that formats as `inf`/`-inf`/`nan`/`-nan`
  is written as `null` (normalized_bitscore of every DAA record, which stores
  no self scores); `--header verbose/simple` writes no header lines in JSON
  mode (`print_tabular_header_bytes`, shared by search and `view`), so the
  output equals the run without `--header`. Tabular output keeps `inf` and
  the headers; every other JSON byte is unchanged. The upstream fixture
  helper `tests/support/json_records.rs` drops upstream's header lines
  before `[` (output_options case-013).
- **CP-1 (Medium): cluster/linclust/deepclust without `--db`** read stdin,
  truncated `-o` and failed with a misleading error. Upstream's
  `config.database.require()` call sites are `Cascaded::run`
  (cluster/linclust/deepclust), realign, reassign, recluster,
  greedy-vertex-cover and getseq; the last five already had the check. The
  cascaded dispatch now fails with "Missing parameter: --db/-d" before the
  output file is opened or stdin is read. `require()` checks presence, so
  (as upstream) `-d -` and `-d ""` read stdin; `-d ""` used to fail in the
  port with "Error opening file " (the empty name was not treated as a
  stream alias by the cluster input copy) and now clusters stdin like
  upstream (`cluster_database::is_stream_alias`).
- **DB-1 (High): BLAST-db staxids/sscinames lists were reversed**
  (libstdc++ iteration order copied). `BlastDB::taxids` no longer reverses:
  constructor-loaded taxids come out ascending (from the sorted set), as
  libc++'s `unordered_multimap` iterates equal keys in insertion order, and
  as the .dmnd path. Lazily added mappings keep insertion order (also
  libc++). Unit test updated (`[7, 9]`, `[7, 9, 5, 9]`, `[9, 4]`).
- **DB-2 (Medium): `--seqidlist` with two entries naming one sequence**
  failed with "Accession not found" (replicated upstream bug,
  UPSTREAM_BUGS.md). `pin::acc_filter`/`acc_filter_bytes` mark every list
  entry that names one of the OID's seq-ids (raw and formatted
  `acc.version`), and the duplicate `match_accession_bytes` in blastdb.rs is
  gone (it called the same logic). The list keeps its file order
  (`AccessionList`), so the reported missing entry is the first one in the
  file instead of a random one. Lists that already succeeded select the
  same OIDs.
- **DB-3 (High, upstream only):** the `.pal` TAXIDLIST hang is documented in
  UPSTREAM_BUGS.md (verified with `timeout`); the port is unaffected.
- **NUL byte in a FASTA title (aside, Medium):** upstream ends a FASTA title
  at a NUL everywhere (`load_onepass` passes `id.c_str()` to
  `Block::push_back`), and the port's query and FASTA-database loaders
  already did, but the port's `makedb` wrote the full bytes, so its .dmnd
  differed from upstream's (618 vs 612 bytes), its own `getseq` rejected it
  ("Invalid sequence letter") and upstream segfaulted reading it. DMND
  titles are NUL-terminated by format, so `db_builder` now writes, hashes
  and parses accessions from the title up to the first NUL
  (`c_string_bytes`). The .dmnd is byte-identical to upstream's. Upstream's
  crash on an interior-NUL .dmnd (which upstream never writes) is documented;
  the port reads such old files without crashing.
- **`--ext` help line (Low):** now upstream's text
  "Extension mode (banded-fast/banded-slow/full)" (config.cpp:261). The
  accepted values are unchanged (banded-fast, banded-slow, full, global, as
  upstream's `extend.cpp`; `none` is refused since CM-2); upstream does not
  list `global` either, and the help pages are compared with upstream's.

### Decisions
- **Colour reset on stderr for every run, not only DAA-to-stdout runs.**
  Upstream sets the colour on stderr and resets it on stdout, which puts
  `\e[0;39m` into whatever stdout carries (tabular `-f 6 -v > out.tsv`, DAA,
  `view`). That is an upstream bug (mismatched stream), and fixing it only
  for DAA would leave garbage in tabular stdout. The test helper
  `tests/support/source_startup.rs` now expects the reset after the warning
  on stderr and no stdout prefix. Windows changes console attributes only
  (no bytes), unchanged.
- **JSON `--header`: skipped, not refused.** `--header` is a tabular option
  that upstream accepts with `-f 104`; refusing it would break scripts that
  pass it for every format, and JSON has no comment syntax to carry it.
  Skipping keeps the run successful and the document valid. *Revisitable.*
- **Non-finite JSON numbers are `null`** (RFC 8259 has no inf/NaN; `null`
  is the usual encoding and keeps the field present).
- **DAA to stdout requires offset 0 rather than recording a base offset.**
  Writing at a base offset would make `( header; diamond ... ) > f` produce
  a file that is not a DAA at offset 0 anyway (unreadable by `view`), and
  O_APPEND has to be refused in either case.
- **`-d ""` for clustering reads stdin**, as upstream (`require()` checks
  presence, InputFile treats `""` as stdin); only a missing `--db` fails.

### Verification
- Against the b891389 binary (`work/fix19/bench.sh`, the round 10/11 bench
  list): 345 outputs (blastp default/`--very-sensitive`/`--ext full`/
  `--ext global`/self, `--swipe`, blastx with and without `-F 15`, long
  reads, cluster/linclust/deepclust and the cluster-parity case lists at
  `-p 1`/`-p 4`) are byte-identical; `makedb` of the perf-sweep `db.faa`
  (3.6 MB .dmnd) is byte-identical.
- The output-parity case lists (807 cases: tabular with every field,
  -f 0/5/6/101/102/103/104, headers, `--unal`, `--un`/`--al`, compression,
  blocks, blastx, taxonomy, view): 802 identical. The 5 that differ are the
  two `-f 104 --header` cases (header lines gone, JSON otherwise identical)
  and three cases whose stdout held only the 7-byte colour reset (now on
  stderr).
- DAA to stdout (`work/fix19/daa.sh`): `>>` and a prefixed stdout are refused
  with nothing written; `-v`, `--log` and default-verbosity runs give a file
  identical to `-o`; `> /dev/null` exits 0; a pipe gets the round 11 error.
- JSON (`work/fix19/json.sh`): `view -f 104 ... normalized_bitscore` of a DAA
  parses (`null` in all 175 records), tabular `view` still prints `inf`;
  `-f 104 --header verbose/simple` parses and equals the run without
  `--header`.
- CP-1 (`work/fix19/cp1.sh`): without `-d`, all three workflows print
  "Error: Missing parameter: --db/-d" (exit 1) and leave `-o` untouched, as
  upstream; `-d -` output is identical to upstream's; `-d ""` clusters stdin
  like upstream.
- DB-1 (`work/fix19/db.sh`, dbtools-parity `b2/ncbi`): staxids/sscinames
  output is byte-identical to upstream (the b891389 binary differed).
- DB-2: `XP_000011` + `XP_000011.1` now succeeds and selects the same OIDs
  as `XP_000011` alone (upstream: "Accession not found ... XP_000011.1");
  with two missing entries the first one in the file is reported on every run.
- DB-3 (`work/fix19/db3.sh`): upstream dbinfo and blastp without taxonomy
  fields are killed by `timeout` (rc 124); the port finishes, and its staxids
  run equals upstream's.
- NUL title (`work/fix19/nul2.sh`): the port's `makedb` output for
  `mk/nul.faa` and for a second file with NULs in two titles is
  byte-identical to upstream's; plain input stays identical; upstream and the
  port give the same search output on the new database. Upstream segfaults
  (rc 139) on the old port-built database; the port does not.

### Round 12 semi-global
Findings `findings12/round11-review.md` R12-RV-4 and R12-RV-5, and a flaky
unit test group.

- **R12-RV-4 (High): `--ext global` differs from upstream on targets where
  upstream agrees with itself (q3/t3_0: upstream 5944 for every field set,
  the port 5942).** Not a DP difference. An instrumented upstream arm64 build
  (`work/fix20/up`: `banded_swipe.h` prints every banded SWIPE call's band,
  best score and end cell; NEON and generic `swipe_wrapper` objects relinked)
  shows:
  - Upstream's forward 16-bit semi-global kernel gives 5942 on q3/t3_0
    (band -212..139, end column 3785), the port's score.
  - Score-only fields then report the reversed (start coordinate) pass:
    5944 (round 9 upstream bug: free at the alignment start).
  - Traceback fields take upstream's 32-bit tier (DP 1.34M cells >
    `max_swipe_dp`), which is local (round 9/11 upstream bug): 5944, with an
    alignment that starts at 14/14, off the region boundary.

  Both upstream values are at least the forward semi-global score and agree
  whenever the local optimum ends at the semi-global end cell, so upstream
  looks self-consistent. q7/t7_2 is the same (forward 7095, reversed 7097).
  Round 10's "the DP is upstream's" holds; round 11's "where upstream gives
  the same score for score-only and traceback fields, the port equals it"
  holds only where upstream's traceback is semi-global (DP <=
  `max_swipe_dp`).
  - 200 random target-alone pairs (`work/fix20/genpairs.py` seed 20: 50 to
    4500 aa, 5-45% substitutions, 0-4% indels, leading/trailing overhangs
    of up to 300 aa and truncations on either side; `analyze.py`):
    upstream agrees with itself (score-only, coordinate and traceback
    fields) on 137. The port matches 133 of them in score and coordinates,
    before and after this round. The other 4 (p124, p141, p142, p149) are
    all the case above: upstream's DP above `max_swipe_dp`, its 32-bit
    local traceback, and its forward 16-bit score below the printed one.
    Against upstream's forward DP score (all 172 pairs with a hit and no
    upstream abort): the port equals it in 154 and is higher in 18. All 18
    are boundary-gap walks whose reported score is the printed alignment's
    (round 10). It is never lower.
  - No kernel change. UPSTREAM_BUGS.md (DIAMOND-B112, 32-bit tier) records the
    reproduction. Test: `native_round12_cli`
    `ext_global_large_target_keeps_the_semi_global_alignment` (5942 at
    9-3715 / 1-3786 for four field sets, rescored).
- **R12-RV-5 (Medium): the 32-bit semi-global traceback used one byte per
  DP cell with no cap**, for every field set since round 11 (10k x 10k aa
  with `--band 10000`: 105 MB, against upstream's 11 MB for score-only
  fields). `trace_semi_global_i32` now keeps the full trace only up to
  `SEMI_GLOBAL_I32_TRACE_CELLS` (2^25 cells, 32 MiB per thread). Above
  that it checkpoints:
  - the forward pass keeps the H/E column vectors at the start of every
    block of `ceil(sqrt(8 * columns))` columns;
  - the walk (`finish_results`, now generic over a `TraceFlags` source)
    recomputes one block's flags at a time from its checkpoint.

  The flags are the same bytes, so score, coordinates, statistics,
  transcript and promotion are identical to the full trace for every field
  set. Memory is O(band * sqrt(columns)); time is one more DP pass for
  these targets only.
  - Max RSS, `-p 1 --ext global --comp-based-stats 0` (port before / after
    / upstream):

    | case | score-only | coordinates | traceback fields |
    |---|---|---|---|
    | 10k x 10k aa, `--band 10000` | 105 / 17 / 11 MB | 105 / 17 / 11 MB | 105 / 21 / 362 MB |
    | 6k x 6.2k aa, `--band 6000 --masking 0` | 43 / 11 / 7 MB | 43 / 12 / 7 MB | 43 / 11 / 152 MB |

    CPU for the 10k case: 0.27 -> 0.45 s (coordinates), 0.54 -> 0.90 s
    (traceback fields). Outputs are byte-identical to the round 12 binary
    in all six runs. Targets below the budget (all default-band runs
    seen so far) are unchanged.
  - Tests: `swipe.rs`
    `semi_global_i32_checkpointed_trace_matches_full_trace` (400 random
    targets including boundary-gap walks, CBS, flanks and dead rows; budget
    0 against an unlimited one; a mutation that zeroes the H checkpoint
    makes it fail). `native_round12_cli`
    `ext_global_checkpointed_trace_agrees_across_field_sets`
    (`tests/data/round12/big_*.faa`, about 36M cells: 17403 at 3-6075 /
    38-6231 after a leading boundary gap, the same as the round 12 binary,
    for four field sets, rescored).
- **Flaky ALP generator tests** (`stats::alp_random`, `stats::alp_uniform`,
  `alp::njn_random`: shifted values, then "poisoned lock" for the rest of
  the group). The NJN generator is one global state, as in C++. Every test
  that builds an `alp_data` or a `ScoreMatrix` with untabulated gap
  penalties seeds it and draws from it (`sls_alp_data`
  `init_main_class_members`, `ran2`; through `AlignmentEvaluer::initGapped`
  from `ScoreMatrix::new`). Those tests ran in parallel with the
  seeded-sequence tests, which held a test-only lock that the other tests
  did not take. Test builds now give each thread its own generator state
  (`#[cfg(test)] thread_local!`), and libtest runs every test on its own
  thread. Production keeps the single global state, so output is
  unchanged. The global mutex now tolerates poisoning. `TEST_RANDOM_LOCK`
  is gone.

#### Decisions
- **R12-RV-4: keep the semi-global result; do not replicate upstream's
  local 32-bit tier or its reversed-pass score.** Matching upstream on these
  pairs would mean printing a local alignment (q3/t3_0 starting at 14/14)
  in `--ext global` mode for targets above `max_swipe_dp`, and the same
  target would then be aligned semi-globally or locally depending on its DP
  size. The port's result is upstream's own forward semi-global DP and its
  walk, so it meets the policy (score = printed alignment, fields agree,
  batch-independent). *Revisitable:* only by reverting the round 11 32-bit
  semi-global tier.
- **R12-RV-5: checkpointed trace, not score-only kernels above the
  budget.** The review's first option (score-only kernels for score-only
  requests) gives the DP end score, which differs from the printed
  alignment's in boundary-gap cases. It would bring back the field
  dependence that rounds 10 and 11 removed, and coordinates would need a
  separate reverse pass. The checkpointed trace gives every field set the
  exact full-trace result. Its memory stays below upstream's for traceback
  fields (21 vs 362 MB) and near upstream's for score-only fields (17 vs
  11 MB), for one extra DP pass. The budget (32 MiB per thread) is a
  constant, not tied to `--memory-limit`, because the checkpointed trace
  is exact. *Revisitable:* the budget value.
- **ALP generator per thread in test builds only**, not per instance in
  production. C++ shares one generator across `alp_data` instances; a
  per-instance generator would change nothing for the single-threaded
  production call sequence, but it would be a structural deviation for no
  user-visible gain.

#### Verification
- Against the f74d5a3 binary (`work/fix20/bench.sh`, the round 10-12 bench
  list): 345 outputs are byte-identical. The list covers blastp default,
  `--very-sensitive`, `--ext full`, `--ext global` and self, `--swipe`
  cbs 0/1, blastx with and without `-F 15`, long reads,
  cluster/linclust/deepclust, and the cluster-parity case lists at `-p 1`
  and `-p 4`. CPU and RSS are unchanged within noise. The 200-pair
  `--ext global` set gives the same rows as before (133/137 above).
- `big20k` (gen_big 20000, `--band 20000`): 34 MB score-only and 37 MB
  with `btop`, against 396 MB for f74d5a3; the outputs are identical.
- x86_64 (Rosetta, `work/x86-parity/target`, `-j 2`): the semi-global and
  ALP generator unit tests and `native_round12_cli` pass. q3/t3_0 gives
  5942 at 9/1 (arm64 port: the same); upstream x86 gives 5944 at 14/14,
  as upstream arm64 does.
- The lib tests pass in five consecutive runs (before: one of the earlier
  full runs failed 6 ALP generator tests).

## Round 13 (2026-12-28)

Findings in `findings13/round12-review.md` (R13-RV-1, R13-RV-2),
`findings13/masking-seeding.md` (MS-1, MS-2) and
`findings13/scale-stress.md` (SS-1, SS-2 and the low `--no-unlink` note).

### Fixed
- **MS-1 (High): blastx band chosen per frame.** `add_dp_targets` computed
  the base band from each frame's translated length; upstream computes it
  once from frame 0 (`Extension::band(query_seq->length(), mode)`,
  gapped_score.cpp:127) and uses it for every frame (`hsp_band` still gets
  the per-frame length). A query whose frame-0 length is on a `band()`
  threshold (50, 100, 150, 200, 250, 350, 500) with the hit on a 1-aa
  shorter frame got the smaller band and lost a wide indel. The band now
  comes from `query_seq[0]`. The other per-frame/frame-0 uses were checked
  against upstream (`gapped_final`, `ungapped`, `alt_hsp`, extend's gapped
  filter gate, self-match, composition): all match. The gapped-filter gate
  tested "any frame >= 85" where upstream tests frame 0; frame 0 is the
  longest frame, so this was equivalent, and it now reads as upstream.
  blastp is unaffected (one context).
- **MS-2 (Medium, replicated upstream bug): `--shape-mask` ending in '0'**
  silently gave no alignments (the left-most filter counts the seed hit as
  its own earlier occurrence). `validate_shape_code` refuses it: "Invalid
  shape mask '110110': the last position must be 1." Leading zeros only
  shift the seed and work in both builds (verified: `011011` gives 136
  rows in each), so they stay accepted. Verified on upstream and documented
  in UPSTREAM_BUGS.md.
- **R13-RV-1 (Medium): the checkpointed 32-bit semi-global trace used more
  memory than the full trace** when the band is much wider than the query:
  every checkpoint cloned the full band-width H/E vectors. A checkpoint now
  stores only the entries its column reads, `ph[lo..hi]` and
  `pe[lo+1..hi+1]` for that column's live rows (`Checkpoints`); the other
  entries of the restored vectors are never read (the `clear_rows`
  argument). The full/checkpointed decision is made on actual bytes: full
  trace = live cells + column offsets, checkpointed = 8 bytes per live row
  per checkpoint + one block's trace and offsets; the full trace is kept
  when it fits the 32 MiB budget or is not larger than the checkpointed
  one. Max RSS (`work/fix21/mem.sh`, `--ext global`, query embedded in the
  target): Q=200/T=170k/band 300k 224 -> 28 MB; Q=200/T=200k 280 -> 32 MB;
  Q=120/T=300k/band 400k 493 -> 44 MB; Q=200/T=160k (full trace) 59 -> 58
  MB; the 30k x 30.5k cases unchanged (28 and 16 MB). Output identical in
  every case (btop included). New unit test with band >> query
  (`semi_global_i32_checkpoints_with_band_much_wider_than_query`); the
  random full-vs-checkpointed test now forces the checkpointed path
  explicitly (`trace_semi_global_i32_checkpointed`).
- **R13-RV-2 (Medium): clustering a .dmnd with a blank, space-led or
  NUL-led title failed** ("Missing fields in input line"). Upstream's
  `DatabaseFile::read_seqid_list` runs `Util::Seq::fix_title` (leading
  bytes < 33 removed, blank -> "N/A", tab -> `\t`) and prints
  "Warning: <message>" before `add_seqid_mapping`. Now applied, with the
  same warning, in the cascaded clustering input (`cluster_cmd.rs`,
  cluster/linclust/deepclust) and in `cluster_database.rs` (realign,
  reassign, recluster, which before printed no warning). Output and
  warnings now equal upstream's for cluster, linclust, deepclust, realign,
  reassign, recluster, blastp and `--unaligned-targets` on blank,
  space-led and tab-led titles (`work/fix21/rv2.sh`; the only stderr
  difference is upstream's progress text before the warning). The search
  paths already matched.
- **SS-1 (High, replicated upstream bug): multiprocessing reruns and
  interrupted workers.** (a) `--mp-init` removes the work lists and block
  files of an earlier run from `--parallel-tmpdir` (`align_{todo,wip,done}_N`,
  `join_{todo,wip,redo,done}_N`, `ref_block_N_N`, `ref_dict_N_N`; exact
  name patterns only, the `parallelizer/` logs and other files are kept)
  and says how many it removed. (b) The join token is pushed when this
  push completes the set of distinct chunk ids of the done list (read and
  pushed under one file lock, `FileStack::push_bytes_lines_before`), not
  when the line count equals the chunk count, so stale or repeated entries
  neither start the join early nor prevent it. (c) At the end of a worker,
  a query block whose join has not run and that still lists chunks in
  progress is reported when those chunks belong to no running worker
  ("Warning: query block N is incomplete: K reference chunk(s) were
  interrupted ... run with --mp-recover, then start a worker again."). The
  owner of a chunk is found from the parallelizer logs (`SEARCH BEGIN q i`
  without `SEARCH END`, file `log_<host>_<pid>`). `--mp-recover` already
  requeued in-progress chunks (upstream implements it too; the audit's
  remark that it does nothing was wrong), so the fix only points to it.
  Scenarios (`work/fix21/mp.sh`, 2 workers, 5 query x 22 chunks): rerun
  after a complete run: before, empty output with exit 0; now complete.
  Re-init after a killed run: before, empty output; now complete. Killed
  worker without recovery: now warned; `--mp-recover` plus a worker
  completes it (before and after). A fresh run is byte-identical to the
  non-mp run and to the previous binary.
- **`--no-unlink` (Low): named temporary files are removed once read
  back.** `ScratchFile` (hit-buffer spill, block join files, FASTA
  reference staging, cluster scratch) now deletes its named file on drop
  whether or not `--no-unlink` is set, as upstream's
  `InputFile::close_and_delete` does. After successful runs nothing is
  left (blocked blastp: 110 files before, `-M 0G` spill 85, FASTA db 5,
  blastx 15; now 0, as upstream; `work/fix21/nounlink.sh`). A killed run
  still leaves them, as upstream.
- **SS-2 (upstream only):** `--iterate --global-ranking N` fails in
  upstream's second round with "Dictionary not initialized." (verified on
  the common setup); documented in UPSTREAM_BUGS.md.

### Decisions
- **`--mp-init` clears a used directory instead of refusing it.** The
  stack names are the port's own (`get_ref_part_file_name`), so removing
  exactly those names cannot touch user files, and a refusal would make
  every rerun need a manual cleanup of files the program itself created.
  Running `--mp-init` while workers of the old run are still active was
  never supported (it rewrote `align_todo` under them in upstream too).
- **Join on the distinct chunk set.** This is upstream's intended
  condition ("all chunks searched"); the line count only equals it when
  every chunk is recorded once.
- **Interrupted chunks: warning, exit 0, only for chunks with no live
  owner.** A worker that runs out of work while another still searches a
  chunk is the normal case and must stay silent, and a non-zero exit there
  would break job arrays. A local owner's pid is probed with `kill(pid, 0)`;
  an owner on another host counts as running (not observable), so in a
  multi-node run a chunk of a dead remote worker is not reported (no false
  alarms). Off Unix no owner is probed (no warning).
- **`--no-unlink` files deleted on drop**, also when a run fails part-way
  (upstream leaves the not-yet-read ones in that case). Keeping them would
  need a "read back" state in every user of `ScratchFile`; the option is a
  debugging aid and a killed run (the case where the files matter) still
  keeps them.
- **FASTA cluster input with a blank/space-led title** (upstream aborts):
  cleaned as the .dmnd path does, with the warning, but only for titles
  whose accession would be empty; other FASTA titles keep their bytes and
  no new warnings (upstream's FASTA path never warns).
- **SS-2: no change in the port** (it runs every round correctly);
  deliberate divergence from upstream's failure.
- **MS-2: refuse rather than strip trailing zeros.** Stripping changes the
  seeds near sequence ends relative to `--algo ctg` (which works with
  such masks upstream); a clear error is simpler and cannot surprise.

### Verification
- Against the 1435aa5 binary (`work/fix21/bench.sh`, the round 10-12 bench
  list): 345 outputs byte-identical (blastp default/`--very-sensitive`/
  `--ext full`/`--ext global`/self, `--swipe`, blastx with and without
  `-F 15`, long reads, cluster/linclust/deepclust and the cluster-parity
  case lists at `-p 1`/`-p 4`). The `--no-unlink` runs of
  `work/fix21/nounlink.sh` (blocked blastp, spill, FASTA db, blastx,
  global ranking, cluster, linclust) give the same outputs as before.
- MS-1 against upstream (`work/fix21/ms1.sh`, sorted rows): q9 (default,
  cbs 0, `--max-hsps 2`), s5 `--masking 0` (1560 rows; 4 diff lines
  before, 0 now), s5 `--sensitive --masking 0` (1703 rows; 24 diff lines
  before, 0 now), s5 default, s6, s1, s5 `-F 15`: all identical to
  upstream.
- MS-2, R13-RV-2, SS-1, `--no-unlink`: `tests/native_round13_cli.rs`
  (blastx frame-0 band row, shape-mask errors, cluster/linclust/deepclust
  title cleanup for .dmnd and FASTA, multiprocessing rerun / duplicate
  done entry / interrupted chunk + `--mp-recover`, no files left with
  `--no-unlink`); unit tests for the shape-mask rule and the wide-band
  checkpointed trace.
- `cargo test --release -j 4 --no-fail-fast` and
  `cargo build --all-targets --all-features -j 4` pass.

## Round 14 (2026-12-28)

Findings in `findings14/round13-review.md` (R14-RV-1, R14-RV-2),
`findings14/iterate-ranking.md` (IR-1, IR-2, IR-3) and the follow-ups of
`findings14/unsafe-sweep2.md`.

### Fixed
- **R14-RV-1 (Medium): trailing-0 `--shape-mask` refused in modes where
  upstream works.** The round-13 check ran in `ShapeConfig` construction,
  for every mode. It now runs only where stage 2 runs the left-most filter,
  the predicate of upstream search/stage2.h:98: no minimizer window and no
  sketch size (resolved from the option or the sensitivity preset, so
  `--faster` counts), and none of `--lin-stage1`, target-linear stage 1
  (`--linsearch`, `_lin` iterate rounds) or `--lin-combo`
  (`sensitivity::check_shape_mask_for_round`, also called inside
  `setup_search`). The search driver checks every round of the resolved
  schedule right after it is built (`blastp::check_shape_mask_for_rounds`),
  before queries or references are read, so an `--iterate` schedule fails
  up front instead of in a later round. Verified (`work/fix22/shape.sh`,
  query = db = tests/data/reassign/reference.faa): `1110110 --faster` and
  `--sketch-size 20` give 36 rows, `11111111110 --linsearch`/`--lin-stage1`
  11, `--lin-combo` 10, `--linsearch -g 5` 11, all byte-identical to
  upstream; plain, `--fast`, `--algo 0`/`1` (upstream: 0 rows) and
  `--iterate`/`--iterate faster_lin` are refused.
- **R14-RV-2 (Medium): realign on FASTA failed or renamed sequences.** The
  round-13 FASTA title cleanup (for an empty accession) ran for realign,
  where upstream works with the raw title. It now runs only when the
  database is opened with an OID-to-accession list (reassign, recluster;
  cluster/linclust/deepclust have their own copy in `cluster_cmd.rs`),
  the paths where upstream aborts on such a title. In addition,
  `NativeDatabase::load_seqs` no longer applies `fix_title` to the titles
  it loads (only realign loads titles): upstream's `load_seqs` keeps the raw
  title, and realign prints its `seqid`; the port printed the cleaned
  title's first word ("x" for "> x", "N/A" for a blank title) on both FASTA
  and .dmnd input. Verified against upstream (`work/fix22/titles.sh`,
  `titles2.sh`, `titles3.sh`): realign output is byte-identical for
  "> b dup", "> x", ">", ">\tz y" and "> a" titles, with an empty accession
  named as member or centroid in the clusters file, and on a .dmnd with a
  "> x" title; no extra warning. cluster/linclust/deepclust (upstream
  SIGABRT) keep the cleanup; reassign/recluster with an empty FASTA
  accession (upstream: SIGABRT or "Block::ids()") keep it too.
- **IR-1 (Medium, replicated upstream bug): `--target-indexed` with `-g`
  or `--lin-combo` panicked.** The one-pass seed array builder (query seeds
  in target-indexed mode) stored block id 0 in every entry, as upstream's
  seed_array.cpp:206-216 does; modes that keep query ids then took every
  seed for query 0. `OnePassBufferedWriter::push` now stores the real id,
  as the histogram builder does. Verified (`work/fix22/ti.sh`, `tiu.sh`,
  the audit's d1 set): `-g 10`, `-g 1`, `-g 10 -k 1`, `--lin-combo`, blastp
  and blastx, `-p 1/2`: output byte-identical to the same search without
  `--target-indexed`, and that equals upstream's non-target-indexed
  output; plain `--target-indexed` (`-k 1`, `-b`, `--linsearch`,
  `--lin-stage1`, blastx) byte-identical to the previous binary. Upstream
  bug documented (0 or 3 rows instead of 631/541).
- **blastx `-F` HSP length in blocked, iterated and `view` output** (found
  while checking IR-3). Upstream's `HspContext::parse` counts frameshift
  ops as alignment columns; its HSP builders do not. The same alignment
  printed length 809 / pident 43.4 in a single-block run and 811 / 43.3
  with several reference blocks, in `--iterate` and in `view` (upstream and
  port alike). The port's `parse` now skips frameshift ops, so every path
  prints the builder's values. This is the 811-vs-809 difference the audit
  saw in IR-3: it came from the iterated pipeline re-parsing the HSP, not
  from the smaller round-2 query block (a plain `-F 15` run on only the
  round-2 reads gives 809 in both programs; `-b 0.0000001` gives 811 in
  both). After the fix the port's `--iterate faster -F 15` rows equal
  upstream's `--faster -F 15` rows (round-1 reads) and upstream's plain
  `-F 15` rows on the round-2 reads, all 132 rows.

### Upstream only (documented, no port change)
- **IR-2**: `--linsearch` and `--iterate` schedules with a linear round
  crash (SIGSEGV/SIGBUS, 4-33 GB RSS spikes) when the output loads no
  target titles (`Block::length_sorted` reads the empty `ids_`). Verified
  by reading the source; not rerun because the spikes exceed the 4 GB
  limit of this round. The audit's observations are cited.
- **IR-3**: blastx `-F 15 --iterate faster` (and `faster --fast`, `fast`)
  fails with "Sequence set index out of bounds." after a 1.6 GB RSS peak
  (rerun: rc 1, 1617 MB).

### Decisions
- **Trailing-0 masks with `--iterate`: refused when any round runs the
  left-most filter**, even if every query happens to align in an earlier
  linear round (upstream then gives full output by luck). A round that runs
  the filter reports nothing for its queries in upstream; checking the whole
  schedule up front is the only way to never return silently incomplete
  output.
- **Still refuse rather than fix the left-most window** (the MS-2 decision
  stands): a corrected `len_left` would define behaviour upstream never had.
- **realign keeps raw titles, reassign/recluster keep the cleanup.** The
  rule is "clean only where upstream crashes": upstream realign handles an
  empty accession as a key, while reassign/recluster abort on it (or fail
  with "Block::ids()"). A FASTA "> b dup" next to a real "b" therefore
  fails in reassign/recluster with "Accession is not unique" (upstream
  fails too, differently).
- **Frameshift length: follow the builders, not `parse`.** The single-block
  path is the default and the one every HSP builder agrees with; `parse` is
  the odd one out. The divergence from upstream is limited to `length`,
  `pident` and fields derived from `length` of HSPs that contain
  frameshifts, in blocked, iterated and `view` output.

### Follow-up: `--ext global` arm64 vs x86
- The x86 binary of the unsafe sweep predated rounds 11-13. Rebuilt from
  this tree (`cargo build --release --target x86_64-apple-darwin`, run under
  Rosetta: SSE4.1/SSE2 kernels) and compared with arm64 on the sweep's four
  sets (`work/fix22/x86.sh`; 499-680 rows each, long 2100-residue queries
  included): `--ext global`, `--ext global` with cbs 0 and 3, `--ext full`
  and default are byte-identical (btop included). The earlier differences
  came from the stale binary; no change needed.

### Verification
- Against the 948725c binary (`work/fix22/bench.sh`, the round-13 list plus
  `--iterate`, `-g 20`, `--linsearch`, blocked blastp/blastx and blocked
  `-F 15`): 351 outputs compared, 350 byte-identical (blastp default,
  `--very-sensitive`, `--ext full`/`global`, self, `--swipe`, blastx with
  and without `-F 15`, long reads, cluster/linclust/deepclust and the
  cluster-parity case lists at `-p 1/4`). The one difference is blocked
  `-F 15` (`-b 0.001`): 5 frameshifted HSPs change `length`/`pident` only,
  and the output now equals the single-block run.
- `tests/native_round14_cli.rs`: trailing-0 masks accepted/refused per mode,
  realign raw FASTA titles (upstream rows), `--target-indexed` `-g`/
  `--lin-combo` equal to the plain search, frameshift length equal in
  single-block, blocked and `view` output (fixture
  `tests/data/round14/`); unit test for the left-most shape check.
- `cargo test --release -j 4 --no-fail-fast` and
  `cargo build --all-targets --all-features -j 4` pass.

## Round 15 (2026-12-28)

Findings in `findings15/round14-review.md` (R15-RV-1),
`findings15/regression-matrix.md` (RM-1) and `findings15/taxonomy.md`
(TX-1, TX-2, TX-3).

### Fixed
- **R15-RV-1 (Medium): `--swipe` with a trailing-0 `--shape-mask` was
  refused.** Upstream never seeds in `--swipe` mode
  (run/double_indexed.cpp:155/:317), so the left-most filter never runs.
  `left_most_filter_active` now also requires `!swipe_all`, and
  `check_shape_mask_for_rounds` copies `config.swipe_all` into its input (the
  tuning copy of the setup input does not carry it). Verified
  (`work/fix23/rm.sh`, query = db = tests/data/reassign/reference.faa):
  `--swipe`, `--swipe --ext full` and `--swipe --iterate faster` with
  `11111111110` give 36 rows, byte-identical to upstream. The plain seeded
  run is still refused (round 13/14 decision).
- **RM-1 (Medium): blastx `-F 15 --range-culling --top N` (and
  `--long-reads`) panicked in `IntervalPartition::insert`.** Root cause:
  upstream's 3-frame score-only traceback estimates the query range as
  `end = min(i0 + max_col + band/2, qlen)`, `begin = max(end - (j0 + max_col), 0)`
  (banded_3frame_swipe.cpp:412-413). `i0` and `band` belong to the whole
  SIMD batch (round 10 BP-2 keeps that), so for a target whose diagonal band
  lies far from the batch's widest band, `end` is negative (repro:
  `i0=-349, band=350, max_col=148`, so `end=-26`, `begin=0`). The reversed
  interval reaches `score_only_culling` -> `RangeCulling::add`. Upstream has
  the same values; its `insert` loop (`while (i->first < k.end_)`) does
  nothing for such an interval, while the port built a `BTreeMap` range with
  start > end. `insert` now returns early for `begin >= end`. Upstream also
  splits a node at `begin` (same value, no effect on coverage) and, for a
  reversed interval, writes an empty node at `end`. With a negative `end`
  that node lies before key 0, which no `covered` query reads, so the
  outputs match. Verified: the 8 option variants of the repro and 120
  `lr/` read cases (`-F 15 --range-culling --top 10` and `--long-reads`
  against db126) are byte-identical to upstream (the repro gives upstream's
  one row). Unit test in `util/interval.rs`.
- **TX-1 (Medium): `--taxon-k` failed on a bad taxid of a target no query
  hits.** The search computed species for every reference of the block up
  front, so a taxid missing from nodes.dmp, or a lineage of more than 64
  nodes, failed the run. Now only the frameshift mapper uses that table
  (`species_rank_ids` is computed only when `frame_shift != 0`). It stores a
  per-target `Result` (`legacy::native::TargetRankIds`), and the error is
  raised only when a query's mapper loads that target. That matches
  upstream's lazy `rank_taxid` call in `QueryMapper::load_targets`. The
  join resolves species lazily for each culled target, as before.
  Verified (`work/fix23/tx1.sh`): the stale-taxid (`v3/unhit_big`) and
  70-deep-chain (`v_deep2`) databases now succeed for blastp (single,
  blocked, `--algo 1`, `-f 102`) and blastx (plain, `-F 15`). Rows equal
  upstream's except the TX-3 row.
- **TX-2 (High, upstream bug): `--taxon-k` was ignored with a single
  reference block.** See the decision below. Implementation
  (`native_double_indexed.rs`, `taxon_join`): when `taxon_k != 0`, no
  frameshift, not iterated and the block holds the whole database, the block
  goes through the intermediate-file join (the multi-block code path), and
  the extension runs with `max_target_seqs = unlimited`. `--top` stays as
  given and the join applies `-k`. Documented in UPSTREAM_BUGS.md.
- **TX-3 (Medium, upstream bug): `--taxon-k` dropped unmapped targets.**
  `GlobalCulling::cull_target`/`cull_records` now skip the species cap for
  a target with an empty species set. Documented in UPSTREAM_BUGS.md.

### Decisions (revisitable)
- **TX-2: apply `--taxon-k` in single-block runs, with the result of a
  one-sequence-per-block run.** The option's meaning ("maximum number of
  targets to report per species") should not depend on `-b`/database size.
  The reference is the `-b 0.000001 -c 1` run, where no block truncates
  before the species cap, so the single-block extension keeps every target.
  This costs extension of all targets that pass the e-value filter, like
  `-k 0`, only for `--taxon-k` runs. Multi-block runs keep upstream's
  behaviour (per-block truncation to `-k`, then the join), so taxon-k runs
  that upstream handles correctly stay identical to upstream. Iterated runs
  and multiprocessing (always joined) are unchanged, as is the frameshift
  mapper (it already culled by species). Consequence: a single-block
  `--taxon-k` run now resolves the species of hit targets, so a stale taxid
  on a *hit* target behaves as in upstream's blocked run. In the port
  (P2-6/IN-8 tolerance) that target gets species 0, and a lineage longer
  than 64 fails. To revert to upstream parity, drop `taxon_join`.
- **TX-3: targets without a taxonomy mapping are never capped by
  `--taxon-k`.** Upstream's `taxons_exceeded == size()` is vacuously true
  for them. That is inconsistent with mapped targets that have no species
  ancestor (species 0, capped at k), and it silently removes hits. They
  are now subject only to `-k`/`--top`. This differs from upstream only for
  unmapped targets after a query's first target. To revert, remove the
  `!is_empty()` guards in `target_culling.rs`.
- **RM-1: a reversed interval is a no-op in `IntervalPartition::insert`**
  instead of upstream's overwrite of the node at `end`. Upstream's
  overwrite could erase coverage that earlier intervals recorded if `end`
  were inside the query, and it does not change any output when `end < 0`,
  the only case observed.

### Verification
- Against the 0873bf3 binary (`work/fix23/bench.sh`, the round-14 list:
  blastp default/`--very-sensitive`/`--ext full`/`global`/self/`--swipe`,
  `--iterate`, `-g`, `--linsearch`, blocked, blastx with and without `-F 15`,
  `--range-culling --top 10`, long reads, cluster/linclust/deepclust and the
  cluster-parity case lists at `-p 1/4`): 351 outputs compared, all
  byte-identical.
- `work/fix23/tx.sh`: 13 taxon-k cases (blastp `--taxon-k 1/2`, `-k 3/100`,
  `--top 10/50`, `-f 102`, `-f 0`, `--max-hsps 0`, `--sensitive`, `-p 4`;
  blastx `--taxon-k 1/2`, `-k 4`, `--top 20`), each on a fully mapped and a
  partially mapped db. The single-block run equals the blocked run in all
  26. On the fully mapped db, blocked output is byte-identical to upstream's
  in all 13 cases. On the partial db it differs only by the TX-3 row
  (`q13 ACC033.1`). `work/fix23/tx2.sh`: `--swipe`, DAA (`view`),
  `--unal 1`, `--query-cover`, `--ext full`, `--min-score`, `-e -k 2`, SAM,
  XML and blastx `-f 102`: single == blocked == upstream blocked.
- `tests/native_round15_cli.rs` (fixture `tests/data/round15/`, expected
  files from upstream): swipe with a trailing-0 mask, range culling with a
  reversed score-only range, single-block `--taxon-k` equal to upstream
  blocked, unmapped targets kept, and bad taxonomy on unhit targets
  tolerated (stale and deep, blastp/blastx/`-F 15`).
- `tests/native_block_taxonomy.rs::blocked_taxon_k_without_rank_fields_matches_upstream`
  (round 6 OD-1, frozen upstream bytes) now compares the mapped rows with
  upstream in order. The fixture's "unmapped" target is kept by TX-3, and
  the test checks that its rows are rows of the same search without
  `--taxon-k`. The frozen files are unchanged.

## Round 16 (2026-12-28)

Findings in `findings16/frameshift-deep.md` (FD-1; FD-2 is handled
separately), `findings16/round15-review.md` (R16-RV-1, RV-2, RV-3) and
`findings16/fuzz3.md` (F3-1 to F3-5).

### Fixed
- **FD-1 (High, upstream bug): `view` of a `-F`/`--long-reads` DAA printed
  the wrong `qseq_translated` and could abort.** Root cause:
  `FieldId::QSeqTranslated` walked the transcript only when the config had
  `frame_shift` set, as upstream (`blast_tab_format.cpp:575-585`); `view`
  never sets it, so it printed the single-frame query range. That is the
  wrong sequence for every frameshifted HSP, and a frameshift that moves the
  HSP end past the frame made the range end beyond the frame ("Source
  query-character output dereferences..."). Now the transcript is walked
  whenever it holds a frameshift op (`format.rs`); without one, the walk
  yields exactly the range, so blastx without `-F` is unchanged. Verified
  (`work/fix24/fd1.sh`): `chim3.fna` view == direct search for all 28
  fields (25 rows, previously 0 rows + error); 520-read `-F 15` DAA: 3360
  rows (previously 2672 + error), and `--long-reads`: every row common to
  view and search agrees except `qseq_translated` positions where the
  search prints masked `X` (44 rows each, the same class of difference as
  blastx without `-F`); blastx and `--sensitive` blastx view output
  byte-identical to the 72dc284 binary. Documented in UPSTREAM_BUGS.md.
- **R16-RV-1 (High): single-block `--taxon-k` kept every hit of the query
  block in memory.** Root cause: TX-2 sends the block through the
  intermediate-file join with an unlimited target limit, and the join path
  kept the whole block's `NativeSearchCapture` until the block ended before
  `write_block` serialised it (blocked `-k 0` had the same shape). Now every
  block that goes to the join (several reference blocks, `--iterate`,
  single-block `--taxon-k`; not global ranking) streams: the ordered sink
  hands each query's matches to a consumer that marks aligned queries and
  targets and appends the query's intermediate records to the join file
  (`ReferenceDictionary::write_query_block`, the per-query part of
  `write_block`, so the file is byte-identical). `search_block` streaming
  now also supports translated (blastx) query blocks (`StreamedQuery::record`
  is `None` for them). Verified (`work/fix24/mem.sh`, mem1500, -p 2, max
  RSS): `--taxon-k 1` 709 -> 71 MB; blocked `-k 0` (`-b 0.0005`) 209 ->
  53 MB; blocked `--taxon-k 1` 61 -> 30 MB; blocked default 61 -> 30 MB;
  every output byte-identical to the 72dc284 binary.
- **R16-RV-3 (Medium): a stale taxid on a hit target was fatal with `-F`.**
  `ReferenceSource::species_of_taxids` (the frameshift mapper's species
  table) now gives species 0 to a taxid missing from nodes.dmp, as the join
  (`TaxonomyTree::rank_taxid`) and the non-`-F` paths do; only "Path in
  taxonomy too long" remains an error. Verified (`work/fix24/stale.sh`,
  round15-review `stale` db): blastp, blastx, `blastx -F 15` with
  `--taxon-k 1`, and `blastx -F 15`, single and one-sequence blocks, all
  exit 0 with single == blocked.
- **F3-1 (Medium, upstream bug): incomplete custom matrices were accepted.**
  `custom_scores_from_bytes` now refuses a file that ends before every
  header letter has a row (also an empty header), and a row whose last
  cell fails to parse ("Invalid custom scoring matrix file format.").
  Verified (`work/fix24/mat.sh`): `r5nonl`, `r1nonl`, `fuzzcase`,
  `lastdash`, `lastx` refused; the full matrix with and without final
  newline gives byte-identical output to the 72dc284 binary. Documented in
  UPSTREAM_BUGS.md.
- **F3-2 (Medium): CRLF record with a blank sequence line.** See the
  decision below. The FASTA tokenizers (`for_each_source_fasta`,
  `RecordReader::read`) treat a sequence field that is only the CR of a
  CRLF blank line as missing, so `>a\r\n\r\n` is "Missing fields in input
  line" like `>a\n\n`. makedb now skips records whose sequence is empty
  (upstream's `load_seqs` does; the port failed "sequence of length 0").
  Verified (`work/fix24/empty.sh`, `empty2.sh`, `empty3.sh`): LF blank,
  CRLF blank, LF/CR mixed and trailing variants give the same result in
  makedb, FASTA database (single and blocked), query input and cluster;
  records with only blank lines (`>a\n\n\n`, its CRLF form, `>a\n\r\r\n`):
  makedb stores 2 sequences (as upstream), the FASTA database and queries
  report the same hits as upstream, `cluster` prints `b b / a a / c c`.
- **F3-5 (Medium, upstream bug): XML not well-formed with control
  characters in titles.** The XML escape table (`EscapeSequences::xml`,
  also used by `xml::escape_xml`) maps bytes 0x00-0x08, 0x0B, 0x0C and
  0x0E-0x1F to U+FFFD. Verified (`work/fix24/xml.sh`): search and `view`
  `-f 5` output with such titles parse with `xml.dom.minidom`; removing the
  control bytes and U+FFFD from both gives identical files; `-f 5` without
  such titles is byte-identical to the 72dc284 binary. Documented in
  UPSTREAM_BUGS.md.
- **F3-3, F3-4 (upstream only).** Documented in UPSTREAM_BUGS.md (verified
  on upstream: `MKVLLXXXXAAW` / `MKVLLAAAAW` stored for 0xFF / 0xE9 bytes and
  SIGSEGV in `cluster`; cluster `c a` and `--unaligned-targets` `c` for the
  empty record `a`). The port was already correct.

### Decisions (revisitable)
- **R16-RV-2 (supersedes round 15 TX-3): targets without species are one
  group capped at k.** An unmapped target (empty taxid list) counts as
  species 0, the bucket of mapped targets that have no species ancestor
  (`GlobalCulling::species_or_zero` in `target_culling.rs`, used by both
  the join and the frameshift mapper). Round 15 left them uncapped, which
  made `--taxon-k` nearly a no-op on partially mapped databases (7462 of
  7500 rows on `sp5`) and brought back the `-b` dependence (5041 rows with
  `-b 0.0005`). Now `sp5` gives 1800 rows with every `-b` (single,
  `-b 0.0005`, `-b 0.0001`), `sp5q30` 180 rows also with
  `-b 0.000001 -c 1`, and the fully mapped `sp5m` stays byte-identical to
  upstream (1500 rows). Upstream drops every unmapped target but a query's
  first (1525 rows on `sp5`); documented in UPSTREAM_BUGS.md (TX-3 entry).
  To revert to round 15, skip the species check for an empty set.
- **R16-RV-3: missing taxonomy node -> species 0 also with `-F`** (P2-6
  tolerance); upstream fails "No taxonomy node found for taxon id N".
- **F3-2: CRLF is identical to LF in every FASTA path.** Upstream (checked
  on 2.1.24 for makedb, FASTA database, query input and cluster) refuses
  `>a\n\n` ("Missing fields in input line"), but accepts `>a\r\n\r\n`
  (whose lone CR forms a field) and then drops the empty record with the
  F3-4 numbering bug. The port refuses both. Records whose sequence lines
  are all blank (`>a\n\n\n`) are dropped by upstream in every path; the
  port drops them in makedb and query input, and keeps them in a FASTA
  database and clustering input with their own OID (they cannot align, and
  the database count includes them as upstream's does), so every later
  record keeps its name (F3-4 is not replicated).
- **F3-5: U+FFFD for XML-forbidden control bytes**, not dropping them:
  dropping would join words (`desc\x1fone` -> `descone`) and hide that the
  title had a byte there; U+FFFD is the standard replacement character, is
  valid XML 1.0 in UTF-8, and cannot be mistaken for a title letter.
  Character references (`&#x1F;`) are not allowed in XML 1.0 either.
- **R16-RV-1: streaming covers all join blocks**, not only single-block
  `--taxon-k`, since the per-query records are identical and it also bounds
  blocked `-k 0`/`--iterate` memory.

### Verification
- See the per-item checks above.
- Against the 72dc284 binary (`work/fix24/bench_all.sh` + `extra.sh`: the
  round-15 list of blastp/blastx modes, `-F 15`, range culling, long
  reads, `--iterate`, `-g`, `--linsearch`, blocked blastp/blastx/`-F`,
  cluster/linclust/deepclust and the cluster-parity case lists at `-p 1/4`,
  plus makedb of normal input, blocked `-k 0` blastp/blastx, blocked
  `--iterate`, blocked DAA + `view`, `--un`/`--unaligned-targets`, XML and
  SAM): 360 outputs compared, all byte-identical except the SAM `@PG`
  command line. Max RSS within 15% everywhere; single-block `--iterate`
  52 -> 59 MB (the join file's write buffer is now allocated before the
  search instead of after it).
- `tests/native_round16_cli.rs` (fixture `tests/data/round16/`): FD-1 view
  vs search (frameshift and plain blastx), RV-1 join output unchanged for
  blastp/blastx `--taxon-k`/`-k 0`, RV-2 unmapped cap and `-b`
  independence, RV-3 stale taxid with `-F`, F3-1 matrices, F3-2 CRLF/LF
  equivalence, F3-4 numbering, F3-5 XML.
- `tests/native_round15_cli.rs::taxon_k_keeps_unmapped_targets` updated for
  RV-2.

### Round 16 performance
Finding `findings16/frameshift-deep.md` FD-2. CPU = user+sys
(`/usr/bin/time -l`, best of 3), arm64, `-p 1` unless noted; RSS = peak
resident. Format: before -> after (upstream). Inputs are in
`work/frameshift-deep` (db `r.dmnd`); scripts in `work/fix25`.
- **FD-2: blastx `-F` / `--long-reads` used about 2x upstream CPU.** 75% of
  the samples were in the scalar 3-frame traceback kernel
  `banded_3frame_swipe_range`, which called a branchy index closure (five
  range tests) for each of the ~6 H reads/writes per cell, with bounds
  checks on every access. The H matrix itself must stay: the affine-gap
  traceback (`traceback_3frame_with_index`) walks H back along rows and
  columns, as Source's TracebackMatrix keeps its scores. The kernel now
  stores H and the trace column-major with one all-zero pad column in front
  and an all-zero pad row on each side of every column (`(band + 2) * 3`
  slots per column), so every predecessor of an in-band cell (rows
  `r-1..=r+1` of the previous column, row `r-1` of the current one) is a
  fixed offset and a cell that is never computed reads 0, which is what the
  old out-of-band slot 0 gave. Per row it takes one 9-slot window of the
  previous column, the 3-slot H/trace/hgap windows (one bounds check per
  row instead of per access), keeps the cell above in registers, and reads
  the score from a per-column 32-entry profile. Rows with
  `2 <= i <= min frame length` take the check-free path; the edge rows keep
  the reference's per-frame skip / frame-shift-predecessor checks
  (`three_frame_cell` takes the shift candidates as `Option`). Comparison
  order, ties, end point selection and the traceback are unchanged. The
  round-15 kernel is kept as `banded_3frame_swipe_range_reference`
  (`#[cfg(test)]`); `randomized_range_kernel_matches_reference` compares
  the whole result (score, end points, frames, coordinates, transcript) on
  6000 random cases (unequal and out-of-order frame lengths, masked
  letters, bands crossing both ends, widths up to 200, five gap /
  frame-shift settings including `-F 0` and `-F 1`).
  Results: reads (520) `-F 15` 0.53 -> 0.27 s (0.25); reads4 (2080) `-F 15`
  2.00 -> 1.05 (0.90), 36 MB both (22); reads4 `--long-reads` 1.67 -> 0.96
  (0.82); long1 `-F 15` 0.70 -> 0.35 (0.33); long2 `-F 15` 0.62 -> 0.30
  (0.29); long2 `-F 15 --max-hsps 0 -k 0` 1.13 -> 0.45 (0.41); reads
  `-F 15 --band 1000 -p 2` 2.43 -> 1.03 (1.05), 75 -> 79 MB (261); reads4
  `-F 15 -p 4` 2.22 -> 1.26 (1.14); reads4 `--long-reads -p 4` 1.94 -> 1.21
  (1.07); plain blastx reads4 0.37 -> 0.37 (0.43). RSS is otherwise
  unchanged (the pad rows/column add `2/band` to the traceback matrix).
  All within 1.17x of upstream.
- Verification against the dcd853c binary (`work/fix25/all.sh`, `daa.sh`):
  the auditor's case lists 1-7 (`-F 1..30`, strands, gencodes, range
  culling/cover/top, `--max-hsps 0/1/2/3`, `-k`, sensitivities, matrices,
  gap penalties, masking, cbs 0-4, `--band 1/3/8/1000`, blocks, `-f 0/5/101-104`,
  `--long-reads` variants) on the 520-read and short/edge sets, list 1 at
  `-p 4` on 520 reads and on long2, list 6 at `-p 1`; an extra list
  (`-F 1/15/30`, `--max-hsps 0/3`, strand plus/minus, range culling with
  `--top`, `-f 0/5/6` with all frame fields, `--long-reads`, plain blastx)
  at `-p 1` and `-p 4` on 520/2080 reads, long1, long2, short and one-read
  inputs; blastp default/`-f 0`/`--max-hsps 0 -k 0`/`--very-sensitive` at
  `-p 1/4`; DAA + `view` (`-f 6` all fields, `-f 0`) for `-F 1/15/30`,
  `--long-reads`, `--max-hsps 0`, range culling at `-p 1/4` on 520, 2080
  and long2. 397 search outputs and 108 DAA/view files: all byte-identical
  except the SAM `@PG` command line (binary path).
- Profile after the change (`sample`, reads4 x4, `-F 15`): the kernel is
  1239 of ~2050 busy samples (60%), the SIMD score-only kernel 442 (22%);
  nothing else above 3%. Not pursued further (target met).
- *Deferred / revisit:*
  - The kernel is still scalar i32 like Source's traceback; per-target
    `h`/`trace` allocation is zeroed and freed per target (`madvise` ~3%).
    A reusable per-thread buffer would save that.
  - Observed, not changed (upstream does the same): `view` of a `-F 1` DAA
    on the 520-read set fails with "Query sequence index out of bounds"
    after the first row (upstream aborts, rc 134). The `-F 15/30` DAAs view
    fine. *Fixed in round 17 (R17-RV-1).*

## Round 17 (2026-12-28)

Findings in `findings17/round16-review.md` (R17-RV-1, R17-RV-2),
`findings17/daa-view.md` (DV-1 = R17-RV-1, DV-2, DV-3) and
`findings17/blastp-parity-final.md` (BP-1 and two doc notes; BP-2/BP-3 are
handled separately). Scripts in `work/fix26`.

### Fixed
- **R17-RV-1 / DV-1 (High, upstream bug): valid low-penalty `-F` HSPs were
  rejected with "Query sequence index out of bounds"** in `view` and in
  blocked/iterated searches. `Hsp::parse_with_query` checked the query
  position before every transcript op. The 3-frame DP can end with `.../1`:
  the frameshift op sits at `(frame, len(frame))`, one codon past a shorter
  frame, and reads no letter. Now only ops that read or advance the query
  are checked, and the end-of-alignment check (`<=` frame length) stays.
  Verified (`v1.sh`): on the 520-read set with `-F 1/2/3/5`, blocked
  (`-b 0.00002 -c 1`) output is byte-identical to single-block output.
  `view` differs from the search only in the masked `X` letters of `btop`
  (the documented FD-1 class; 57/30/9/3 rows). Before the fix, blocked runs
  and `view` failed. `r6.fna` and `fail_r6_p217.fna` with `-F 1/3/5`: blocked
  and `view` equal the single-block search. Corrupt DAAs (`fuzz.py`, 700
  random 1-4 byte mutations of two `-F 1` DAAs, `-f 6` and `-f 0`): exit 0
  or 1 every time, no panic. Documented in UPSTREAM_BUGS.md.
- **R17-RV-2 (Medium, upstream bug): XML `BlastOutput_query-def` was cut
  inside an entity or a U+FFFD sequence.** The raw title is now cut at
  `\x01` before escaping. Verified (`v2.sh`): `A&B\x01`, `\x02\x01`, `<x> &`
  and plain titles all parse with `xml.dom.minidom` and decode as UTF-8;
  titles without an escape before the `\x01` give output byte-identical to
  the 6f3e59e binary. Documented in UPSTREAM_BUGS.md.
- **DV-2 (Medium, upstream bug): `view` printed wrong `qnum`/`snum`/
  `corrected_bitscore` and an empty `full_sseq`.** See the decision below.
- **DV-3 (Medium, upstream bug): `view` computed blastx e-values with the
  frame +1 length.** See the decision below. Verified (`v3.sh`, the daa-view
  cases regenerated with the new binary): `view` equals the direct search
  in `evalue`, `bitscore`, `score` and `corrected_bitscore` (and
  coordinates/frames) on every row for blastp plain/`-b`/`--sensitive`/
  `--max-hsps 0` and blastx plain/`-F 1/15/30`/`--range-culling`/blocked/
  blocked `-F 15`/`--iterate`/`--max-hsps 0`/`--sensitive`/`--strand
  minus`, and `--long-reads` with `view --top 10`. The 6f3e59e binary
  differed in 475 of 1228 plain blastx rows. The 520-read plain blastx DAA
  views with the same e-values as the search (3240 rows; 1170 changed from
  before).
- **BP-1 (High): B, J and Z never seeded in the double-indexed search.**
  `seed_map8` masked every letter `>= 20`. Upstream's `enum_seeds` reduces
  through `Reduction::map_` (`basic.cpp:277`, zero-filled; only MASK and
  STOP map to MASK_LETTER), so B/J/Z (and codes 25-30) seed as bucket 0
  (`A`), as the left-most filter (`is_amino_acid`) and `--algo 1` already
  did in the port. `seed_map8` now maps every letter except
  MASK/STOP/DELIMITER through the reduction map, with annotation bits
  stripped as before. The unit test
  `seed_reduction_table_preserves_masking_semantics` was updated.
  Verified (`v5.sh`): the auditor's `z/qz.faa` vs `dbz.faa` is now
  byte-identical to upstream in all 12 modes tried (default 119, fast 33,
  mid 189, sensitive 196, very/ultra 200, linclust-20 145, `--algo 1`,
  `--sensitive --algo 1`, shapes-30x10, more-sensitive, `-b 0.01 -c 1`). It
  also matches with the letters on the target side (178), against a `.dmnd`
  database, and on the single pair `v5`/`t3`. The `qa.faa` controls are
  unchanged and identical. Other seed paths checked:
  - These already matched upstream: `set_seed`/`seed_partition` (pair10,
    `is_amino_acid`), `set_seed_shifted`, the hashed/contiguous seed
    iterators (minimizers, sketches, linclust), the cluster external seed
    table (`reduce`, like `reduce_seq`), and `seed_is_complex`
    (`>= TRUE_AA`, as upstream). The kmer code uses `< TRUE_AA`, as
    upstream's `kmer.h`.
  - `set_seed_with_complexity` (`< TRUE_AA`) is used only in unit tests.
  - makeidx and cluster stage 0 seed through `seed_array.rs`, which uses
    `seed_map8`.
  Clustering: see the residual note below.

### Decisions (revisitable)
- **DV-2: `qnum`, `snum` and `full_sseq` are refused in `view`** ("Output
  field qnum is not supported for the DAA format.", checked after the
  output format is built, like the taxonomy refusal). A DAA has no data
  for them:
  - It stores only aligned queries, without their input index (header
    `query_records` 48 of 80 queries in `p_plain`), so `qnum` cannot be
    derived.
  - The target dictionary holds titles and lengths, not OIDs.
  - No subject sequences are stored.
  `corrected_bitscore` is computed in `view` (tabular/JSON, only when
  requested; not blastn, whose search prints 0) from the score, the HSP's
  frame length and the subject length. That is the formula of the search
  and of the blocked join (`Hsp(IntermediateRecord)`). It uses a
  non-panicking `ScoreMatrix::try_bitscore_corrected`, so a corrupt DAA
  gives an error instead of a panic. Upstream view prints 0 / dictionary
  index / 0.0 / empty. Revert: drop `check_view_fields` in `view.rs`.
- **DV-3: the search's query length for view e-values; a `-F` DAA records
  its frameshift penalty in header2 `reserved1`** (file offset 84).
  - The search uses the HSP's own frame length, except the 3-frame `-F` DP,
    which uses the strand's first frame (same length as frame +1). `view`
    cannot take `-F` ("Option is not permitted for this workflow"), and no
    upstream header field records it. So the writer stores the penalty in
    `reserved1` (`DaaRunMetadata::frame_shift`). Upstream writes 0 there
    and never reads it; the files stay readable by upstream.
  - `merge-daa` copies the field from the first input (mixed inputs are not
    refused: the first header wins, as for every other field).
  - `view` uses frame +1's length when `reserved1 != 0` or the HSP has a
    frameshift op, and the HSP's frame length otherwise.
  - Residual: frameshift-free frame 2/3 HSPs of an *upstream-written* `-F`
    DAA now get the own-frame e-value, a one-codon difference (301 of 1230
    rows of the daa-view `x_F15` upstream DAA; before, those rows matched
    and plain blastx rows did not).
  - DAA bytes change only for `-F` searches (offsets 84-87). The
    `--range-culling`/`--long-reads` DAAs are included, since they are
    `-F 15`.
  - Revert: write 0 and use `context[0]` again in
    `DaaMatchIterator::next`.
- **Single-block `-F` computes `corrected_bitscore`** (upstream prints 0.0;
  its blocked join computes it). It is set in
  `NativeBackend::banded_3frame_swipe` with the join's formula (the HSP's
  frame length, the target length), so single-block, blocked and `view`
  agree. This is the same class as the round-2 decision for
  `normalized_bitscore`/`approx_pident` with `-F`. It changes only the
  `corrected_bitscore` column of single-block `-F` output (`xF15cb`: all
  3360 rows). Documented in UPSTREAM_BUGS.md.
- **BP-1: match upstream (B/J/Z seed as `A`)**, not the alternative of
  documenting the port's masking. It is the smaller change, it makes the
  port consistent with its own left-most filter and `--algo 1`, and it is
  not a crash/UB/garbage case.
- **arm64 FMA `approx_pident` ties (BP note):** upstream's arm64 build
  contracts `raw/m*16.56 + 11.41` (`Stats::approx_id`) into one `fma`, so
  exact `.x5` ties round once (e.g. 33.94999 -> 33.9); the port rounds twice
  (33.95 -> 34.0), as an x86 upstream without FMA does. This affects 5 of
  2689 and 12 of 126399 rows in the blastp-parity sweep, by ±0.1. Not
  changed: `f64::mul_add` would match arm64 upstream and then differ from
  x86 upstream.
- **cbs 2-4 with `--max-hsps` != 1 without `--ext full`:** upstream fails
  "Traceback with adjusted matrix not supported" (re-verified on d2 for
  cbs 2/3/4 with `--max-hsps 0` and cbs 2 with `--max-hsps 3`); the port
  completes. Now listed in UPSTREAM_BUGS.md (the round-4 remark only
  covered `--max-hsps 3`).

### Residual, not changed
- **Clustering with B/J/Z differs slightly from upstream.**
  - On the auditor's `z/all.faa`, `cluster --approx-id 30 --member-cover 50`
    gives 202 clusters upstream and 200 in the port (213 before the fix);
    default `cluster` gives 246 and 240.
  - `--cluster-steps default` gives 230 upstream and 222 in the port. 222
    is also what both programs give on the same data with B/J/Z replaced by
    A (`all_a.faa`, identical outputs), and fast/faster_lin/fast_lin/
    shapes-30x10 are identical.
  - The 8 differing assignments are B/J/Z queries whose edge to their
    source target upstream loses: for example `q80_J`/`t80` cluster
    together upstream in isolation and in the A version. Removing any
    single other sequence from the 400 restores the edge in upstream
    (`bis.py`). Upstream is deterministic across runs, threads and
    rotation.
  - Blastp self-searches of the same file (default/`--sensitive`/
    `--fast`, `--index-chunks 2/4`, cbs 0, `--ext banded-fast`, approx-id)
    are identical.
  - Likely cause, by code reading only: upstream's `Reduction::reduce_seq`
    (`reduction.h:92-100`) indexes `map_[(long)seq[i]]` without
    `letter_mask`. A letter carrying `SEED_MASK` (set by `mask_seeds` for
    every seed that contains B/J/Z, which `seed_is_complex` rejects)
    becomes a negative index, read in later index chunks and shapes of a
    self-search, where queries and targets share the masked sequences. The
    port strips the annotation bits, as `Shape::set_seed` does with
    `SEQ_MASK`. Not added to UPSTREAM_BUGS.md, because the effect was not
    verified.
  - Round 21 correction: the `reduce_seq` hypothesis is wrong (with
    `SEQ_MASK` defined, `Sequence::operator[]` already applies
    `letter_mask`). The cause is the arm64 NEON ungapped kernel, which
    scores `SEED_MASK`-flagged target letters 0 in self-searches; upstream
    x86 gives the port's 240 clusters byte for byte (UPSTREAM_BUGS.md
    DIAMOND-B092, OF2-4).

### Verification
- See the per-item checks above.
- Against the 6f3e59e binary (`benchrun.sh`), 388 outputs compared:
  - `bench_all.sh` + `extra.sh` from round 16: blastp/blastx modes, `-F 15`,
    range culling, long reads, `--iterate`, `-g`, `--linsearch`, blocked,
    cluster/linclust/deepclust and the cluster-parity case lists at
    `-p 1/4`.
  - `extra2.sh`: all 10 blastp sensitivities, `--algo 1`, `--max-hsps 0`,
    `--ext full`, blocked, `--iterate`, `-k 0` with 28 fields on the d3
    set (no B/J/Z); `-f 0/5`; DAA `view -f 0/5/6`; blastx `-F 15` single
    block with 14 fields and `-f 0`; plain blastx with 28 fields; plain
    and `-F 15` DAA `view`.
  - All byte-identical except four intended differences: the SAM `@PG`
    line (binary path); `xF15cb` (single-block `-F` `corrected_bitscore`);
    and the plain blastx DAA `view -f 0/-f 6` e-values (DV-3), now equal to
    the search.
- `tests/native_round17_cli.rs` (fixture `tests/data/round17/`):
  - RV-1: blocked and `view` equal the single-block search at `-F 1/3/5`;
    corrupt DAAs exit 0/1 without a panic.
  - RV-2: XML query-def.
  - DV-2: the refused fields.
  - DV-2/DV-3: `view` and blocked equal the search in e-value and
    `corrected_bitscore` (plain blastx with a frame -3 HSP, `-F 15`, `-F 1`).
  - DV-3: the header field, kept by merge-daa.
  - BP-1: the Z pair, double-indexed equals `--algo 1`.
- Unit tests that asserted the replicated upstream behaviour were updated:
  `view::tests::test_run_tabular_writes_alignment_rows` (qnum/snum now
  refused), `xml::tests::test_print_header` and
  `byte_tests::xml_headers_keep_raw_database_and_cut_query_def_before_escaping`
  (query-def cut before escaping).

### Round 17 performance
Findings `findings17/blastp-parity-final.md` BP-2 and BP-3. CPU = user+sys
(`/usr/bin/time -l`, best of 2), arm64 (NEON), `-p 1` unless noted; RSS =
peak resident. Format: before (245d7dd) -> after (upstream). Inputs in
`work/blastp-parity-final` (`d2`, `d3`, `nl/dblong.faa`); scripts in
`work/fix27` (`bench.sh`, `p4.sh`, `suite.sh`).
- **BP-2: `--more/very/ultra-sensitive` used 1.6-2.7x upstream CPU.** A
  byte-tier score-only banded batch with any band wider than 255 (127
  semi-global) left the pair kernels (`banded_score_pair`: the row counter
  of `pair::banded_i8` only counts to the lane maximum) for the portable
  per-lane-gather kernel `score_batch_portable_i8`. Score-only batches do
  not need the row counter at all (upstream uses `DummyRowCounter` there).
  `pair::banded_impl` now has a `TRACK` switch. The new score-only entry
  `pair::banded_score` (`simd_endpoint::banded_score_batch_pair`) skips the
  row counter, its `select_eq` and the row-max store; the recurrence,
  part masks, semi-global handling, gap-penalty overflow lanes and the
  overflow mask are unchanged. `banded_score_pair` uses it for every
  score-only batch it took before, which is faster with the same scores.
  The byte tier now also takes bands wider than the row counter, but only
  where the portable byte kernel would have run (at most 16 lanes, `go`
  and `ge` in 0..=63, CBS long enough). Batches outside that keep their
  old route (portable, or the scalar fallback). The word tier keeps its
  65535 / 32767 band limit (it is only hit with queries over 32k).
  `wide_band_score_pair_matches_portable_and_endpoint_kernels` runs 600
  random batches: queries up to 900, subjects up to 1200 (plus saturating
  query copies), widths up to 2000 inside and overhanging the matrix,
  masked letters, CBS, local and semi-global. Wide batches must give the
  portable kernel's scores and overflow lanes, and narrow ones the
  row-tracking endpoint kernel's.
  Results: d2 `--very-sensitive` 6.53 -> 3.88 (3.60), 107 -> 105 MB (117);
  d3 `--very-sensitive` 9.51 -> 3.92 (3.62); d3 `--more-sensitive`
  6.55 -> 4.11 (4.09); d2 `--ultra-sensitive` 19.72 -> 10.93 (11.11),
  124 MB both (144); d3 `--ultra-sensitive` 31.18 -> 10.96 (11.38); the
  six long targets (`nl/dblong.faa`) `--very-sensitive` 2.42 -> 0.80
  (0.72), 43 -> 44 MB (32). At `-p 4`: d3 `--very-sensitive`
  9.93 -> 4.12 (4.91); d3 `--ultra-sensitive` 32.12 -> 11.59 (13.50).
  Unchanged: `--sensitive` 3.50 -> 3.46 (6.57), default 1.08 -> 1.06 (1.32).
- **BP-3: `--swipe` used 1.5-1.8x upstream CPU.** The kernel was not the
  cause. `pair::full_many` runs at about 16 Gcells/s on the d3 data when
  called once over the whole database, against an effective 12.6 for
  upstream. The cause was the PARALLEL target split. `--swipe` runs
  `full_db_align` with `Flags::PARALLEL`, and on 128-bit hosts
  `swipe_threads_with_config` handed each worker fixed ranges of
  `channels * 4` = 64 targets. Each range was one `full_many` call. Its
  32 byte lanes refilled only from those 64 targets, so most lanes idled
  behind the range's longest target (a 30k-aa target kept 31 idle lanes
  busy for 30k columns). The effective rate dropped to about 6.6 Gcells/s.
  Upstream's PARALLEL workers each run one `AsyncTargetBuffer` stream
  that pulls targets from a shared atomic counter. Now, when the range
  dispatch would run the score-only refilling kernel (`HspValues::NONE`,
  full matrix, byte/word tier, 128-bit host, `full_many_streamable`),
  `full_many_stream` first runs one stream per worker over all targets.
  The workers share one counter (`pair::full_many_stream`; `full_many_impl`
  takes a fetch callback in place of its sequential index). Each target's
  `(endpoint, saturated)` is stored. Then the same 64-target ranges are
  dispatched as before (`dispatch_swipe_precomputed`): HSPs, promotion to
  the next tier and `full_matrix_output_order` per range are unchanged.
  Only the kernel call is replaced by the stored results. A lane's
  recurrence does not depend on its lane or stream, so the result is the
  same. Where `endpoint_full_many` would not run its kernel (AVX2, cbs
  shorter than the query, matrix scale != 1, penalties outside the tier),
  `endpoint_full_many_stream` claims no target and the ranges are
  dispatched as before.
  Tests: `shared_counter_streams_match_single_refilling_call` (1-4 threads
  sharing a counter against one `full_many` call: empty, 2-5k-long and
  saturating subjects, CBS, local/semi-global, byte/word; each target
  claimed exactly once) and
  `precomputed_full_matrix_dispatch_matches_direct_dispatch` (HSPs,
  overflow targets and their order per 64-target range, bins 0 and 1).
  Results: d3 `qt.faa` `--swipe` 11.99 -> 3.94 (6.61), 36 -> 37 MB (28);
  d2 `qt.faa` 9.14 -> 3.45 (6.17), 37 -> 38 MB (27); d3 at `-p 4`
  12.11 -> 5.46 (7.65), 47 -> 50 MB (49). The port is now faster than
  upstream here, mostly because its 32-lane byte tier does the same cells
  in fewer passes than upstream's 16-lane NEON tier.
- Verification against the 245d7dd binary (`work/fix27/suite.sh`, 949
  files):
  - `extra3.sh` (new):
    - `--swipe` cbs 0/1 on d3, plus d2 plain, `-k 5 --max-hsps 0` and
      `--ext global` (rejected in both), with 25 fields.
    - `--more/very/ultra-sensitive` against the long-target db, plain and
      with `--ext global`, `--ext full`, `--max-hsps 0`.
    - The same modes on d3 with cbs 0/2/3/4 and `--ext global`.
    - blastx in these modes, with and without `-F 15`.
    - All of the above at `-p 1` and `-p 4`.
    - The auditor's `cases1.txt` (d2) and `cases3.txt` (d3).
  - The round 16/17 suites (`bench_all.sh`, `extra.sh`, `extra2.sh`): all
    sensitivities, `--ext full/global`, `--swipe` cbs 0/1 at `-p 1/4`, self
    search, blastx with and without `-F` (long reads, range culling), DAA
    and `view`, cluster/linclust/deepclust and the cluster-parity case
    lists at `-p 1/4`.
  - All byte-identical except the SAM `@PG` line (binary path). Exit codes
    are identical too.
  - x86_64 build (Rosetta, SSE4.1, no AVX2, so the SSE pair kernels run):
    the new and existing kernel tests pass, and the 561 `extra3.sh`
    outputs equal the arm64 reference.
- *Deferred / revisit:*
  - `--very-sensitive` remaining gap: `trace_batch_i16` (the traced word
    tier) is about 830 samples on d2 against upstream's ~370 for its traced
    i16 SWIPE; `pair::banded_score` is now ~670.
  - `full_many_impl` reloads the query/CBS pointers and loop bounds from
    the stack in its inner loop (register pressure across the 16 inlined
    variants). The kernel runs at about 16-17 Gcells/s, so this was left.
  - Non-PARALLEL full-matrix callers and AVX2 hosts are unchanged. On
    AVX2 hosts the batched 256-bit kernels take 32 targets per call with
    no refill, so lanes idle behind the longest target of each batch,
    where upstream refills them. Not measured (no AVX2 host here).

## Round 18 (2026-12-28)

Findings in `findings18/round17-review.md` (R18-RV-1) and
`findings18/determinism2.md` (D18-1). Scripts in `work/fix28`.

### Round 18
- **R18-RV-1 (Medium): the round-17 `--swipe` shared-counter streams
  allocated and zeroed per-target arrays per worker per call.** Every
  stream sized an `out` vector to all targets of the call (plus a `done`
  list and an N x 40 B `score_targets` copy), for every query, context and
  score bin of `full_db_align`: (workers + 2) x N x 16-24 B extra peak.
  Now:
  - `pair::full_many_impl` takes a target accessor (`StreamTarget`:
    subject and CBS matrix, cached per lane on refill) and an `emit`
    callback in place of the `targets` slice and `out` array. `full_many`
    keeps writing `out[index]`.
  - `swipe::full_many_stream` reads the `DpTarget`s in place (no
    `score_targets`) and its streams store each claimed result into one
    shared slot array (`AtomicU64` per target: score, subject end and the
    saturation bit, `pack_stream_result`; score-only results have
    `query_end` 1). Each index is claimed once by `fetch_add`, so the
    writes are disjoint; the merge pass is gone. The slot array lives in a
    thread-local (`STREAM_RESULTS`, `try_borrow_mut` with a local fallback)
    and is reused across calls.
  - Per-stream state is O(lanes); the only per-target memory is the one
    8 B slot per target.
  Measured (`mem.sh`, 300k targets of 6-10 aa, `/usr/bin/time -l`), RSS
  245d7dd / 0c1d132 / now: 20 queries `-p 1` 108.6 / 133.6 / 113.0 MB,
  `-p 2` 109.0 / 137.9 / 111.1 MB; 400 short queries `-p 1` 108.8 / 132.9
  / 111.2 MB (user+sys 21.24 / 21.60 / 19.90 s), `-p 2` 109.2 / 144.9 /
  111.4 MB. The remaining ~2.4 MB is the slot array (8 B x 300k). The
  round-17 speedup is kept (`bench.sh`, `--swipe` `qt.faa`, real s,
  245d7dd / 0c1d132 / now): d3 `-p 1` 11.68 / 3.65 / 3.63, `-p 2` 5.90 /
  2.27 / 2.25; d2 `-p 1` 9.04 / 3.36 / 3.33, `-p 2` 4.59 / 2.19 / 2.17.
  Outputs byte-identical. Tests: `shared_counter_streams_match_single_refilling_call`
  (now through `emit`), `precomputed_full_matrix_dispatch_matches_direct_dispatch`
  (slot array longer than the target list) and
  `stream_result_packing_round_trips`.
- **D18-1 (Medium, upstream bug): single-block runs dropped the unaligned
  records of queries without any seed hit** (`--unal 1`, and the default
  of `-f 0/5/101/102/103`); blocked runs print them. See UPSTREAM_BUGS.md.
  The single-block writers now print them under the blocked join's
  condition (`report_unaligned != 0` and not DAA,
  `native_double_indexed::report_unseeded_queries`):
  - captured blocks (blastx, `-F`, prepared queries): `finish_query` no
    longer skips `seeded == false` queries;
  - the direct protein stream: with `BlastpConfig::stream_unseeded_queries`
    (internal, set only for `stream_direct`), `search_block`'s emit streams
    every query without a hit batch output, in query order (before the next
    emitted query, for `Skip`s, and after `align_queries` for the tail),
    and the consumer writes them with no matches.
  Aligned records, `--unal 0`, `-f 6` default, DAA (and `view`), `--un/--al`
  and blocked runs are unchanged.
  Verified (`unal.sh`, single-block `-p 1/2` vs `-b 0.00002 -c 1`, ignoring
  the SAM `@PG` line): the repro set (`unal2`) and the full 687-query /
  400-read set (`-b 0.0002 -c 1`) are equal in all 58 cases: blastp, blastx
  and blastx `-F 15` x `-f 0/5/6/101/103` x `--unal 0/1`, the format
  defaults, `-f 102` (taxonomy db) with `--unal 0/1`, `-f 6` with
  `full_qseq`/`qseq_translated`, `--swipe`, `--un`, and DAA (`view`
  output equal). Full set `-f 6 --unal 1 -k 1` 687 rows, `-f 102` 687
  lines (659 before). Spot checks against upstream blocked runs (`-b
  0.0000001 -c 1`): the `search_output` bins and compact fixtures (blastp
  and blastx, `-f 0/xml/paf`, cbs 0/1) are byte-identical to the new
  single-block output.
- **Fixtures:** 209 upstream single-block snapshots under `tests/data/`
  (archive_titles 6, output_options 60 incl. gzip `.wire` and their
  `.decoded` copies, sam_search 34, search_blocks 2, search_output 25 incl.
  `small-evalue.xml`, tabular_context 2, taxon_search 80) gained the
  unaligned records of their no-seed-hit queries. They were regenerated
  mechanically (`work/fix28/instr.py`, `upd2.py`, `gz.py`: the comparison
  sites were temporarily instrumented to dump actual/expected and the
  fixture paths read): each differing output was checked to be the old
  fixture plus inserted lines only (gzip files decompressed first), and only
  those insertions were applied; no text fixture lost a line. Upstream's own blocked output gives the same
  records (spot checks above); the `weak.*.b0.0000001` taxon fixtures are
  single-block too (that `-b` still loads one reference block).

### Decisions (revisitable)
- **D18-1 field errors:** upstream's unaligned record rejects some fields
  ("Invalid output field: hspnum", `print_query_intro`). A single-block
  `--unal 1` run with such a field and a query without seed hits now exits
  1 with that error, like upstream's blocked run (`hn.sh`: upstream and
  port, blocked: error; port single-block: error, was 5095 rows). Before,
  only a query whose hits all failed extension triggered it in
  single-block runs. **Reversed in round 19 (R19-RV-1):** the port now
  prints `-1` for these fields in unaligned records (see Round 19).

### Verification
- `ident.sh`, current binary vs the 0c1d132 binary, 120 cases at `-p 1/2`:
  `--swipe` (cbs 0/1, `-k 5 --max-hsps 0`, long targets, gap penalties,
  BLOSUM45, the 300k-target db with and without `--unal 1`), all six
  sensitivities (plain, `--max-hsps 0`, cbs 0, the 687-query set), blastx
  `--swipe`, `--fast/--sensitive/--very/--ultra-sensitive` with and
  without `-F 15`, `-F 1`, the 400 reads with `-f 0/6/101/100` and `--unal
  1`, blastp `-f 0/5/6/101/102/100`, `--un/--al`, blocked, `--taxon-k`.
  100 identical; the 20 differing outputs are only the D18-1 additions
  (inserted unaligned records, plus the SAM `@PG` path) and the
  `hspnum` error above. DAA files are byte-identical.
- `tests/native_round18_cli.rs` (fixtures `tests/data/round18/`): blastp
  and blastx (with and without `-F 15`) single-block at `-p 1/2` equal
  blocked output in 8 formats, with no-hit queries first, in the middle and
  last; DAA holds no records for them.

## Round 19 (2026-12-28)

Findings in `findings19/round18-review.md` (R19-RV-1),
`findings19/longreads-culling.md` (LC-1) and `findings19/io-streams.md`
(IO-1..IO-8). Scripts in `work/fix29` (`io.sh`, `perf.sh`, `up.sh`,
`ident.sh`).

### Round 19
- **R19-RV-1 (Medium, upstream bug): `--unal 1` with `hspnum`,
  `corrected_bitscore`, `normalized_bitscore` or `normalized_nident`
  failed with "Invalid output field"** for every run with a query without
  hits (single-block since D18-1, blocked before). Upstream has no
  `query_intro` callback for these fields. The unaligned record now prints
  `-1` for them (`write_tabular_query_intro_for_type_bytes`), the value of
  every other numeric field there (`evalue`, `bitscore`, `approx_pident`,
  ...); `0` was not used for `hspnum` because no other numeric field uses
  it. Single-block and blocked output agree; aligned rows are unchanged.
  Reverses the round-18 "D18-1 field errors" decision. `reserved1`/
  `reserved2` (DP_STAT-only) still error. The old
  `tests/data/tabular_context/unaligned-error*` fixtures (upstream's error
  run, empty outputs) are no longer read by any test.
- **LC-1 (Medium, performance): `IntervalPartition::segments_from`
  collected every partition key and segment on each coverage query**, so
  range culling was quadratic in the partition size. It is now a lazy
  iterator from the node at or before `p` (`range(..=p).next_back()`, else
  the first node) over `range(start..)` with the successor key as the end,
  as upstream `interval_partition.h` walks its map; callers stop at
  `k.end`. Visited segments and arithmetic are unchanged
  (`test_lazy_segments_match_full_walk_on_random_partitions` compares it
  with the old walk on random partitions). `perf.sh` (frag3 repro, 30000
  fragments, `-p 1`, user s, before / after / upstream per the audit):
  `-F 15 --range-culling -k 1000` 6.46 / 2.25 / 2.39; `-k 0 --max-hsps 0`
  4.73 / 1.94 / 2.25; `--top 50 --max-hsps 0` 5.46 / 2.02 / 2.06;
  `--long-reads` 3.06 / 1.41 / 1.21. Outputs byte-identical.
- **IO-1 (High, upstream bug): a FASTA database given as a FIFO hung and
  `-d /dev/stdin` was "empty".** `detect_type` and
  `detect_type_source_with_buffer` no longer probe stream inputs
  (`cluster_database::is_stream_input`: FIFO, character device, socket,
  `-`, `/dev/stdin`, `/dev/fd/N`, `/proc/self/fd/N`) for the `.dmnd` magic
  and classify them as FASTA; the existing stream copy then reads them
  once. A `.dmnd` cannot be read from a stream anyway (the reader seeks).
- **IO-2 (High, upstream bug): realign/recluster/reassign hung on a FIFO
  `--clusters` and rejected `--clusters -`.** `open_cluster_lines` skips
  the line-count pass for stream inputs (the count only sizes a
  reservation). `-` reads standard input, as for upstream's other
  `InputFile` inputs (`-q -`, `-d -`, `--in -`).
- **IO-3 (Medium, port regression): with stdout closed (`>&-`) results
  went to the `/dev/null` descriptor Rust's runtime substitutes, rc 0.**
  The executable's existing load-time initializer (`source_signals.rs`,
  `__mod_init_func` / `.init_array`, which already captures SIGPIPE before
  the runtime changes it) now also records whether FD 1 was closed
  (`fcntl(1, F_GETFD) < 0`). Initializers run before `std`'s
  `sanitize_standard_fds`, so this is exact, not a heuristic: no
  `/dev/null` access-mode guess is made, and an explicit `>/dev/null` or
  `1<>/dev/null` stdout (e.g. systemd `StandardOutput=null`) still works.
  The stdout `FileSink` then fails with "Error opening file : Bad file
  descriptor" (rc 1), where upstream fails with "Error opening file :
  Invalid argument" (its `fdopen(1)` meets a reused read-only descriptor);
  the port reports the actual cause. `-o` runs with stdout closed are
  unaffected, as upstream. Only process stdout output through `FileSink`
  fails (upstream's `cout` writes fail silently too). Closed FD 0/2 are not
  detected: a closed stdin read as `-` gives "Input file seems to be
  empty" (an error in both programs) and a closed stderr only loses
  messages. Library callers are unaffected (the initializer is in the
  binary only).
- **IO-4 (Medium, upstream bug): FASTQ files with blank lines between or
  after records were rejected.** All FASTQ readers skip lines that are
  empty after CR trimming at a record boundary, as FASTA readers do:
  `SourceRecordReader::read` (record offsets start at the `@`),
  `for_each_source_fastq` (prepared/ranged readers;
  `parse_sequence_record_bytes` detects the format past the leading blank
  lines a ranged FASTQ record may hold), the line-based
  `for_each_fasta_with_encoding_buffered` and `FastqTokenizer::read_record`.
  Query, makedb, FASTA-format database and cluster input agree. Blank lines
  inside a record are still errors.
- **UPSTREAM_BUGS.md:** R19-RV-1, IO-1, IO-2, IO-4 and the upstream-only
  IO-5 (`-d -` from a pipe: 0 alignments), IO-6 (`-q - -d -`: SIGABRT),
  IO-7 (cluster/linclust SIGABRT on empty headers) added; IO-8 (deepclust
  FIFO / gzip FIFO hangs) merged into R6-4. All re-verified with the
  upstream arm64 binary (`up.sh`).

### Verification
- `ident.sh`, new binary vs the c01245f binary, 114 cases at `-p 1/2`:
  blastp (`--swipe`, sensitivities, FASTA db, `-f 0/5/6/101/102/100`,
  `--unal 1`, blocked), blastx (with `-F 15`, `--swipe`, `-f 0/6/100`),
  `--long-reads` and `-F 15 --range-culling` (`-k 1000`, `--top`,
  `--range-cover`, `--max-hsps 0 -k 0`, blocked, `--culling-overlap`) on
  lr1/lr2/lr3/rep/big/par2 and FASTQ (plain and gzip) reads, cluster,
  linclust, deepclust. All identical (DAA files byte-identical) except the
  intended R19-RV-1 change (`--unal 1` with `hspnum`/`corrected_bitscore`
  in the field list: 5123 rows, was rc 1) and the SAM `@PG` binary path.
- `io.sh`: FIFO and `/dev/stdin` databases (blastp, blastx), FIFO and `-`
  `--clusters` (realign, recluster, reassign) equal the file runs; `>&-`
  rc 1 with the error, `-o` with `>&-`, `>/dev/null`, `1<>/dev/null` and a
  pipe rc 0; the audit's blank-line FASTQ files work as query, makedb
  input, FASTA-format db and cluster input.
- Tests: `tests/native_round19_cli.rs` (one per finding, FIFO/stdin tests
  with a hang deadline), `native_tabular_context` (the four fields in
  blocked and single-block runs), unit tests in `format.rs`,
  `blast_tab_format.rs`, `interval.rs`, `fasta.rs`, `fasta_file.rs`,
  `string.rs`.

## Round 20 (2026-12-28)

Findings in `findings20/round19-review.md` (R20-RV-1),
`findings20/index-modes.md` (IM-1, IM-2) and `findings20/option-fuzz.md`
(OF-1..OF-3). Scripts in `work/fix30` (`of1.sh`, `of1t.sh`, `im1.sh`,
`rv1/t1.sh`, `ident.sh`).

### Round 20
- **R20-RV-1 (Medium, port regression): a .dmnd given as `/dev/stdin`,
  `/dev/fd/N` or `/proc/self/fd/N` naming a regular file was classified as
  FASTA** (round 19 IO-1 skipped the magic probe for these names). The
  detectors (`detect_type`, `detect_type_source_with_buffer`) now treat the
  descriptor aliases separately (`cluster_database::is_descriptor_alias`):
  the probe runs only when `metadata` (which follows the `/dev/fd` and
  `/proc` links) says regular file, and it reads the magic with a
  positional read (`descriptor_alias_is_dmnd`, `read_at(.., 0)`), so an
  offset shared with the inherited descriptor (macOS dups on open) is not
  moved. Linux finds the .dmnd as before round 19 and as upstream; macOS
  now finds it too (upstream and the round-18 port fail there with
  "Unexpected end of input" / a FASTA error, because their sequential
  probe consumed the shared offset). A pipe, FIFO or device behind an
  alias is still never probed (IO-1 unchanged). `is_stream_input` keeps
  the alias rule for FASTA consumers (copy first): on macOS reopening a
  regular-file alias shares the offset, so multi-pass readers need the
  copy; on Linux the copy is only redundant work.
- **IM-1 (Medium, port bug): `--target-indexed` looked for
  `<db>.seed_idx` when a FASTA `<db>` sits next to `<db>.dmnd`**, while
  makeidx writes and the loader opens `<db>.dmnd`. The index path is now
  `source_dmnd_candidate(db) + ".seed_idx"` (upstream
  `db_file.file_name() + ".seed_idx"` with `auto_append_extension_if_exists`):
  `<db>.dmnd.seed_idx` whenever `<db>.dmnd` exists and `<db>` does not end
  in `.dmnd`, else the path as given (FASTA databases keep
  `<fasta>.seed_idx`). Output equals upstream (632 rows, `im1.sh`).
- **OF-1 (High, port handling of upstream UB): blastx lost every hit of
  translated queries of 61-85 letters when `ungapped_evalue_short` is 0**
  (fast-mode traits with `--ungapped-evalue`, explicit
  `--ungapped-evalue-short 0`, the `--iterate` FAST round). Upstream's
  `(int)ceil(+inf)` is UB but yields a negative cutoff on arm64 (-1) and
  x86 (INT_MIN) alike, accepting every hit; the port's saturating cast gave
  i32::MAX. Intent: an e-value of 0 means "no ungapped filter" for
  `ungapped_evalue` (`stage2.h:46`), and the fast traits pair ug_ev 0 with
  ug_ev_s 0, so no short-query filter is intended as well; the observed
  upstream result agrees. `CutoffTable::new` maps +inf to -1 (the arm64
  value; the cutoff is non-zero, so the ungapped scores are still computed
  and stored, as upstream). NaN (negative e-value) stays 0 as in both
  upstream builds; -inf (`--ungapped-evalue-short inf`) keeps the
  saturating i32::MIN (x86 value; arm64 gives 0, both accept non-negative
  scores in the comparison). `of1.sh`: `--fast`/`--faster`/`--shapes-6x10`/
  `--shapes-30x10`/`--linclust-20` with `--ungapped-evalue`,
  `--ungapped-evalue-short 0` (default and `--sensitive`), `--iterate`
  (`-p 1`, `--fast` also `-p 2`): byte-identical to upstream arm64 and x86 (35, 25, 57, 70, 54,
  50, 101, 36 rows).
- **OF-2 (Medium, upstream bug, documented only):** `-g` approx_pident
  without a traceback field. The port keeps recomputing (self-consistent,
  equals upstream whenever a traceback field is present); the round-3 note
  is corrected.
- **OF-3 (High, upstream-only crash) and IM-2 (Medium, upstream-only
  memory growth):** documented in UPSTREAM_BUGS.md; the port is
  unaffected (IM-2 leak site in upstream not proven).

### Verification
- `ident.sh`, new binary vs the e9e464a binary, 120 cases at `-p 1/2`
  (exit code and output; DAA compared as files):
  blastp (sensitivities incl. `--fast`/`--faster`, `-f 0/5/6/100`,
  `--unal 1`, blocked, `-g 5`, `--iterate`, `--swipe`, FASTA db), blastx
  (`--fast`/`--faster`/`--sensitive`, `-F 15`, `--iterate`, `--long-reads`,
  `--unal 1`, DAA), `--target-indexed` (blastp and blastx with a
  `.dmnd`-only database), FASTA databases through `/dev/stdin`, `-` and
  FIFOs, a .dmnd through a FIFO (error in both), `view -f 0/5/6/100/101`,
  cluster, linclust, deepclust, cluster `-d /dev/stdin`. All identical
  except the intended changes: OF-1 cases (35/30 and 50/44 rows, equal to
  upstream), `--target-indexed` with a FASTA sibling (632 rows, was rc 1),
  `-d /dev/stdin < db.dmnd` and `dbinfo -d /dev/stdin < db.dmnd` (now
  work), and the SAM `@PG` binary path.
- Tests: `tests/native_round20_cli.rs` (one per finding), unit tests in
  `score_matrix.rs` (`test_cutoff_tables`) and `cluster_database.rs`
  (`stream_input_classifier`).

## Round 21 (2026-12-28)

Findings in `findings21/option-fuzz2.md` (OF2-1..OF2-4) and
`findings21/x86-parity2.md`. Scripts in `work/fix31` (`m1.sh`, `t3b.sh`,
`t4.sh`, `t7.sh`, `tst/tan.sh`, `perf/one.sh`, `bd/bd.sh`).

### Round 21
- **OF2-1 (High): realign/recluster/reassign on a .dmnd kept the 0x80 SEG
  soft-mask bit** that `makedb` stores, so the statistics kernel never
  counted masked residues as identities (`s3.dmnd`: 1003/91/91.7 instead of
  1017/77/93.0). `cluster_database::Source::read`/`read_owned`,
  `cluster_cmd::visit_input_records_owned` and the random-seqs loader in
  `extra.rs` now call `masking::remove_bit_mask` after reading a .dmnd
  record, as upstream `sequence_file.cpp:266-267` does on every DMND load.
  The other .dmnd readers already stripped it (blastp/blastx via the block
  loader) or keep it as upstream does: the external cluster reader
  (`cluster/external/reader.rs`, upstream `read_seq` keeps the bit as well,
  and its FASTA sub-databases drop it). realign on `.dmnd` now equals realign
  on `.faa` and upstream (`m1.sh`). recluster/reassign still differ from
  upstream for the known `Block::ids` reason (upstream output empty).
- **OF2-2: realign row order with 32-bit traceback targets.** Upstream bins
  2/5 run `swipe_threads<int32_t>`, whose `ScoreTraits<int32_t>::CHANNELS`
  is 1: targets are aligned one at a time, in input order, and the task
  ranges advance by one target. `full_matrix_output_order` now uses one
  lane for score bin 2 and `swipe_threads_with_config` cuts bin-2 task
  ranges per target. The port's wider 32-bit kernels and the `PARALLEL`
  fetch width are unchanged (performance; they do not change the order).
- **OF2-3: soft tantan (`--tantan-minMaskProb 0.01`) results depended on
  `-c` differently from upstream.** Root cause in the port: the compact
  (blastp) path extended the `SEED_MASK` bits left of every soft-masked span
  by the longest shape's length from the first shape on. Upstream
  `enum_seeds` calls `remove_soft_masking(l, mask_seeds)` with `l` = the
  length of the shapes of that enumeration call, i.e. the current shape
  (stage 0 enumerates `sid..sid+1`), and the bits accumulate over shapes.
  The port now adds the bits shape by shape (`seed_mask_template_len`); the
  translated path passes `shape.length` instead of the maximum. The
  repro (`tests/data/round21/tanq.faa`/`tant.faa`) and the `ql`/`tl` case
  now match upstream for `-c 1/2/4`, `--shapes 2` and `--sensitive`.
  - The remaining chunk dependence is upstream's: the left-most filter does
    not know about target soft masking (see "Design limitation" below). Decision:
    match upstream, not make the port chunk-independent. `-c 4` is the
    default, so a mask-aware filter would change ordinary blastp (motif
    soft masking) and cluster (tantan) results on valid input; the port's
    earlier chunk independence on this repro was a side effect of the wrong
    extension length, not a filter fix.
  - Design limitation of upstream, shared by the port (moved here from
    UPSTREAM_BUGS.md, "The left-most seed filter ignores target soft
    masking"; not listed there as a bug): `search/left_most.h`
    (`left_most_filter`, `verify_hits`). A hit is dropped when another seed
    of the current or an earlier shape matches in the ungapped window further
    left (or, with more than one index chunk, further right in a seed
    partition of an earlier chunk). The query side is checked against the
    `SEED_MASK` bits (`~seed_mask(q)`), but the target side is not: when
    target soft masking (motif, tantan) hid that seed from enumeration, the
    seed pair the filter relies on was never searched, and the hit is lost.
    Whether the competing seed lies left (any chunking) or right (chunked
    only) of the current one depends on `-c`/`--index-chunks`, so the results
    depend on the chunk count. Reproduction (verified on upstream arm64,
    `tests/data/round21/tanq.faa`, `tant.faa`; `work/fix31/t3b.sh`): `blastp
    -q tanq.faa -d tant.faa --masking none --soft-masking tantan
    --tantan-minMaskProb 0.01 -k 0 -p 1` finds `f5_m2 f5_m0 180` with `-c 1`
    and nothing with `-c 2`/`-c 4` (also with `--sensitive`); with `-c 4` the
    competing seed starts at target position 18, inside the target's
    tantan-masked span.
  - blastx `--tantan-minMaskProb 0.01` on `reads2.fna`: one residue of
    read16 masked differently from upstream arm64; the port equals upstream
    x86 byte for byte at `-c 1` and `-c 4` (arm64 floating-point
    contraction in tantan). Not changed.
- **OF2-4: cluster/deepclust representative differs from upstream arm64.**
  Cause: upstream's NEON ungapped kernel scores `SEED_MASK`-flagged target
  letters 0 in self-searches (UPSTREAM_BUGS.md DIAMOND-B092). The port equals
  upstream x86 on the repro (`f2.faa`), on the round-17 B/J/Z set (240
  clusters, byte-identical for three step settings) and on `db2a.faa` with
  `--tantan-minMaskProb 0.01`. Decision: keep the port (x86 upstream
  behaviour, arch-independent); no code change. Pinned by
  `self_cluster_ungapped_filter_masks_target_letters`.
- **`blastp --iterate -k 5` one-row difference (run23 #653):** upstream
  prints `ACC013.1` (and `ACC033.1` in another run) with the sequence of
  `ACC037.1`, which is the subject the port reports and the only one that
  aligns (`--more-sensitive` alone, upstream and port: `ACC037.1`). This is
  the documented `--iterate` wrong-subject bug; no change.
- **`blastp -f 104 --iterate`:** upstream "Sequence set index out of
  bounds" verified and added to UPSTREAM_BUGS.md (DIAMOND-B151); the port writes the JSON.
- **e2 `--ultra-sensitive --max-hsps 0` at `-p 2`:** not a parallelism
  gap. Upstream's user time is twice its real time, but its wall clock per
  query equals the port's on arm64 (q12_0 36.2 vs 37.5 s, qmid 5.4 vs 6.2
  s; all other queries 54.7 vs 56.4 s), i.e. the second thread mostly
  waits; on x86 (Rosetta) qmid is 10.2 vs 9.8 s. Each of these runs is one
  query against few long targets, which neither program splits. The
  remaining x86 difference comes from q12_0, where the port computes the
  extra valid HSPs upstream's `alt_hsp` bug drops (81 vs 63 rows). No
  change.

### Verification
- `bd/bd.sh` (37 cases x `-p 1/2`: blastp all sensitivities, `-c 1`,
  `--swipe`, `--ext full`, `--max-hsps 0`, soft tantan, `--iterate`; blastx
  default/sensitive/more-sensitive/`-F 15`; cluster/deepclust/linclust incl.
  cluster steps and `.dmnd` input; realign `.faa`/`.dmnd`; recluster;
  reassign) against the round-20 binary: only `realign` on `db2.dmnd`
  (OF2-1, identities of 3 rows) and `realign ... positive score nident` on
  `db2.faa` (OF2-2, row order only, sorted equal) differ.
- Tests: `tests/native_round21_cli.rs` (one per finding) with fixtures in
  `tests/data/round21`.

## Round 22 (2026-12-28)

Findings in `findings22/cluster-fuzz.md` (CF-1..CF-3) and
`findings22/blastx-fuzz.md` (BXF-1). Scripts in `work/fix32`
(`buildinst*.sh` and `buildmask.sh`, instrumented upstream objects relinked
against the upstream build; `broad.sh` and `fzre.py` for verification).

### Round 22
- **CF-1 (High): `--lin-stage1` extended the other copy of a repeated seed.**
  Root cause: the `--faster` sketch (`SketchIterator`, sketch size 21)
  sorts kmers by hash with `std::sort`. Equal kmers have equal hashes, so
  their order is libc++'s tie order, and `stage1_query_lin` extends only
  `q[0]` of a seed bucket. An instrumented upstream showed the bucket as
  `[pos 96, pos 31]` (enumeration order 352, 287). The port replayed
  libstdc++'s introsort there and got `[31, 96]`, so it reported the
  first copy (107 bits, q10-70) where upstream reports the second (86.3,
  q88-135). That changed `cluster/linclust --linclust-banded-ext`
  membership. Fix: `cpp_sort_sketch_kmers` now uses
  `util::algo::libcxx_sort`, which is the round-10 policy ("libc++ tie order
  is replayed": the reference binaries on arm64 and x86 are both libc++).
  The bottom-N fast path now applies only when the retained kmers have
  distinct hashes. Otherwise the exact full sort decides, because retained
  ties are ordered too, not only ties at the cutoff. Not an upstream bug:
  the order of equivalent elements is unspecified.
  Pinned by `lin_stage1_sketch_tie_order_picks_upstream_repeat_copy`
  (blastp and cluster at `-p 1/2`) and the libc++ permutation unit tests in
  `basic::seed_iterator`, whose expected values were printed by Apple
  clang/libc++.
  Remaining libstdc++ replays (`source_sort`: global ranking
  `SeedHit::cmp`/`Hit::cmp_oid_score`, MCL source order) were not part of
  this finding and are unchanged.
- **CF-2 (Medium): clustering `--masking seg` keeps its hard mask in the
  port.** The cause is verified upstream-side, but it is not the suspected
  OF-3 read: SEG sees clean letters. The soft-mask table built by the
  query histogram before "Masking reference" restores pre-SEG letters into
  tantan spans of the shared self-search block. The port keeps the SEG mask,
  as both programs do outside self-searches. This is a deliberate
  divergence, documented in UPSTREAM_BUGS.md (round 22) and pinned by
  `cluster_masking_seg_keeps_hard_mask_in_self_search`.
- **CF-3 / BXF-1 (documentation): OF-3 corrected.** The flagged letters
  that SEG reads come from `Search::mask_seeds` (the low-complexity seed
  cut) of the previous index chunk or shape. SEG reruns on every enumeration
  while the block's soft-mask table is blank, so motif masking is not
  needed. Verified: `--sensitive --motif-masking 0` blastp and cluster
  (SIGBUS 3/3 arm64, SIGSEGV x86), blastx `--mid-sensitive --motif-masking
  0` (SIGBUS 8/8), and the hang variant (rc 124 in 3/8 runs). An
  instrumented upstream counts flagged letters at SEG entry from index
  chunk 2 on, at every sensitivity. The port is unaffected. No code change.

### Verification
- `broad.sh`: 2460 runs (80 cluster-fuzz sets x blastp
  faster/fast/default/`--lin-stage1` x2/`--linsearch`/`--lin-combo`/
  `--sketch-size 20`, cluster default/`faster_lin`/`faster_lin
  --linclust-banded-ext`/`faster_lin fast`, linclust with and without
  banded ext, deepclust, plus blastx default/faster/sensitive on 10 fuzz
  queries; `-p 1` and `-p 2`). The new binary was compared with the round-21
  binary. 44 runs differ (28 `--lin-stage1`, 6 `--sketch-size 20`, 4
  `--faster`, 6 `faster_lin --linclust-banded-ext`), and all 44 are
  byte-identical to upstream arm64.
- `fzre.py`: all 653 cluster-fuzz cases (runs 1-3) where both programs
  exit 0. Only `run2/c0366` (CF-1) changed, and it now equals upstream. The
  31 cases that still differ are the triaged classes (ARM-ONLY OF2-4,
  PAM250, reassign, CF-2).

## Round 23 (2026-12-28)

Findings in `findings23/tie-order.md` (TO-1..TO-3) and
`findings23/daa-fuzz.md` (DF-1, DF-2). Scripts in `work/fix33` (`diff.sh`
for the ref/new byte diff, `gr.sh` for the TO-1 tie case, `df2.sh` for the
upstream DF-1/DF-2 checks).

### Round 23
- **Owner policy (new): unportable C++ library behavior is not
  recreated.** "If original language libs have unportable behavior, we
  should not go out on a limb to recreate it. Favour idiomatic Rust." Where
  upstream's result depends on unspecified standard-library behavior (the
  `std::sort` order of equivalent elements, `unordered_set` iteration
  order), the port uses deterministic, idiomatic Rust (stable sorts with
  upstream's comparator, sorted or insertion order). It does not emulate
  libstdc++ or libc++. Differences from upstream in such tie cases are
  accepted, not bugs on either side. This replaces the round-10/22
  "libc++ tie order is replayed" rule for the sites below. The existing
  `util::algo::libcxx_sort` users (chaining, `seed_iterator` sketch kmers)
  were handled in a separate pass ("Round 23 policy: no C++ library
  emulation" below).
- **TO-1 (accepted difference): global ranking `target_score` tie order.**
  Upstream `global_ranking/table.cpp:98` calls `std::sort` with
  `SeedHit::operator<` (diag, j). In blastx, seed hits of different frames
  can share (diag, j). Only the first of them is extended, so the tie order
  picks the frame (and context) of the ranking-table entry, and with `-g N`
  it can pick which targets survive. The port used a libstdc++ replay
  (`util::algo::source_sort`). It now uses a stable `sort_by(SeedHit::cmp)`:
  ties keep the `load_hits` order (subject position, query context, query
  offset), so the lowest frame comes first. Upstream (libc++) picks
  something else, and neither order is more correct. On
  `work/tie-order/gr1` (`blastx --masking 0 --seed-cut -1
  --comp-based-stats 0 -p 1`) all three binaries differ. With `-g 10`, the
  new port reports frame 1 for all 4 targets (t3 50.4, t2 48.9, t1 47.0, t0
  46.2), upstream reports frames 2/2/2/1 (t3 55.5, t2 53.1, t0 47.0, t1
  47.0), and the previous port reported 2/3/3/3. With `-g 1`, the new port
  and upstream both keep t3, but in different frames (port 50.4, upstream
  55.5); the previous port kept t2. Without `-g`, and on blastp (a single
  context, where tied hits are identical), the output does not change.
  Pinned by `test_target_score_cross_frame_tie_keeps_input_order`.
- **TO-2 (accepted difference): global ranking `merge_hits` tie order.**
  Upstream `table.cpp:136-138` sorts with `Hit::CmpOidScore` and keeps the
  first entry of each oid (`unique_copy`). Equal (oid, score) entries with
  different contexts are again resolved by library tie order. The port
  now uses a stable `sort_by(Hit::cmp_oid_score)`, which keeps the
  current shape's new hit ahead of the table entry.
- **TO-3 (accepted difference): MCL component member order and
  equal-size component order.** Upstream `get_indices()` copies each
  component out of an `unordered_set<int64_t>`, and `MCL::run` sorts the
  components by size with `std::sort` (`contrib/mcl/mcl.cpp:368-377`).
  The port modelled the GNU libstdc++ hashtable and introsort. It now
  lists members in ascending vertex order and keeps equal-size components
  in first-member order (stable sort by size, descending). The checkpoint
  block header (first member) follows the same order. This could not be
  compared with upstream: the reference binary is built without
  `WITH_MCL`. `util::algo::source_sort` has no callers left and is
  removed.
- **DF-1 (Medium, fixed): SAM `ZI:i:` divided by zero.** A DAA record with
  an empty transcript (length 0) panicked in `view -f 101`
  (`src/output/sam.rs`). It now prints 0, as upstream arm64 does; upstream
  x86_64 raises SIGFPE (UPSTREAM_BUGS.md, round 23). A sweep of the output
  code found no other unguarded integer division (the `-f 0` percentages
  were already guarded). Pinned by
  `test_print_match_context_empty_transcript_zi_is_zero`. Verified on
  `work/daa-fuzz/repro/empty_tx.daa`: apart from the `@PG` command line,
  the output is byte-identical to upstream arm64.
- **DF-2 (documentation only):** the OD-3 entry in UPSTREAM_BUGS.md now
  also covers upstream `--iterate -f 100` exiting 0 with wrong DAA
  scores/coordinates, and SIGSEGV with `--taxon-k`. Re-verified with
  `work/fix33/df2.sh`. The port's `view` equals its tabular output.

### Verification
- `work/fix33/diff.sh`: the round-22 binary and the new binary give
  byte-identical output in all 38 runs: blastp default/`--sensitive`/
  `-g 10`/`-g 3 --very-sensitive`/`-k 3 --ext full`/`--iterate` on 689
  proteins; blastx default/`-g 10`/`-g 2 --sensitive`/`-g 20
  --more-sensitive`/`-g 5 --comp-based-stats 0 --masking 0`/`-F 15`/
  `--iterate` on 132 reads; cluster (default and `--approx-id 40
  --member-cover 50`), linclust (default and `--approx-id 50`), deepclust
  and realign. Each at `-p 1` and `-p 2`. Only the constructed
  cross-frame tie case (TO-1, `gr.sh`) differs.

### Round 23 policy: no C++ library emulation
The owner policy above now covers every site. Nothing in the port replays
libc++/libstdc++ sort, heap or hashtable behavior any more.
`util::algo::libcxx_sort` has no callers and is removed. Scripts are in
`work/fix34` (`diff.sh`, `diff_mb.sh`, `perf.sh`).
- **Chaining (`chaining/backtrace.rs`, `chaining/greedy_align.rs`).**
  `top_nodes` (`cmp_rel_score`), the two `cmp_score` node sorts in
  `Aligner::run_with_config` and `DiagGraph::sort` (`cmp_subject`) were
  libc++ introsort replays (round 10 R10-RR-1). They are now stable
  `sort_by_key` with upstream's key (descending `rel_score`, descending
  `score`, `(j, i)`), so ties keep node order. *Known difference:* the
  perfect tandem repeat rq3/rt3 reports another equal-score copy (17884, q
  1-3000): s 6001-9000 by default (upstream 6701-9700) and 5901-8900 with
  `--ultra-sensitive` (upstream 6601-9600). `--ext full` is unchanged (s
  1-3000). Pinned by `tandem_repeat_reports_a_full_copy_deterministically`
  (`-p 1` and `-p 2`).
- **Sketch kmers (`basic/seed_iterator.rs`).** `cpp_sort_sketch_kmers`
  (libc++ replay, round 22 CF-1) and its bottom-N fast path are replaced
  by `select_bottom_kmers`: `select_nth_unstable_by_key` plus
  `sort_unstable_by_key` on `(hash, pos)`. That key is a total order equal to
  a stable sort by hash, because positions are unique and ascending, so ties
  keep sequence order. The unused hash-only `Ord` for `SketchKmer`, which
  disagreed with its `Eq`, is removed. *Known difference:* round 22 CF-1
  differs from upstream again. `--lin-stage1` extends the first copy of a
  repeated seed (cf1: q10-70, 107 bits; upstream q88-135, 86.3 bits), and
  `cluster --cluster-steps faster_lin --linclust-banded-ext` on
  `cf1_pair.faa` now clusters f1_m25 into f1_m18. Pinned by
  `lin_stage1_sketch_tie_order_keeps_sequence_order`. Unit tests now check
  the selection against a stable sort plus truncation (all-tied, retained
  ties, ties at the cutoff, distinct hashes, n = 0 and n >= len). They no
  longer check libc++ permutations.
- **Cluster output merge (`cluster/context_stream.rs`).** The
  realign/recluster/reassign multi-block merge ported libc++'s
  `priority_queue` `__sift_up`/`__floyd_sift_down` (an earlier round's
  decision, "realign/recluster/reassign multi-block merge"). It is now a
  `BinaryHeap` of `Reverse((query_oid, file index))`: rows with equal
  `query_oid` come out in block (file) order, and each file keeps its own
  order. *Known difference:* with several member blocks (`-M 1K`/`16K`/`40K`
  on 689 proteins), rows of one centroid can be in a different order than
  upstream. The set of rows is identical (checked by sorting both
  outputs), and `-p 1` equals `-p 2`. The `tests/data/realign` fixtures
  (`-M 1K`/`16K`) still match.
- **BLAST-db taxids (`data/blastdb/blastdb.rs`).** The code already used
  insertion order per OID. Only the comments and test name, which cited
  libc++ `unordered_multimap`, changed. No behavior change.
- **Left in place (not library tie or iteration behavior):** the
  `KmerHasher` identity hash in `masking/motifs.rs` (membership only, never
  iterated). The masking `Mt19937_64` (the engine is specified) and its
  `x / 2^64` uniform draw (the straightforward formula). Hardware
  concurrency in `util/system`. The Eigen packet arithmetic in
  `mcl/eigen_hessenberg.rs` (eigensolver reductions; out of scope of the
  pass below).
- **MCL dense numerics (`mcl/eigen_complex.rs`, `mcl/source_eigen.rs`).**
  This was left open above and is now done. The module modelled GCC's
  `__divsc3` complex division (f64 intermediates), libstdc++'s
  `complex<float>` pow overload, glibc's `clogf` reduction, Eigen's SSE
  complex packet quotient, the packet/scalar split of Eigen's GEBP
  products (by row parity and memory alignment), and Eigen's
  cache-blocked depth split, with the L1 size read through CPUID. That
  last one made the results depend on the host CPU. It is now about 145
  lines of plain f32 code (plus unit tests). Products are sequential left-to-right sums over k, with
  no blocking. nalgebra's `*` is not used, because its f32 GEMM picks SIMD
  kernels at run time. Complex `/` is num-complex's textbook quotient.
  `complex_pow` is the polar form `|z|^r e^(i r arg z)` (`hypot`, `atan2`,
  `powf`, `cos`, `sin`). Eigenvector normalisation divides by the real
  norm. The LU is unblocked with partial pivoting, choosing the first row
  of largest modulus. The determinant is the product of the pivots, and
  the inverse comes from forward and back substitution. DIAMOND's own
  algorithm is unchanged. That covers `get_exp` (integer power by repeated
  product; fractional power as `V * real(D^r) * V^-1` behind the
  `0.5*|det V| > eps` gate), inflation, sparse expansion and the real
  Schur eigensolver. *Effect:* the dense expansion now differs from the
  GCC/glibc-captured fixture (`tests/data/mcl_numeric`) in the last bits.
  13 of 54 cases have differing cells: 455 cells in total, at most
  1.8e-6 relative, most of them in the 17x17 fractional case. Builder,
  gamma, sparse and Markov fixture cases are unchanged. In real runs, a
  value near the `f32::EPSILON` convergence or attractor thresholds, or a
  near-tie, can therefore change iteration counts or clusters relative to
  a GCC-built upstream. No upstream MCL binary is available to compare
  against (the reference build has no WITH_MCL). Note that the CLI parses
  `--mcl-expansion` as an integer, so the eigen and complex path is
  reachable only through the library API. CLI runs use only the real
  product. `tests/native_mcl_numeric.rs` still checks those stages bit for
  bit, compares the dense exp/markov stages against the fixture with a
  `1e-5*(1+|x|)` bound, and adds `dense_expansion_is_deterministic`. Unit
  tests in `eigen_complex.rs` check pow against the polar formula, LU
  inverse (`M*M^-1 = I`) and cofactor determinant, singular
  determinants, and products against explicit sequential sums.
  *Verification (`work/fix35`, `cmp.sh`, `canon.py`):* `cluster
  --cluster-algo mcl` on 12 cluster-fuzz sets and 5 `tests/data`
  references. Configs: default, `--mcl-sparsity-switch 1` (dense) with
  expansion 2/3/4 and inflation 1.2/1.5/2/3, and `--mcl-sparsity-switch 0`
  (sparse). Each ran at `-p 1/2`, 238 runs, with mcl binaries built before
  and after the change. All `-p 1` outputs are byte-identical. All 238
  have identical partitions and node labels. 33 `-p 2` outputs differ in
  cluster numbering only. That is pre-existing scheduling nondeterminism
  (workers take strided cluster-ID lanes): two runs of the *before*
  binary differ in 44 of the 119 `-p 2` outputs, including sparse-only
  runs. `cargo test --release --features mcl --no-fail-fast` passes except
  `native_round16_cli::empty_sequence_records_keep_numbering`. That test
  also fails with the before binary: under `extra`, which `mcl` implies,
  getseq takes `run_extra_os`, which drops the first 4 residues of `b`.
  This is unrelated to MCL and is not addressed here. `cargo test
  --release --no-fail-fast`, `cargo build --all-targets --all-features`
  and `cargo check --target x86_64-apple-darwin --all-targets --features
  mcl` pass.

#### Verification
- `cargo test --release --no-fail-fast`, `cargo build --all-targets
  --all-features`, `cargo test --release --features mcl --lib` and `cargo
  check --target x86_64-apple-darwin --all-targets` pass.
- `work/fix34/diff.sh`: 562 valid runs (blastp and blastx at default and every
  sensitivity, `--faster`, `--lin-stage1` x2, `--sketch-size 20`, `-g 3`,
  `-k 3 --ext full`, `--max-hsps 0`; blastx `-F 15`, `--long-reads`, `-F 15
  --max-hsps 0`; the round 10 BP-1/BP-2 long-read data; cluster default,
  `--approx-id 40`, `faster_lin` with and without banded ext; linclust x3;
  deepclust; realign; recluster; plus 6 sketch/lin modes on 40 cluster-fuzz
  sets; each at `-p 1/2`; 8 further `-b` runs were invalid and moved to
  `diff_mb.sh` as `-M`). 30 runs differ from the round-23 binary, all of
  them sketch tie cases: `--lin-stage1` x18, `--sketch-size 20` x4,
  `--faster -k 0` x2, `faster_lin --linclust-banded-ext` x2, linclust
  banded ext x2, and r22 cf1 x2. In every one the previous binary equaled
  upstream. A sketch difference needs equal hashes, because both sorts give
  the same permutation when all hashes are distinct. The diffs show another
  copy of a repeated region being extended (for example
  `f0_m9`/`f0_m9_dup`). No chaining-only run differs outside the
  constructed tandem repeat.
  `diff_mb.sh`: multi-block realign at `-M 16K` and `-M 1K` differ by row
  order within a centroid only. Cluster, deepclust, reassign and recluster
  multi-block runs are identical. No new `-p 1` vs `-p 2` difference.
- `perf.sh` (user CPU, ref/new): blastx `--long-reads` 0.42/0.42-0.43 s,
  `-F 15 --max-hsps 0` 0.39/0.39-0.40 s, cluster `faster_lin` 0.16-0.20/
  0.15-0.16 s, blastp `--lin-stage1` on 6934 proteins 1.67-1.71/1.64-1.67 s.
  No regression.

### Round 24
- **MC-1 (Medium, fixed; upstream bug): MCL cluster numbering depended on
  scheduling and `-p`.** `commands/mcl_cmd.rs` copied upstream's strided
  per-worker ID lanes (`contrib/mcl/mcl.cpp:418-509`). Workers claim
  components dynamically, so at `-p 2` two runs of one binary gave
  different IDs (44 of 119 outputs in `work/fix35`). Workers now return
  component-local assignments, and IDs are given after the join, in
  component order and then local cluster order. That is upstream's `-p 1`
  numbering at every `-p`. The claim schedule still follows upstream but
  only affects load balance. The sparse convergence norm
  (`Mcl::sparse_matrix_get_norm`) added per-thread partial sums, with a
  thread count that depends on how many workers had finished. It is now a
  sequential column-major sum, which equals upstream's single-thread sum,
  and the `threads` argument is ignored. UPSTREAM_BUGS.md, round 24, MC-1.
  Pinned by `native_round24_cli::mcl_cluster_numbering_is_independent_of_threads`
  (`--features mcl`): `-p 1`, four `-p 2` runs, `-p 3` and `-p 4` must
  match byte for byte, on the default, dense and sparse paths, and the
  `-p 1` output is pinned.
- **GS-1 (Medium, fixed; upstream EXTRA bug): `getseq` under `extra` lost
  the first 4 residues.** The cause was not `run_extra_os`, which reads the
  same way as the baseline path. It was `makedb`. With `extra`,
  `ReferenceHeader2` advertised `size_of::<Header2ExtraLayout>()` = 56 (the
  C tail padding upstream's `sizeof` includes) but wrote 52 bytes. The
  sequential `SourceDatabaseFile` reader then consumed the 4 following
  bytes. `RECORD_SIZE` now equals `PAYLOAD_SIZE` (48, or 52 with `extra`),
  and `Header2ExtraLayout` is removed. `read_record_from` treats an
  advertised 56 as the 52 bytes that upstream EXTRA writes, so such files
  read correctly. `init_source_sequential` and the seqid-list scan seek to
  `data_start` (the end of the Header2 record actually read) instead of a
  fixed `sizeof`-style offset, so a default build reads `extra`-built files
  and the other way round. Indexed readers were never affected. Files from
  default builds are byte-identical to before. Files from `extra` builds
  differ in the Header2 size prefix (and therefore in all offsets after
  it), as upstream non-EXTRA files would. UPSTREAM_BUGS.md, round 24, GS-1.
  Pinned by `native_round24_cli::getseq_round_trips_first_record_in_every_build`,
  `native_round16_cli::empty_sequence_records_keep_numbering` (which now
  passes under `--features mcl`), and the extended Header2 unit test
  (`test_header2_dynamic_record_and_seqinfo_binary_layout`, which includes
  an upstream EXTRA 56/52 record).
- **Other `extra` divergences checked.** Upstream's `#ifdef EXTRA` covers
  four things: option registration (hidden options visible, all options
  allowed for all commands), the extra commands, the Header2 `db_type`
  field, and the `--comp-based-stats` range (`basic/config.cpp:186,503,696`,
  `run/main.cpp:69,210`, `data/dmnd/dmnd.{h,cpp}`). In the port, the
  `cfg(feature = "extra")` sites are option acceptance, extra-command
  dispatch, view's EXTRA option set (`source_extra`: `--compress`,
  `--taxonnames`, `--top`, and `--unal` being accepted but not used), the
  cbs bound, and `Config::new_extra`. These mirror upstream's option
  tables. Header2 was the only place where a build feature changed the
  bytes a baseline command wrote or read.
- **MCL Householder arithmetic (`mcl/eigen_hessenberg.rs`).** This was
  left open in round 23 ("Left in place"). It emulated Eigen's SSE
  four-float packets: lane-wise partial sums with `(p0+p2)+(p1+p3)`
  reduction in `squared_norm`, the alignment-dependent packet/scalar split
  and peel in the Householder GEMVs (`apply_left_at`, `column_product`),
  and modelled allocation alignment. Now every dot product and reduction
  is a plain left-to-right f32 sum, and `apply_left_at`/`first_aligned`/
  `reduce_packet` are removed. The algorithm is unchanged: reflector
  construction, left/right updates, the scaled outer product, and the
  reverse-order Q accumulation. `squared_norm` is also the dense Markov
  convergence norm and `DenseMatrix::norm`. No test pinned Hessenberg or
  eigensolver bits beyond the round-23 tolerance comparison in
  `tests/native_mcl_numeric.rs` (`1e-5*(1+|x|)`) and
  `dense_expansion_is_deterministic`, which pass unchanged.

#### Verification
- `work/fix35/cmp.sh` (12 cluster-fuzz sets and 5 `tests/data` references,
  7 MCL configs, `-p 1/2`, 238 runs) was run five times with the new mcl
  binary (`work/fix36/out_new1..5`). All five runs are byte-identical.
  Every `-p 2` output equals its `-p 1` output. Every `-p 1` output is
  byte-identical to the round-23 before binary (`fix35/out_before2`).
  `canon.py` finds identical partitions and labels for all 238 runs
  against both the before and after binaries of round 23.
- `work/fix36/gs`: an `extra` `makedb` plus `getseq` now prints `MKVL...`
  in full. Old `extra` files (56-byte prefix) and new `extra` files read
  correctly with both the `extra` and the default binary.
- `cargo test --release --no-fail-fast` and `cargo test --release
  --features mcl --no-fail-fast` pass. So do `cargo build --all-targets
  --all-features` and `cargo check --target x86_64-apple-darwin
  --all-targets --features mcl`.

### Round 24 (audit)
Findings: `findings24/emulation-sweep.md` (ES-1..ES-5), `round23-review.md`
(RR-1, RR-2), `blastp-fuzz3.md` (BF3-1, BF3-2). Scripts and logs in
`work/fix37`.

- **ES-1 (Medium, fixed): GCC FMA contraction emulated in the ALP area and
  the corrected bit score.** `stats/pvalues.rs::compute_log_area` used seven
  `mul_add`s and `ScoreMatrix::bitscore_corrected` fused
  `lambda*score - ln K`, reproducing what GCC `-march=native` did to the
  reference object. Both are now written as upstream's source expressions
  (`a*b + c`, `lambda*raw - ln K - log_area`); Rust does not contract.
  Effect: `corrected_bitscore` moves by at most 3 ULP. In `work/fix37/cmp1`
  (69 blastp/blastx/cluster cases, `-p 1/2`) only the binary edge format
  shows it (919 of 3209 records, offset 24, <= 3 ULP); every text output,
  including `corrected_bitscore` at `%.1f`, is byte-identical.
  Regenerated fixtures (binary edge records, all differing only in the f64
  at offset 24 of a record by 1-3 ULP; checked with `work/fix37/analyze.py`
  on the dumped actual/expected pairs, record order and count unchanged):
  `tests/data/edge_null` (68 files), `archive_titles` (6),
  `output_options` (10 cases: `.wire` and `.decoded`; the gzip `.wire`
  files differ as streams, their decoded content only in those ULPs),
  `global_ranking` (2), `search_controls` (2). Each README notes this.
- **ES-2 (Medium, fixed): tantan `LambdaCalculator` FMA and glibc `rand()`
  emulation.** The LU decomposition and both triangular solves are plain
  `a - b*c` as in `LambdaCalculator.cc`. `util/compat_rng.rs` (a model of
  glibc's TYPE_3 `random()`, which did not even match the macOS reference
  runtime) is removed (moved to `work/fix37/moved`). Its replacement
  `util/process_rng.rs` keeps the process-global `seed`/`next_i31` API but
  draws the top 31 bits of a standard MT19937-64 (default seed 5489,
  `RAND_MAX = i32::MAX`). The engine moved there from `masking/lambda.rs`,
  which now imports it. Users: tantan lambda, `pvalues::ran3` (library API
  `init_parameters_with_errors`), `random-seqs` and the SWIPE benchmark
  (`extra`). Effect on `tests/data/tantan_lambda/states.tsv` (regenerated,
  old copy in `work/fix37/moved`): every bad state and every probability
  vector is bit-identical; lambda is bit-identical for BLOSUM62 (the default),
  BLOSUM80/90 and PAM30, and moves by 1-53 ULP for BLOSUM45/50, PAM70 and
  the small synthetic matrices, because the bisection stops at a tolerance
  and its last bits depend on the random brackets (the old fixture already
  differed by 52 ULP between seeds 1 and 12345 for BLOSUM45). The degenerate
  `zero-axis` case picks a different valid lambda (0.052 vs 0.304), as the
  README predicted. No mask decision changed in `cmp1` (default masking and
  `--soft-masking tantan` with BLOSUM45/50/80/90 and PAM30/70, blastp,
  blastx, cluster). `tests/compat_rng_vectors.rs` became
  `tests/process_rng_vectors.rs` with regenerated snapshots (the TANTAN
  BLOSUM62 lambda and probabilities are unchanged from the original GNU
  capture).
- **ES-3 (Medium, fixed): tantan scalar steps fused in `+fma` x86 builds.**
  The scalar tails, the `b` updates and `z`/`pf` in `masking/tantan.rs` and
  `tantan_simd.rs` are plain arithmetic in every build. Only DIAMOND's own
  vector `SIMD::fmadd` still follows `uses_fma()`. The default build is
  unchanged. The two x86 tests that pinned the GCC `-march=native` object's
  mask boundaries (column 4, position 190) now apply only to non-FMA builds:
  no upstream object has the port's `+fma` arithmetic profile.
- **ES-4 (Medium, fixed; upstream UB): `random-seqs` emulated signed `int`
  overflow.** The index is `(first * 2^31 + second) % count` in `u64` from
  two `process_rng` draws. Deterministic on every target, not upstream's
  subset (which is UB- and libc-dependent). UPSTREAM_BUGS.md, ES-4.
- **ES-5 and RR note (Medium, fixed): `std::string` size per C++ library.**
  `util/algo.rs` switched between 24 (Apple libc++) and 32 (libstdc++) bytes
  per string for external-sort spill thresholds. It is now one constant
  (`STRING_SIZE_ESTIMATE = 32`) on every target. It only decides when a run
  spills; the sort key is the full tuple, so the output is the same.
  `cluster/external/output.rs` `SOURCE_ACC_MAPPING_SIZE` was already a single
  value; it is renamed `ACC_MAPPING_SIZE_ESTIMATE` and documented as a fixed
  estimate (96, upstream's 64-bit libstdc++ `sizeof(AccMapping)`). It decides
  radix passes and how output is split into bucket/volume files, not record
  content or order. Kept at 96 so files and logs are unchanged.
- **RR-1 (Medium, fixed): MCL sparse expansion/inflation was quadratic.**
  `sparse_matrix_multiply` and `sparse_matrix_get_gamma` scanned the whole
  BTreeMap per column (and per rhs entry). They now build per-column
  `(row, value)` lists once per call (`SparseMatrix::columns`, ascending
  rows) and multiply with one reused dense accumulator plus a touched-row
  list, sorted before emission. Accumulation order is unchanged (rhs rows
  ascending, lhs rows ascending), so results are bit-identical.
  `work/round23-review` 6000-sequence chain (`--cluster-algo mcl -p 1`):
  26.7 s -> 2.1 s user (p2: 28.0 -> 2.2 s), output byte-identical.
  `work/fix35/cmp.sh` (238 MCL runs) is byte-identical to round 24's
  `fix36/out_new1`. Pinned by
  `mcl::tests::column_indexed_sparse_kernels_match_full_scan_bit_for_bit`
  (the old full-scan kernels as reference, random signed matrices, 1-3
  thread strides) and `sparse_markov_process_scales_with_nonzeros` (20000
  nodes, time bound).
- **RR-2 (Medium, documentation): GS-1 text corrected.** Verified with
  `work/round23-review/dmnd/db_UX.dmnd` (prefix 56): upstream non-EXTRA
  `getseq` prints `AAGIVG...` for `MKVLAAGIVG...`, so an upstream non-EXTRA
  reader also misreads upstream EXTRA files. UPSTREAM_BUGS.md GS-1 now says
  so. The port reads all variants correctly (unchanged).
- **BF3-1 (Medium, fixed): `-f 102` failed when the taxon filter selected no
  database sequence.** No reference block is loaded, so no taxonomy tree was
  built and the LCA epilog returned "Missing search taxonomy metadata". The
  two `Self::Taxon` arms in `commands/search_output.rs` fall back to a static
  empty tree (`TaxonomyTree::empty`). With no hits the LCA is 0, so each query
  prints `q\t0\t0`, the port's existing no-hit output (D18-1; upstream prints
  nothing because it drops unaligned queries, in single-block and here also
  blocked runs). blastp and blastx, default, `-b 0.000002 -c 1`, `-g 10`,
  `--iterate`, `--unal 1` all exit 0 (`work/fix37/f102.sh`). Pinned by
  `native_round24_cli::taxon_filter_removing_every_sequence_keeps_lca_output`.
- **BF3-2 (Medium, fixed): 32-bit SWIPE endpoint tier scanned the whole
  `qlen+slen` band.** `endpoint_i32` now visits only rows with a query
  position inside the query (`lo..hi` per column, vertical gap reset at
  `lo`), takes per-batch masked query letters and biases from the scratch,
  and builds a 32-entry substitution row per column (standard matrix
  `score(ql, sl)` or the adjusted row `scores[sl*32 + ql]`). Skipped rows
  never wrote state, so results are bit-identical. Pinned by
  `simd_endpoint::tests::i32_tier_visits_only_query_rows_and_matches_full_band_kernel`
  (old kernel as reference; full-matrix and random bands, asymmetric
  adjusted matrix, CBS, matrix scale). `work/fix37/perf2.sh` (`-p 1`, user
  CPU; output equal to the old build and to upstream): `--ext full` 23.7/25.7/
  24.3/22.7 s -> 17.5/18.4/18.9/17.5 s (upstream 14.5-15.6 s); `--swipe`
  19.4/16.7 -> 18.1/15.1 s (upstream 10.7-11.5 s); `--ext full
  --comp-based-stats 0` 25.7/22.0 -> 18.4/16.8 s (upstream 15.2 s). A
  line-table profile (`work/fix37/perf2/dbg_*.sample`, `leaves.py`) no longer
  shows `endpoint_i32`; the remaining gap is in other kernels: the 4-lane
  full-matrix statistics pass (`stat_full.rs::lanes_impl`, about 57% of
  `--ext full`), the scalar `full_score_endpoint_i32` in `dp/swipe.rs`
  (26%), and `full_matrix_saturation_column` (11%). Left for a later round.

#### Verification
- `cargo test --release -j 4 --no-fail-fast`: 2169 passed, 0 failed.
  `cargo test --release -j 4 --features mcl --no-fail-fast`
  (`--target-dir work/fix37/target`): 0 failed. `cargo build --all-targets
  --all-features -j 4` and `cargo check --target x86_64-apple-darwin
  --all-targets -j 2` succeed.
- `work/fix37/cmp.sh` (reference binary `work/fix37/diamond.ref` = HEAD
  78d2347 build, against the new build, `-p 1` and `-p 2`; 69 cases: blastp
  and blastx at all sensitivities, six other matrices with and without
  `--soft-masking tantan`, `-g`, `--iterate`, `--swipe`, `--ext full`,
  cbs 0/3/4, SEG, `-f 0/5/101/102/103/edge`, taxonomy outputs and
  `--taxon-exclude`, `-F 15`, `--long-reads`, long proteins, cluster with six
  matrices, `--approx-id/--member-cover`, linclust, deepclust, cluster soft
  masking and `--masking 0`). 67 cases are byte-identical. `bp_f101` (SAM)
  differs only in the `@PG CL:` line, which echoes the output path.
  `bp_edge` differs in 919 of 3209 binary corrected bit scores by <= 3 ULP
  (ES-1). Every new `-p 1` output equals its `-p 2` output (for SAM, apart
  from the `@PG` line).

## Round 25 (2026-12-28)

### Round 25
- **MP-2 (High, fixed; upstream bug): `--un`, `--al` and
  `--unaligned-targets` with several `--multiprocessing` workers.** Every
  worker wrote these files from the chunks it had searched itself, so the
  last writer won. They are now computed in the join, not refused: a worker
  records per reference chunk the queries with an HSP and the targets
  returned by extension (`ref_aligned_<q>_<c>`, the same criteria as the
  single-process `aligned[]` and `UnalignedTargets::mark_capture`, before
  cross-block culling). The join of block q writes the block's FASTA/FASTQ
  records and target OIDs to pieces (`aux_un_<q>`, `aux_al_<q>`,
  `aux_targets_<q>`). Under the `aux_done` stack lock, the join that
  completes the set of query blocks concatenates the pieces into the
  user's `--un`/`--al` paths and writes `--unaligned-targets` from the
  union of the target pieces, then records its block. A join redone after
  `--mp-recover` finds its block recorded and does not write again; a crash
  during the final write leaves the block unrecorded, so the redone join
  writes it. Workers no longer create the main `--un`/`--al` files.
  Result: byte-identical to a single-process run (q.faa/q2.faa/blastx
  q.fna, 1-3 workers, `--unfmt fastq`, `-k 1`). UPSTREAM_BUGS.md, round 25.
- **MP-3 (High, fixed; upstream bug): no check that workers match the
  `--mp-init` run.** `--mp-init` writes `mp_manifest` (database sequence
  and letter counts, reference chunk count and partition hash, query mode,
  output format hash, `--mp-self`, which auxiliary outputs are set, query
  block count, and per block its sequence count and FNV-1a hash of titles
  and source letters; plus a job id). Values are content-based, not paths,
  so workers on other hosts may use local copies. Workers check the static
  entries at start and each query block as they load it, and fail with a
  message naming the key. A join first checks that the job id is
  unchanged. `--mp-init` in a directory whose manifest differs refuses
  while that run has an unjoined block (its `join_done_<q>` is empty) and
  says how to discard it; the same run, or a finished other run, is reset
  as before (SS-1). Options that change only the alignments (`-e`, `-k`,
  sensitivity) are not in the manifest: mixing them gives a consistent but
  mixed result, as upstream, rather than lost chunks. A worker in a
  directory without a manifest (never initialized) is now an error rather
  than a silent no-op.
- **MP-1 (Medium, fixed): false "query block N is incomplete" warning.**
  `interrupted_blocks` reads the parallelizer logs before and after the
  work lists; a listed chunk is interrupted only if neither read shows a
  running owner and no `SEARCH END` for it appeared between the reads.
  `claim_reference` now logs `SEARCH BEGIN` before it lists the chunk in
  `align_wip`, so a listed chunk's owner is always in the second read.
  Interrupted joins (`join_wip` with no running `JOIN BEGIN` owner) are
  reported too. The `mismatch.sh` repro (2 workers) warned in 4 of 6 runs
  and the 3-worker battery in 6 of 15; now none.
- **MP-4 (Medium, fixed): out-of-bounds panic on a join with out-of-range
  query ids.** `QueryChunk::query` returns an error for an id beyond the
  block, as does the auxiliary merge. With the manifest such files can only
  come from corruption.
- **MP-5 (Medium, fixed; upstream bug): an interrupted join was
  unrecoverable.** The `ref_dict` files are removed with the `ref_block`
  (and `ref_aligned`) files after `finish_join`; open errors of these files
  name the path. After a failed join, `--mp-recover` and a new worker
  produce the complete, identical output.
- **Locking (Low, changed): `fcntl` record locks.** `FileStack` used
  `flock`; it now uses `fcntl(F_SETLKW)` whole-file write locks like
  upstream, which is what NFS and Lustre coordinate between hosts. POSIX
  locks are per process and are dropped when the process closes any
  descriptor of the file, so all `FileStack`s on one inode in a process
  share one process-local mutex (registry keyed by device and inode), and a
  `FileStack` closes its descriptor only while holding it. Windows keeps
  `LockFileEx` with a per-instance mutex. Pinned by
  `filestack::tests::record_lock_serializes_processes_with_concurrent_closes`
  (two child processes, each with an adder thread and a thread that opens,
  uses and closes further instances: every `fetch_add` counted) and the
  concurrent-worker test below.
- **PM-6 (upstream only): `--target-indexed` with an index of another
  shape count hangs upstream** (verified again: 30 s, no CPU, killed); the
  port errors at once. UPSTREAM_BUGS.md, round 25. No port change.
- **realign `approx_pident` 88.4 vs 88.5 (accepted, not a tie).**
  `F236_3 F236_2` has the same score (3103), ranges (667/661) and `pident`
  (89.8) in both. `approx_id` = 3103/667 * 16.56 + 11.41 is exactly 88.45
  in real arithmetic; unfused double arithmetic gives 88.44999999999999
  (prints 88.4) and a fused multiply-add gives 88.45 (prints 88.5). The
  upstream build contracts the expression to an FMA. This is compiler
  floating-point contraction, which the round 23/24 policy does not
  emulate.
- Tests: `native_round25_cli::concurrent_workers_write_complete_auxiliary_outputs`
  (3 concurrent workers, `--un/--al/--unaligned-targets` and the joined
  output byte-equal to single-process; no "incomplete" warning),
  `manifest_mismatch_is_an_error` (missing manifest, other `-b`, other
  queries, other auxiliary options, second job's `--mp-init` refused while
  the first is unfinished, allowed after),
  `interrupted_join_is_recoverable_and_bad_query_ids_are_errors` (failed
  join keeps dictionaries; next worker warns; corrupted query id is an
  error, not a panic; recovery gives the single-process output), and
  `run::multiprocessing::tests::manifest_round_trip_and_reinitialization`.

### Round 25 verification (multiprocessing fixes)
- `cargo test --release -j 4 --no-fail-fast`: 2174 passed, 0 failed.
  `cargo build --all-targets --all-features -j 4` and `cargo check --target
  x86_64-apple-darwin --all-targets -j 2` succeed.
- `work/fix38/scripts/cmp.sh` (reference `work/fix38/base_diamond` = HEAD
  efec021 build; the fix37 69-case set, plus single-process `--un/--al/
  --unaligned-targets` at `-p 1/2`): every non-multiprocessing output is
  byte-identical, except that `bp_f101` differs only in the `@PG CL:` line,
  which echoes the output path.
- Multiprocessing repros (`work/fix38/scripts`): the `batt1` battery gives
  the same outputs as the audit run and prints no warning; `mismatch`
  (mm3) and `shared` now fail with the manifest errors (the matching job
  completes); `joinfail` recovers to the single-process output; `killrec`
  at 1/2/3 s is identical.

### Round 25 performance
Findings `findings25/perf-memory.md` (PM-1..PM-5). Output is byte-identical to
the HEAD build (`work/fix39/diamond.ref`) on 59 cases at `-p 1` and 63 at
`-p 2` (`work/fix39/cases.txt`, `cases2.txt`; blastp at every sensitivity,
all fields, `--ext full/global`, `--swipe`, long and medium-long proteins
(`work/fix39/gen/med.faa`: 60 families of 0.8-3.5 kaa with substitutions,
indels and low-complexity runs), CBS 0-4, other matrices and gap penalties,
`-f 0/100/101`, blastx default/sensitive/`-F 15`/`--long-reads`/
`--range-culling`, cluster, deepclust, linclust, recluster, realign); the
only difference is the SAM `@PG CL:` line, which echoes the output path.
- **PM-1 (fixed): banded statistics without a traceback matrix.** Bins
  `SCORE_BINS..BINS` of a banded local extension (DP above `max_swipe_dp`,
  values within COORDS/IDENT/LENGTH/MISMATCHES/GAP_OPENINGS) now run
  `stat_full::stat_banded_sw`, the banded counterpart of `stat_full_sw`
  (upstream `banded_swipe.h` with `Matrix<Cell>` and `ForwardCell`/
  `BackwardCell`): a diagonal-indexed band of score and gap cells, O(band)
  memory. Round 0 carries identities/length, the reversed round 1
  mismatches/gap openings, as the full-matrix path (R4-2); the HSPs are the
  endpoint HSPs of that path (`endpoint_hsp` + statistics). It computes the
  cells, boundary values and best-cell rule of the banded traceback
  recurrence it replaces. The 32-bit tier always takes it; the narrow tiers
  take it where the portable SSE4.1/NEON traceback kernel would run, with
  that kernel's promotion rules (`banded_stat_target`: gap limits, byte bias
  overflow inside the band, saturation at 255/65535). On AVX2 hosts the
  narrow tiers keep the AVX2 traceback port (its promotion rules are not
  modelled), so there the trace matrix remains for bins 3/4 only. The
  score-only scalar endpoint kernel (`banded_sw_cbs_endpoint`, the i32
  fallback of the score pass) uses the same kernel without statistics.
- **PM-2 (fixed): no scalar re-run for the full-matrix output order.** The
  byte/word refilling kernel (`full_many_with`) ends a saturated lane at its
  saturation column and reports it as the lane's end; the portable narrow
  traceback kernels now record it per lane (one vector test per column).
  `full_matrix_output_order` takes these columns and runs
  `full_matrix_saturation_column` only for the other promoted targets. A
  column is used only where it is the model's: local, unscaled lanes whose
  byte/word tables equal the 32-bit table (no score outside `i8`); for the
  traceback kernels also not for adjusted-matrix lanes with a query bias
  (those kernels add no bias to adjusted lanes, the model does; see the
  residual below).
- **PM-3 (fixed in part).** `full_score_endpoint_i32` uses plain (wrapping)
  arithmetic where every value is provably far inside `i32` (gap penalties
  below 2^20, `(qlen + 1) * (max |score| + 128) < 2^29`), else the
  saturating recurrence, and has a no-bias instantiation. The statistics
  lane kernel runs one or two subjects through all four lanes as query row
  blocks (`wave_impl`, a wavefront: lane k computes block k of column t - k;
  the bottom cell and vertical gap pass to the next block by a lane shift);
  the column maxima are merged block by block with the `VectorRowCounter`
  tie rule. SoA rows and the fused score/statistics pass were not done.
- **PM-4 (fixed in part).** The narrow traceback/score kernels clear only
  the boundary cells `lo - 1` and `hi` of the H/E columns
  (`clear_live_boundary`; the rows in between are always written).
  `trace_i16_core` tracks the column maximum and its last row in vectors
  and merges into the best cell once per column (same end cell as the
  per-cell rule), and writes the trace through a per-column slice. The byte
  core keeps the per-cell rule (a row index does not fit an `i8` lane).
- **PM-5 (not done):** deepclust/cluster single-thread stage 1/2 and joins
  are unchanged (deferred; no correctness impact).
- **Residual, not changed: full-matrix traceback order of adjusted lanes
  with a query bias.** `full_matrix_saturation_column` adds the query bias
  to adjusted-matrix targets, the narrow traceback kernels do not, so for
  such a promoted target the replayed completion order can differ from the
  kernels' (e.g. saturation at column 42 in the model, 46 in the kernel, in
  `narrow_trace_saturation_column_matches_model` before it excluded those
  lanes). Output order only; kept as before.
- Tests: `stat_full::band_tests::banded_kernel_matches_2d_reference_and_full_kernel`
  (diagonal kernel vs a 2-D reference and, for covering bands, vs
  `stat_full_sw`; all kinds, bias, target matrices, masked letters, bands
  outside the matrix), `stat_full::wave_tests::wavefront_kernel_matches_scalar_kernel`,
  `swipe::tests::banded_stat_kernel_matches_banded_traceback_scores_and_ends`,
  `banded_endpoint_matches_row_offset_reference`,
  `banded_stat_target_matches_narrow_traceback_tiers` (promotion and end
  cells vs `trace_batch_i8/i16` on mixed batches with saturation, bias
  overflow and gap overflow), `refilling_kernel_saturation_column_matches_model`,
  `narrow_trace_saturation_column_matches_model`,
  `full_score_endpoint_i32_matches_stat_kernel`.
- Measurements (user+sys CPU / max RSS, `-p 1` unless noted; before = HEAD
  dca76a7 build, upstream = the 2.1.24 C++ build; outputs identical in all
  three; load average about 4, so CPU varies by about 5-10 %;
  `work/fix39/final.txt`, `diff_p1.txt`, `diff_p2.txt`, `diff2_p1.txt`):

  | case | before | after | upstream |
  |---|---|---|---|
  | ind2 (PM-1 repro) `-f 6 qseqid sseqid pident` | 19.5 s / 293 MB | 13.4 s / 20 MB | 10.7 s / 20 MB |
  | ind2 default | 23.3 s / 294 MB | 14.6 s / 18 MB | 12.4 s / 19 MB |
  | ind2 default `-p 2` | 22.0 s / 297 MB | 14.3 s / 23 MB | 26.5 s / 25 MB |
  | ind `--very-sensitive` | 2.68 s / 92 MB | 1.83 s / 20 MB | 1.80 s / 27 MB |
  | long_q default | 0.76 s / 34 MB | 0.67 s / 20 MB | 0.63 s / 20 MB |
  | long_q `--very-sensitive` | 1.59 s / 56 MB | 1.46 s / 25 MB | 1.20 s / 32 MB |
  | long_q `--very-sensitive -p 2` | 1.61 s / 65 MB | 1.51 s / 26 MB | 1.85 s / 33 MB |
  | long_q `--ext full` | 51.8 s / 25 MB | 32.7 s / 25 MB | 56.6 s / 22 MB |
  | data4/long `--swipe`, score fields | 13.5 s / 15 MB | 10.4 s / 15 MB | 10.3 s / 12 MB |
  | data4/long `--swipe` default | 24.9 s / 19 MB | 19.3 s / 18 MB | 32.5 s / 19 MB |
  | data4/long `--ext full`, score fields | 17.4 s / 15 MB | 14.5 s / 15 MB | 14.7 s / 21 MB |
  | data4/long `--ext full` default | 30.6 s / 17 MB | 13.5 s / 16 MB | 25.8 s / 13 MB |
  | recluster fam2 | 1.11 s / 21 MB | 0.91 s / 21 MB | 0.58 s / 22 MB |
  | med families `--very-sensitive` | 5.9 s / 42 MB | 5.7 s / 31 MB | - |
  | med families `-k 1 --max-hsps 3` | 5.9 s / 30 MB | 3.7 s / 30 MB | - |

  Short-protein blastp/blastx, cluster, deepclust and linclust are unchanged
  (within noise).

### Round 25 verification (performance)
- `cargo test --release -j 4 --no-fail-fast`: 2182 passed, 0 failed.
  `cargo build --all-targets --all-features -j 4` and `cargo check --target
  x86_64-apple-darwin --all-targets -j 2` succeed with no new warnings.
- Byte diffs against the HEAD build as listed above: identical apart from
  the SAM `@PG` line (and the `-f 100` DAA files are identical).

## Round 26 (2026-12-29)

### Round 26
Findings in `findings26/swipe-parity-fuzz.md` (SWP-1, SWP-2),
`findings26/round25-review.md` (Low note 1) and
`findings26/unsafe-sweep3.md` (q4/t15 note).

- **SWP-2: local banded results and batch mates.** Checked every local
  banded kernel family for band sharing.
  - Protein banded SWIPE (score-only, endpoint, adjusted-matrix,
    traceback and pair kernels, AVX2/SSE4.1/NEON/portable): no change
    needed. Upstream's release build defines `STRICT_BAND`
    (`CMakeLists.txt:33`, ON; the reference build's `CMakeCache.txt` has
    `STRICT_BAND:BOOL=ON`). The shared band only adds rows below a lane's
    own band, and the part masks hold those rows at the out-of-band
    boundary. The port's kernels apply the same masks in local mode, and
    the statistics kernels are per target. New test
    `swipe::tests::local_kernels_score_targets_as_if_alone`: 400 random
    batches of indel-carrying near copies, bands 1-90 wide. Every family
    reachable on the host gives each lane the same (score, overflow)
    alone and in its batch. In more than 100 lanes the batch's widest band
    would have scored higher, so the test catches band sharing. It passes
    on arm64 (NEON pair and portable families) and on x86_64 under Rosetta
    (SSE4.1; the AVX2 families are compile-checked only, since Rosetta has
    no AVX2). The `semi_global_*` test's kernel table is now the shared
    helper `banded_families(.., wide, semi_global)`.
  - The auditor's repro is not a band effect. Upstream gives `s17_t0_32800`
    3258 alone and 3265 next to 11 of the 41 other `sat/d0` targets. The
    pre-60d3336 port build (`work/fix34/diamond.ref`, same local kernels,
    libc++ sort replay in chaining) reproduces upstream exactly on every
    mate checked (s16_t4, s16_t2, s18_t3: 3265 at 25-3764/21-3692; rnd9:
    3258). The next build (`diamond.new`, stable sorts only) and HEAD give
    3258 at 17-3615/48-3761 in all 41 pairs (`mates.sh`,
    `work/fix40/mates1`). So upstream's batch dependence here comes from
    the libc++ tie order of the chaining sorts, which depends on the
    mates. That is accepted under the round 23 policy, and the port's
    result does not depend on the batch.
  - **Fixed: the 3-frame score-only SIMD kernels shared the band.**
    Upstream's `banded_3frame_swipe.cpp:436-449` has no `STRICT_BAND` mask:
    every lane runs `d_end - band` with the batch's widest band. The port
    reproduced this (round 10 BP-2 / BP-3 decision, "revisitable"). Under
    the round 9 batch-independence policy, now extended to this local path,
    `banded_3frame_simd` (NEON, SSE2, AVX2) masks the rows of the shared
    window above each lane's own band. Those cells are held at H = 0,
    E = NEG, so they act as the lone-target boundary. The cost is one
    per-lane row threshold (`BatchBand::own_row`) and one AND per row,
    reloaded only where a threshold is crossed. `score_only_coordinates` on
    the SIMD path now uses the target's own band and `left_i1`, as the
    scalar path (non-SIMD hosts, i32 retry) already did. The SIMD and
    scalar paths and the traceback path (per target) now agree on every
    host. The randomized SIMD-vs-scalar test compares against each lane's
    own band. It also asserts that the widest band would have differed in
    more than 50 lanes.
    - Output: blastx `-F 15`, `-F 15 --range-culling --top 10`,
      `--long-reads` and `-F 15 --sensitive --max-hsps 0`, with score-only
      and coordinate/`pident` fields, on round10 `mb_1000000`/`four`,
      round17 `r6` and `chim3`, and round18 `reads`: 32 configurations,
      byte-identical before (dca76a7 build), after and upstream
      (`work/fix40/fx.sh`). The 3-frame score-only DP feeds only ranking
      and range culling before the traceback. The BP-2 regression test
      (`long_reads_range_culling_keeps_upstream_batches`) still passes.
      Time on mb_1000000 `-F 15 --sensitive --max-hsps 0` is unchanged
      (0.70 s vs 0.71 s user).
  - UPSTREAM_BUGS.md: corrected the "Local modes are unaffected" sentence
    of the semi-global batch entry. Local protein kernels are batch
    independent because of `STRICT_BAND`; the 3-frame kernel is not; the
    round 26 repro is chaining tie order.
- **SWP-1 (docs):** the UPSTREAM_BUGS entry "comp-based-stats 2-4 with
  `--max-hsps` other than 1" now records that at `-p 2` upstream dies with
  SIGABRT/SIGSEGV (rc 134/139), sometimes without a message, instead of
  exiting 1. No port change: the port completes.
- **Banded statistics tiers promote on statistics overflow** (round25-review
  Low note 1). `banded_stat_target` now also returns `None`, which promotes
  the target to the next tier, when the best cell's statistics (identities
  or length, or mismatches or gap openings) reach the tier maximum
  (255/65535). This matches upstream `banded_swipe.h:339`
  (`overflow_stats`) and the port's full-matrix path. The port's
  statistics are exact i32, so the HSP values do not change; only the
  HSP's `swipe_bin` and its place in the swipe output list can, and the
  next tier recomputes the same values. Cost: one comparison per target.
  Output on the round25-review `t3` set (`--very-sensitive`, with and
  without `--masking 0`) and on `swipe-parity-fuzz` `data/d8` and `sat/d0`
  (`--max-hsps 0`, statistics fields) is byte-identical to the dca76a7
  build. `t3` is also identical to upstream; `sat/d0` differs from upstream
  only by the known alt_hsp rows.
- **unsafe-sweep3 q4/t15 (40289 vs upstream 42647): chaining tie order,
  accepted.** `work/fix40/q4.sh` on `work/unsafe-sweep3/p415`
  (`--masking 0 --comp-based-stats 0`, `-p 1`): upstream and the
  pre-60d3336 build (`work/fix34/diamond.ref`) give 42647 (1-9071 /
  6075-15263). The post-60d3336 build (`diamond.new`) and HEAD give 40289
  (1-8525 / 6622-15263). 60d3336 changed only sort tie order (libc++
  `std::sort` replay replaced by stable Rust sorts in chaining, sketches
  and global ranking); it touched no DP kernel. On the 6-periodic `MKWCHY`
  query many diagonal segments score the same, and the kept nodes decide
  the band (`--ext full` gives 69270 on both). A lower final score is a
  possible consequence of choosing another equal-score chain node. The
  port is deterministic and thread-independent here. Accepted under the
  round 23 owner policy; no change.

### Round 26 verification
- `cargo test --release -j 4 --no-fail-fast`: 2183 passed, 0 failed (one new
  test). `cargo build --all-targets --all-features -j 4` and `cargo check
  --target x86_64-apple-darwin --all-targets -j 2` succeed with no new
  warnings. x86_64 (Rosetta, SSE2/SSE4.1) release run of the 3-frame,
  banded-stat and batch-vs-alone tests: 18 passed.
- No fixture changes.

### Round 27 performance
Goal: the two gaps left by round 25 (recluster fam2, long proteins at
`-p 1`). Profiled with `sample` (1 ms) on the release builds of HEAD
459ae72, upstream 2.1.24 and the work in progress, plus per-call timers in a
scratch build (removed). Output is byte-identical to the HEAD build
(`work/fix41/diamond.ref`) on `work/fix41/cases.txt`, `cases2.txt`,
`cases3.txt` at `-p 1` and `cases_p2.txt`, `cases3.txt` at `-p 2` (blastp
at every sensitivity, `--ext full/global`, `--swipe`, all fields, CBS 0-4,
other matrices/gap penalties, `-f 0/100/101`, long and medium-long
proteins incl. ind/ind2, blastx default/sensitive/`-F 15`/`--long-reads`/
`--range-culling`, cluster, deepclust, linclust, recluster, realign); only
the SAM `@PG CL:` line differs (output path). The `--max-swipe-dp` cases in
those lists are rejected by both builds (`Invalid option`), as in round 25.

- **PF-1: long proteins ran the word tier twice (fixed).** Per-call timers
  on ind2 (6 queries x 1 target, 38 kaa x 30 kaa, band ~8.4k): every target
  ran the score-only word kernel (`pair::banded_score`, 0.45 s) twice, then
  the scalar 32-bit pass. The score-only branch of
  `dispatch_swipe_with_scratch` ran the word batch in bin 2 as well; bin 2
  holds the targets that saturated the word tier (or whose seed score is
  beyond it), so the batch saturated again and the 32-bit recurrence
  recomputed every lane. Upstream bin 2 runs `swipe<int32_t>` only (its
  profile: one `ScoreVector<short>` and one `int` DummyRowCounter pass per
  target). Local banded bin-2 targets now go straight to
  `banded_sw_cbs_score`, which gives the word lane's score wherever that
  does not saturate. Semi-global batches keep the word attempt (their
  saturated-lane fallback is the local scalar score, unchanged).
- **PF-2: single-register endpoint kernels (fixed).** The 128-bit endpoint
  kernels (`simd_endpoint_pair.rs`) run register pairs (32 byte / 16 word
  lanes) so that batches match AVX2 (C-2). A batch of at most 16 / 8 targets
  now runs on one register (`H8`/`H16`) in `banded_i8/i16`, `banded_score`
  and `full_i8/i16`: the same batch (the callers still form AVX2-sized
  chunks), the same per-lane recurrence and results, half the vector work
  (ind2: one target per batch). The refilling kernels are unchanged.
- **PF-3: narrow traceback kernels (fixed).** recluster spends ~85 % of its
  CPU in `trace_batch_i16` (upstream: `swipe<ScoreVector<short>>` with
  `TracebackVectorMatrix`). Its DP cell count equals upstream's (a refill
  simulation over the logged batches: 226.5 M vs 226.1 M vector cells; the
  calls hold few targets), so the gap was per-cell cost:
  - columns in which every target lane is live and inside its own band run
    without lane masks (no selects, no mask loads); lanes without a target
    compute values that are never read. In `trace_i16_core` the common case
    (with the profile) is a separate loop `rows_i16_unmasked` that keeps
    its constants in registers (45 instructions per row on NEON, was ~75
    with spills and bounds checks);
  - saturation is taken from the column maximum (`col_best == MAX`, the
    same lanes as the per-cell test since masked cells hold `zero`);
  - the trace flags use a bit insert (`vbsl` on NEON) instead of and/or;
  - the byte tier tracks the last row of the column maximum in two word
    vectors and merges into the best cell once per column (as the word
    tier since round 25; same end cell as the per-cell rule, see the
    comment there) instead of a branch per cell;
  - the redundant query-range test per row is gone (`live_rows` already
    restricts the rows);
  - the trace bytes are recycled per thread (`TRACE_BUFFER`, buffers up to
    4 MB kept): every cell the walk reads is written by the kernel, so no
    clearing is needed. A fresh zeroed allocation per batch cost page
    faults (sys 0.04 s -> 0.01 s on recluster). A 64 MB cap raised the RSS
    of `--ext global` runs by up to 10 MB, so the cap is 4 MB (a batch of
    eight 400-residue targets needs 1.3 MB); RSS is now unchanged.
- **Not changed / remaining gap.** recluster is 0.62 s vs 0.58 s: the word
  kernel is now at upstream's cost (389 vs 415 samples); the rest is the
  byte tier (30-44 vs 12 samples), lone-target batches, which the port runs
  through the scalar traceback recurrence (`banded_sw_table_range`, ~20
  samples; upstream runs them in an 8-lane vector kernel), and the
  traceback walk. A `#[inline(never)]` variant of `rows_i16_unmasked` was
  slower (0.67 s) and was not kept. `long_q --very-sensitive` (1.28 s vs
  1.07 s) was not investigated in this round.
- Tests: `simd_endpoint::pair::half_tests::single_register_kernels_match_register_pairs`
  (H8/H16 vs V8/V16 endpoints and overflow masks: banded row-tracking and
  score-only, full matrix, local/semi-global, bias, adjusted matrices,
  saturating targets), `simd_trace_narrow_portable::tests::unmasked_columns_and_column_best_match_scalar`
  (longer full-matrix and banded batches, partial batches, low-complexity
  ties, bias, vs the scalar traceback recurrence). Both also pass on
  x86_64 (Rosetta, SSE2/SSE4.1) together with the existing narrow-trace,
  saturation-column and banded-stat tests.
- Measurements (user+sys CPU / max RSS, `-p 1` unless noted; before = HEAD
  459ae72 build, upstream = the 2.1.24 C++ build, all three on the same
  quieter machine (load ~2), so "before" is lower than round 25's table;
  outputs identical in all three; `work/fix41/final.txt`; recluster and
  ind2 pident repeated 5x/2x with the same result):

  | case | before | after | upstream |
  |---|---|---|---|
  | ind2 `-f 6 qseqid sseqid pident` | 11.8 s / 17 MB | 9.3 s / 17 MB | 10.0 s / 13 MB |
  | ind2 default | 12.3 s / 17 MB | 9.7 s / 17 MB | 10.6 s / 13 MB |
  | ind2 default `-p 2` | 12.3 s / 21 MB | 9.7 s / 20 MB | 18.3 s / 19 MB |
  | ind `--very-sensitive` | 1.53 s / 20 MB | 1.42 s / 20 MB | 1.48 s / 20 MB |
  | long_q default | 0.58 s / 17 MB | 0.55 s / 17 MB | 0.56 s / 16 MB |
  | long_q `--very-sensitive` | 1.33 s / 25 MB | 1.28 s / 25 MB | 1.07 s / 27 MB |
  | long_q `--very-sensitive -p 2` | 1.35 s / 27 MB | 1.27 s / 27 MB | 1.80 s / 33 MB |
  | long_q `--ext full` | 30.9 s / 25 MB | 30.8 s / 25 MB | 42.8 s / 16 MB |
  | data4/long `--swipe`, score fields | 10.4 s / 15 MB | 10.4 s / 15 MB | 10.4 s / 12 MB |
  | data4/long `--swipe` default | 16.0 s / 17 MB | 16.0 s / 17 MB | 28.3 s / 13 MB |
  | data4/long `--ext full`, score fields | 13.6 s / 15 MB | 13.8 s / 15 MB | 13.9 s / 13 MB |
  | data4/long `--ext full` default | 13.4 s / 16 MB | 13.3 s / 16 MB | 25.8 s / 13 MB |
  | recluster fam2 | 0.91 s / 21 MB | 0.62 s / 20 MB | 0.58 s / 22 MB |

  Short-protein blastp/blastx, cluster, deepclust and linclust are unchanged
  (within noise, `work/fix41/diff_p1.txt`, `diff_p2.txt`).

### Round 27 verification (performance)
- `cargo test --release -j 4 --no-fail-fast`: 2185 passed, 0 failed (two
  new tests). `cargo build --all-targets --all-features -j 4` and `cargo
  check --target x86_64-apple-darwin --all-targets -j 2` succeed with no new
  warnings (one pre-existing `unused_mut` in `trace_i16_core` removed).
  x86_64 (Rosetta) release run of the two new tests and the narrow-trace,
  saturation-column and banded-stat tests: 7 passed.
- Byte diffs against the HEAD build as listed above: identical apart from
  the SAM `@PG` line; the `-f 100` DAA files are identical.

## CI fixes (2026-12-29)

### CI fixes and SIMD level override

CI run of 459ae72 (Linux x86-64, musl, macOS Intel, Windows: AVX2 runners;
debug `cargo test --locked --all-targets`) failed four tests on x86 and the
macOS ARM64 job was cancelled after 15 minutes.

- **Central SIMD level (`src/util/simd.rs`).** `arch()` and the new
  crate-private predicates `sse2()`, `ssse3()`, `sse41()`, `avx2()`,
  `bmi2()`, `fma()`, `avx512bw()`, `neon()` are the only SIMD dispatch
  decisions in the crate: every `is_x86_feature_detected!` /
  `is_aarch64_feature_detected!` outside `simd.rs` (29 files) now calls them,
  and the AArch64 paths that called NEON kernels unconditionally ("NEON is
  mandatory") now check `neon()` and fall through to their scalar code
  (`data_structures`, `hamming`, `hamming_filter`, `parallel`, `sse_dist`,
  `ungapped_simd`, `scan_diags`, `banded_3frame_simd`, `tantan`,
  `simd::transpose`). Detection is lazy and cached (`OnceLock`); there is no
  init call and no level parameter anywhere.
  - **`DIAMOND_SIMD`** (testing knob, read once): `generic` | `sse4.1` |
    `avx2` on x86, `generic` | `neon` on ARM. It only lowers the level: each
    predicate is "CPU has the feature (runtime detection) AND the cap allows
    it", so a `#[target_feature]` kernel is still only called when the CPU
    has the feature. `avx2` also disables AVX-512; unknown values and other
    architectures' names are ignored. README "SIMD Support" documents it.
  - Compile-time baseline SIMD (the SSE2/NEON `I4` lane type of
    `stat_full.rs`, `cfg!(target_feature)` choices) is not runtime
    dispatched and stays on at `generic`; it is integer arithmetic with the
    same results.
  - Unit tests that exercise one specific kernel keep calling it when its
    predicate holds (they now also skip at a lowered level).
- **Public surface narrowed, nothing added.** `util::simd`,
  `masking::tantan_simd` (public `unsafe` `#[target_feature]` functions),
  `dp::swipe::{simd_score, simd_score8, simd_score8_portable,
  simd_score_portable, simd_endpoint, simd_trace, simd_trace_portable}` and
  `dp::swipe::banded_3frame_swipe::simd` are now `pub(crate)` (no user in
  `tests/`, `examples/`). Items only used by tests became `#[cfg(test)]`
  (`cpuid`, `transpose_32`, `transpose_offset*`,
  `endpoint_full_batch_avx2_i8/_i16`); the empty `dispatch_arch` stub was
  removed. Remaining public SIMD-named items are safe, arch-neutral APIs
  (`dp::simd_banded`, `dp::ungapped_simd`/`simd_ungapped`,
  `anchored::smith_waterman_simd`, benchmark tools).

Failures:

1. **`semi_global_i32_trace_matches_narrow_semi_global_tiers`** (all x86):
   the AVX2 tier merges runs of equal operations ((Match, 3)); the portable
   walk emits one entry per diagonal cell ((Match, 1) x 3). Same alignment;
   `traceback_hsp` expands Match/Substitution runs cell by cell, so the
   output is unaffected. The test now compares coalesced operations.
   *Not verified locally* (needs AVX2); by reading, the only difference in
   the CI message is the run encoding.
2. **`native_realign_..._lane_refills` "compact cbs0 1K default: bytes
   differ"** (AVX2 hosts): not an AVX2 bug. With several member blocks the
   port's `BinaryHeap` merge (round 23 "no C++ library emulation") keeps
   rows of one centroid that tie on the key in block order; upstream gives
   libc++ heap order. arm64 Rust differs from arm64 upstream identically; the
   non-AVX2 branch of the test compared sorted rows, hiding it. Split-block
   runs (`-M 1K`/`16K`) now compare sorted rows on every host (the accepted
   round-23 difference); single-block runs compare exact bytes on every host.
3. **`realign_rows_with_int32_traceback_keep_upstream_order`** (AVX2 hosts):
   upstream's full-matrix output order is the completion order of its
   refilling lanes, which depends on its build's vector width (32/16 lanes
   with AVX2, 16/8 with SSE4.1/NEON); the port replayed the width of the
   host. The snapshot is from upstream arm64. **Decision:** the order model
   is now fixed at the 128-bit lane counts (`ORDER_CHANNELS = [16, 8, 1]`
   in `dp/swipe.rs`, used by `full_matrix_output_order` and by the
   non-PARALLEL task ranges of `swipe_threads_with_config`), so output no
   longer depends on the host CPU or `DIAMOND_SIMD`. Output changes only on
   AVX2 hosts (member/target order of full-matrix runs, i.e. realign and
   `--ext full`, now equals upstream SSE4.1/NEON order instead of upstream
   AVX2 order); arm64 and SSE4.1 hosts are unchanged. The kernels stay as
   wide as before (results do not depend on lane assignment); the PARALLEL
   fetch size on AVX2 keeps one 32/16-lane batch per fetch.
   `tests/data/realign/dynamic.cbs{0,1}.16G.*` were regenerated with the
   pinned upstream built for arm64 (the AVX2 snapshots differed only in
   member order; compact 16G and all split-block snapshots are identical for
   both builds). The AVX2 order logic is gone, so by construction AVX2 hosts
   give the arm64 bytes; *verified* at the SSE4.1 (Rosetta) and NEON levels,
   AVX2 itself *needs CI*.
4. **`daa_stdout_accepts_dev_null`** (Linux debug): "attempt to subtract
   with overflow" in `data/daa.rs::terminate_aln_block`: Linux /dev/null
   reports position 0 (macOS keeps an offset), so `tell() - header sizes`
   underflowed (upstream's unsigned arithmetic wraps; the device discards
   the header). Now `saturating_sub`. Regression test
   `terminating_on_a_positionless_device_does_not_underflow` (a Write+Seek
   sink that always reports 0) fails before the fix on every host. The
   Linux CLI test itself *needs CI*.

- **Generic level gives the same output.** With no SWIPE kernel (generic
  level, or architectures without kernels), the scalar fallbacks of
  `dp/swipe.rs` used to be local-only and never promoted, so
  `DIAMOND_SIMD=generic` gave local alignments for `--ext global`, other
  realign `stats` orders and failing tests. Now:
  - `fallback_sw_range` / `fallback_sw_score`: semi-global targets take
    `simd_trace_narrow_portable::trace_semi_global_i32` (the exact 32-bit
    semi-global recurrence that the narrow semi-global tiers reproduce), and
    local targets the local recurrence as before.
  - `fallback_saturates`: a fallback score at or above the lane limit
    (255/65535 local, 127/32767 semi-global) sends the target to the next
    bin, as a saturated kernel lane does. This applies only when no SWIPE
    kernel exists (`no_swipe_kernels`); SIMD hosts are unchanged.
  - `portable_narrow_kernel_selected` is also true when no narrow trace
    kernel exists, and traceback chunks then take the scalar lane plan
    (`scalar_lane_plan`, the model of the portable kernel's tier rules), so
    full-matrix lanes are promoted, and statistics are computed, as on
    SSE4.1/NEON hosts.
  - Kernel unit tests return early (or skip their "kernel ran N times"
    assertions) when their kernel is unavailable at the current level.
  - Generic is a test level: it is much slower (e.g. 143 s vs 3 s for a
    `--swipe` run).
- **Verification (arm64 host, Rosetta for x86_64):**
  - `cargo test --release -j 4 --no-fail-fast`: 2187 passed, 0 failed at the
    default (NEON) level and with `DIAMOND_SIMD=generic` (before the fallback
    work, generic had 26 failures).
  - `cargo build --all-targets --all-features -j 4` and
    `cargo check --target x86_64-apple-darwin --all-targets -j 2` are clean
    (no new warnings).
  - Level diff (release binary, `-p 4`): 76 CLI cases from the earlier
    performance and fix rounds (blastp, all sensitivities, `--ext full` and
    `global`, `--swipe`, long queries, cbs modes 0-4, blastx, clustering,
    realign, tantan soft-masking), at `neon` and `generic`. All outputs are
    byte-identical (SAM apart from `@PG`; the DAA file too). The 9 remaining
    cases use a removed experimental option and fail the same way at both
    levels. The same 76 cases with the new binary against a HEAD (d093656)
    build at the default NEON level are byte-identical, so SIMD hosts other
    than AVX2 see no output change.
  - x86_64 release under Rosetta (SSE4.1, no AVX2), final code: 2221
    passed, 0 failed at the default level and with `DIAMOND_SIMD=generic`.
  - Debug `cargo test -j 4` on arm64, final code: 2188 passed, 0 failed at
    the default level and with `DIAMOND_SIMD=generic`.
  - Debug `cargo test` on arm64 found one more latent overflow, in the test
    `banded_stat_target_matches_narrow_traceback_tiers`:
    `(next() % 241) as i8 - 120` overflows in debug builds when the cast
    wraps. It is now `((next() % 241) as i32 - 120) as i8`, which gives the
    same values the release build computed. CI never saw it because the test
    returns early on AVX2 hosts; the new `DIAMOND_SIMD=sse4.1` CI level would
    have hit it.
- **macOS ARM64 cancelled after 15 min:** the debug suite with opt-level 0
  is slow. CI sets `CARGO_PROFILE_DEV_OPT_LEVEL=1` /
  `CARGO_PROFILE_TEST_OPT_LEVEL=1` (debug assertions and overflow checks
  stay on) and an explicit `timeout-minutes` per job (180 native, 120 musl).
  Cargo.toml profiles are unchanged (local builds unaffected).
- **CI levels:** the Linux x86-64 job runs the whole suite again with
  `DIAMOND_SIMD=sse4.1` and `generic` (plus `avx2` when the runner has
  AVX-512), and once with `--release` (LTO off, 16 codegen units, for build
  time). musl now uses `--no-fail-fast`.
- **Windows x86-64** (same run, not part of this task): 18 integration tests
  fail, mostly on CRLF line ends in text output compared with `\n`
  snapshots (e.g. `blastx_band_uses_frame_zero_length`,
  `clustering_cleans_blank_and_space_led_titles`), plus
  `daa_stdout_refuses_append_mode_and_non_zero_offset` and help-text
  checks. Open.

### Round 28 performance (very-sensitive)
Goal: `long_q --very-sensitive` (round 27: 1.28 s vs upstream 1.07 s at
`-p 1`), plus a check of ind `--very-sensitive`, `--ultra-sensitive` and
short proteins. Profiled with `sample` (1 ms) on the release builds of
the base d093656, upstream 2.1.24 and the work in progress.

- **Finding.** On long_q `--very-sensitive` the port spent 762 samples in
  the scalar banded statistics kernel `stat_full::stat_banded_sw` (360 for
  the forward identities/length pass, 360 for the reversed mismatches/gap
  openings pass) and 175 in the word endpoint kernel. Upstream runs the same
  work as `BandedSwipe::swipe<ScoreVector<short>>` with `ForwardCell`/
  `BackwardCell` (164 + 164 samples) and `swipe<int>` (59 + 55), plus 215
  for the score-only passes. A per-target trace showed 72 targets (17-10 kaa
  queries against equally long subjects, bands of ~330 diagonals, batches
  of 3, word tier and 3 in the 32-bit tier), ~440 M cells at ~1.6 ns per
  cell: the scalar recurrence is latency bound by the vertical gap chain.
- **Fix: wavefront banded kernel (`banded_wave_impl`).** For bands of at
  least 64 diagonals that fit in the query, `stat_banded_sw` (all three
  cell kinds: none / forward / backward) runs one subject on the four i32
  lanes of the existing `stat_full` lane type (NEON on AArch64, SSE2 on
  x86, arrays elsewhere): the band diagonals are split into four blocks and
  lane `b` computes block `b` of column `t - b` at step `t`. The vertical
  gap and the running column maximum (value, row, statistics) pass from
  block to block by a lane shift; the horizontal gap the last row of a block
  needs (the first diagonal of the next block in the previous column) is
  computed by the next lane in its first row of the same step and passed
  down by a lane shift. Columns with every lane block inside the matrix and
  the band run without masks (the last lane's 0-3 padding diagonals mask
  only the last rows); edge columns mask the lanes so that masked cells
  keep their stored values and pass on a fresh vertical gap, i.e. every
  lane block holds exactly what the scalar band holds at that point. The
  arithmetic is the scalar kernel's (i32, same tie rules), so score, end
  cell and statistics are identical; the scalar kernel remains for narrow
  bands and is the test reference.
- The substitution scores come from a query profile per raw subject letter
  (`i16`: score doubled plus the identity bit, so the identity needs no
  second gather); it is built on demand and reused for the next target with
  the same query, table and bias (compared by content, so it cannot be
  stale); a target matrix gets its own. A score outside `±2^14` (not
  produced by the built-in matrices, biases or scales) takes the scalar
  kernel. Memory: ~2 bytes x query length per distinct subject letter, kept
  in the per-thread `BandScratch` (max RSS +0-3 MB on the long-protein
  cases).
- Side effect: the 32-bit score-only fallback of banded local targets
  (`banded_sw_cbs_score` -> `stat_banded_sw` without statistics) uses the
  same kernel, which speeds up long-protein default runs (ind2, long_q).
- Not changed: short-protein runs (q200, short_q) do not reach this kernel
  (seeding dominates their profiles); the `-p 1` differences there are
  within noise (6 alternating q200 `--ultra-sensitive` runs: 3.24-3.36 s
  for both builds).
- Test: `stat_full::band_tests::wavefront_banded_kernel_matches_scalar_banded_kernel`
  (240 random cases x 3 cell kinds: bands inside the matrix and crossing
  its edges, widths with and without padding diagonals, related and random
  subjects, query bias, target matrices, byte and 32-bit tables, other gap
  penalties, raw letters with high bits; against the scalar kernels and the
  2-D reference). A mutation (dropping the block hand-off) makes it fail.
  The `stat_full` tests also pass on x86_64 (Rosetta, SSE2, debug build).
- Output is byte-identical to the d093656 build on `work/fix43/cases.txt`,
  `cases2.txt`, `cases3.txt`, `cases5.txt` at `-p 1` and `cases_p2.txt`,
  `cases3.txt`, `cases5.txt` at `-p 2` (round 27's lists plus long-protein
  `--more/--very/--ultra-sensitive` with all fields, BLOSUM45/80, other gap
  penalties, CBS 2-4, `--band`, ind `--ultra-sensitive`, short proteins);
  only the SAM `@PG CL:` line differs (output path), the `-f 100` DAA files
  are identical, and the `--max-swipe-dp` cases are rejected by both builds.
- Measurements (user+sys CPU / max RSS, `-p 1` unless noted; before = the
  d093656 build, upstream = the 2.1.24 C++ build, run together on a busy
  machine (load 15-19), so absolute times are higher than round 27's; two
  or three runs each, the lower shown; outputs identical in all three;
  `work/fix43/results.txt`):

  | case | before | after | upstream |
  |---|---|---|---|
  | long_q `--very-sensitive` | 1.28 s / 25 MB | 0.79 s / 25 MB | 1.07 s / 27 MB |
  | long_q `--very-sensitive -p 2` | 1.71 s / 30 MB | 1.05 s / 31 MB | 2.32 s / 40 MB |
  | long_q `--ultra-sensitive` | 2.35 s / 29 MB | 1.87 s / 29 MB | 2.44 s / 30 MB |
  | long_q default | 0.72 s / 18 MB | 0.41 s / 23 MB | 0.69 s / 24 MB |
  | ind `--very-sensitive` | 1.43 s / 20 MB | 0.81 s / 22 MB | 1.54 s / 20 MB |
  | ind `--ultra-sensitive` | 2.12 s / 22 MB | 1.43 s / 23 MB | 2.58 s / 26 MB |
  | ind2 default | 12.2 s / 20 MB | 6.4 s / 21 MB | 12.2 s / 17 MB |
  | short_q `--very-sensitive` | 0.85 s / 63 MB | 0.83 s / 62 MB | 1.04 s / 57 MB |
  | q200 `--very-sensitive` | 0.79 s / 49 MB | 0.81 s / 48 MB | 0.94 s / 50 MB |
  | q200 `--ultra-sensitive` | 2.95 s / 52 MB | 3.27 s / 54 MB | 3.86 s / 58 MB |

  (q200 `--ultra-sensitive`: see "Not changed" above; the first pair was
  an outlier.)

### Round 28 verification (performance)
- `cargo test --release -j 2 --no-fail-fast`: 2186 passed, 0 failed (one
  new test). `cargo build --all-targets --all-features -j 2` and `cargo
  check --target x86_64-apple-darwin --all-targets -j 2` succeed with no new
  warnings.

### Windows CI fixes
The Windows x86-64 (MSVC) job of the CI run of 459ae72 had 18 failing
tests. `.gitattributes` already keeps `tests/data/**` byte-exact
(`-text`), so no fixture was converted on checkout; every remaining cause
is below. Nothing changes on Unix.

- **Already fixed in 0602464** (failed on the other x86 hosts too):
  `semi_global_i32_trace_matches_narrow_semi_global_tiers` (AVX2 run
  encoding), `native_realign_matches_upstream_blocks_modes_fields_and_lane_refills`
  (split-block tie order) and the row order of
  `realign_rows_with_int32_traceback_keep_upstream_order` (`ORDER_CHANNELS`).
- **CRLF on standard output: test assumption, not a port bug.** Upstream's
  `OutputFile`/`FileSink` with an empty name writes to the CRT `stdout`,
  which MSVC opens in text mode (upstream never calls `_setmode`), so
  tabular, JSON, `getseq` and clustering output on stdout ends lines with
  `\r\n`; `cout` help text is the same. The port deliberately reproduces
  this (`OwnedCstdio::standard_output`, `util/io/console.rs`); named `-o`
  files ("wb") keep `\n`. The tests now pass their expected text through
  `tests/support/source_startup.rs` (`source_file_stdout_text` for
  FileSink stdout, `source_console_text` for help), as the older native
  suites already did: `json_output_is_valid_json`,
  `json_writes_null_for_non_finite_values_and_skips_headers`,
  `makedb_ends_title_at_nul_byte`, `ext_help_line_matches_upstream`,
  `blastx_band_uses_frame_zero_length`,
  `clustering_cleans_blank_and_space_led_titles`,
  `frameshift_hsp_length_is_the_same_in_blocked_and_view_output`,
  `realign_on_dmnd_ignores_stored_seg_mask_bit`,
  `realign_rows_with_int32_traceback_keep_upstream_order`,
  `soft_tantan_seed_mask_extension_per_shape`,
  `self_cluster_ungapped_filter_masks_target_letters`,
  `cluster_masking_seg_keeps_hard_mask_in_self_search`,
  `lin_stage1_sketch_tie_order_keeps_sequence_order`.
- **`daa_stdout_refuses_append_mode_and_non_zero_offset`: real gap.** On
  Windows the append check only looked at the position, so an empty file
  opened append-only (`OpenOptions::append`, FILE_APPEND_DATA without
  FILE_WRITE_DATA) passed and the DAA header patch would have landed at the
  end (upstream writes such a corrupt file). `stdout_daa_state` now queries
  the handle's granted access (`NtQueryInformationFile`,
  `FileAccessInformation`; windows-sys feature `Wdk_Storage_FileSystem`,
  no new crate) and reports `Append`. cmd's `>>` (write access, positioned
  at the end) is still caught by the position check.
- **`interrupted_join_is_recoverable_and_bad_query_ids_are_errors`: real
  gap.** Worker liveness was not probed off Unix (every owner counted as
  running), so the interrupted-join/chunk warnings never appeared on
  Windows. `run::multiprocessing` now has Windows `local_host_name` (the
  same `HOSTNAME`/`COMPUTERNAME`/`localhost` host as the worker id, shared
  as `parallelizer::native_host_name`) and `process_alive` (`OpenProcess`
  + `GetExitCodeProcess == STILL_ACTIVE`; an id that cannot be opened for
  another reason than ERROR_INVALID_PARAMETER counts as alive). The unit
  test uses pid 4 (System) as its live process on Windows. Windows manifest
  job ids now carry the host name too (an opaque token).
- **`scale_probabilities_state_and_rng_match_fixture`: libm difference,
  accepted.** `asymmetric3.transpose` lambda was 2 ULP off: `f64::exp`/`ln`
  come from the MSVC runtime, and the tantan bisection's final bits follow
  them. Per the "no C++ library emulation" policy this is not emulated; on
  Windows only, lambda and probabilities are compared to a relative 1e-10
  (bad state and RNG continuation stay exact); other targets keep exact
  bits.
- **Verification.** `cargo check --target x86_64-pc-windows-msvc
  --all-targets` type-checks locally (C build scripts stubbed with a no-op
  compiler, scratch `work/fix44/fakecc.sh`); no new warnings. Runtime
  behaviour of every Windows fix (CRLF expectations, append-only detection,
  liveness probe, libm tolerance) is verified only by CI.

### SIMD structure evaluation

Owner requirements: runtime detection in one binary, `fearless_simd` if suited
or else kernels generic over a level, no SIMD in public APIs, minimal public
surface, identical output at every level. Full write-up (op inventory per
kernel family, fearless_simd evaluation, migration order, risks, benchmarks):
`work/simd-eval/RECOMMENDATION.md`.

- **Decision: crate-private level tokens, not `fearless_simd`.**
  `src/util/simd/level.rs`: `SimdLevel` (zero-sized `Neon`, `Sse41`, `Avx2`
  tokens that exist only after detection through the `util::simd`
  predicates, so `DIAMOND_SIMD` applies; `Portable<N>` scalar reference) with
  `#[inline(always)]` lane-wise ops, one `#[target_feature]` trampoline per
  level (`vectorize`), and `dispatch` (cached best level). Kernels implement
  `SimdKernel::run<L>` once. fearless_simd 1.4.0 covers nearly all ops and
  matched raw NEON codegen (+3%), but its levels differ from DIAMOND's
  (SSE4.2+POPCNT tier, AVX-512 tier, no aarch64 fallback without a feature;
  SSE4.1-only CPUs drop to SSE2 with scalar byte shuffles), its fast ops are
  implementation-defined outside their domain (identical output needs the
  `*_precise` variants: +8-10% on the SSE 32-entry lookup), and the
  DIAMOND-specific instruction tricks would need its `kernel!` escape hatch,
  i.e. per-level code again.
- **Prototype: `dp/ungapped_simd.rs` and `dp/scan_diags.rs`.** Their AVX2,
  SSE4.1 and NEON copies are one generic kernel each; blastp's
  `UNGAPPED_*` const dispatch became `run_ungapped_kernel_at::<Avx2/Sse41>`
  (token via `assume_supported`, selected once per run as before). The
  `pub(crate) unsafe` `window_ungapped_best_into_{avx2,sse41}` are replaced
  by the safe `window_ungapped_best_into_level`. Non-test lines:
  ungapped 496 -> 263, scan_diags 366 -> 252; `unsafe` in both files 23 -> 0;
  `level.rs` adds 538. The generic level now runs the same kernel
  (`Portable<16>`), same results. The 16-lane transposes read from an offset
  (no per-block row-slice array; it cost 15% cycles). The final partial
  block is transposed whenever the slices are long enough (upstream's
  padded behaviour), also on SSE4.1/NEON.
- **Fixed: `--stop-match-score` in the split score tables.**
  `build_i8_scores` wrote the stop/stop override to slot 24*32+24 in the
  16-column `matrix8_low/high` and `matrix8u_low/high` tables (upstream
  score_matrix.h:45-46): the wrong letter (letter 8 of the low table's upper
  half; letter 24 of the high table left at the matrix score) and unbiased in
  the biased tables. The AVX2 kernels and the NEON/SSE4.1 SWIPE pair kernels
  (which mirror the AVX2 profile) read them, so `*`/`*` scored differently
  from the 32-bit matrix: arm64 `--stop-match-score 10`, q0/t0_1 score 806
  (NEON) vs 977 (`DIAMOND_SIMD=generic`, upstream 2.1.24 arm64). Now the
  biased override goes to every column holding letter 24; NEON output equals
  generic and upstream (`work/simd-eval/stop/`). UPSTREAM_BUGS.md entry
  added (upstream AVX2 not reproducible locally). Default
  `--stop-match-score 1` is unaffected.
- **Not verified locally:** the AVX2 ops (no AVX2 here or under Rosetta);
  `every_available_level_matches_portable` and the per-family level tests
  run them on AVX2 CI. The AVX2 `lookup32_i8` broadcasts the halves of
  `matrix8` instead of loading `matrix8_low/high` (equal after the fix).
- Tests: `util::simd::level::tests::*` (each detected level against
  `Portable`), `ungapped_simd::tests::every_level_matches_scalar_for_all_batch_sizes_and_masked_letters`
  and `scan_diags::tests::every_level_matches_saturating_reference` (both
  include `Portable<32>`, the AVX2 lane layout), `score_matrix::tests::stop_match_score_reaches_every_stop_slot_of_the_split_tables`;
  they replace the per-kernel avx2/sse41/neon tests.
- Measurements (min of alternating runs on a machine at load 25-30;
  `/usr/bin/time -l` cycles for the micro-benchmarks): arm64 NEON ungapped
  window 40 / 64: -37% / -14% cycles, scan_diags128 equal; Rosetta SSE4.1
  -28% / -7%, scan_diags +1.5%. blastp `-p 1` (q2000/q200/long vs
  `perf-memory/d`): arm64 and x86 within +-1.5% except x86 `--sensitive`
  3.85 s -> 3.61 s; outputs identical old vs new, and NEON = SSE4.1 =
  generic for every case.
- Verification: `cargo test --release -j 2 --no-fail-fast` 2192 passed, 0
  failed; Rosetta `cargo test --release --target x86_64-apple-darwin --lib`
  2051 passed; `DIAMOND_SIMD=generic` subsets pass on both;
  `cargo build --all-targets --all-features -j 2` and `cargo check --target
  x86_64-apple-darwin --all-targets -j 2` succeed with no new warnings.

### SIMD migration round 1

Family: small DP kernels and the score profile (`src/dp/` outside `swipe/`).
Inventory (`#[target_feature]` / `std::arch` under `src/dp/`, excluding
`swipe/` and the converted prototype): `score_profile.rs` (AVX2 and SSSE3
`make_profile8/16`), `anchored.rs` (AVX2 eight-lane anchored recurrence),
`simd_banded.rs` (x86_64 SSE4.1 anti-diagonal kernel). No other file in the
family uses intrinsics.

- **`level.rs` ops added:** `store_i8_as_i16` (sign-extending store) and an
  `i32` vector (`I32`, `I32_LANES`: 4 on NEON/SSE4.1, 8 on AVX2, `N / 4` for
  `Portable<N>`) with `splat/load/store/add/sub/max/select_i32`
  (wrapping add/sub; `select_i32` is a bit select, `and/andnot/or` on x86 so
  it is defined for every mask), plus `best_i32_lanes()`. `Portable<N>`
  stores `MAX_I32_LANES` values and uses the first `N / 4` (a `[i32; N / 4]`
  type needs generic const expressions).
- **Score profile:** one `ProfileRows` kernel (`lookup32_i8` of the
  `matrix8` row, saturating CBS, final partial vector from zero-padded
  copies) replaces the AVX2 and SSSE3 copies; NEON and generic used the
  scalar loop before and now run the kernel. `i16` profiles are widened per
  vector instead of built as `i8` and converted. The upstream AVX2 rule
  that CBS skips the ambiguous rows (`l >= TRUE_AA`) is unchanged: it still
  follows `arch()` (the host's upstream build tier), passed to the kernel as
  `skip_ambiguous_cbs`, so every SIMD level builds the same profile for a
  given host and output is unchanged at every `DIAMOND_SIMD` setting. This
  is the remaining host-dependent behaviour of this family (inherited from
  upstream, see the `make_profile` comment); unifying it would change
  AVX2 or non-AVX2 output and is left to the owner.
- **Anchored recurrence:** one `AnchoredLanes` kernel (one target per `i32`
  lane, per-lane gap penalties and subject letters hoisted out of the cell
  loop, redundant per-column fills dropped) replaces the AVX2 code. With
  four lanes it measured 11% slower than the scalar recurrence on NEON (the
  per-lane substitution gather dominates; a column-buffer variant was 17%
  slower), so `smith_waterman_simd_profiled` uses the kernel only when the
  best level has eight `i32` lanes (AVX2, as before) and the scalar
  recurrence otherwise (as before). The CLI reaches it only on AVX2
  (`--anchored-swipe` requires AVX2, as upstream).
- **`simd_banded_score`:** the SSE4.1 anti-diagonal kernel was slower than
  the scalar `banded_smith_waterman` it reproduced (Rosetta SSE4.1 66 vs
  49 us per 300 x 280 band of width 16; the level-generic version on NEON
  66 vs 35 us), so the kernel is removed and every level uses the scalar
  recurrence (same scores; the function has no callers in the crate).
- Counts (`git show HEAD:...` vs now; non-test = lines before
  `#[cfg(test)]`):

  | file | lines (non-test) before -> after | `unsafe` before -> after | `#[target_feature]` before -> after |
  |---|---|---|---|
  | `dp/score_profile.rs` | 561 (417) -> 485 (294) | 14 -> 0 | 6 -> 0 |
  | `dp/anchored.rs` | 546 (436) -> 611 (464) | 2 -> 0 | 1 -> 0 |
  | `dp/simd_banded.rs` | 242 (171) -> 109 (38) | 2 -> 0 | 1 -> 0 |
  | `util/simd/level.rs` | 673 (540) -> 1021 (788) | 41 -> 65 | 4 -> 4 |

  Kernel files: non-test 1024 -> 796 lines, `unsafe` 18 -> 0,
  `#[target_feature]` 8 -> 0; `level.rs` +248 non-test lines (eight ops at
  three vector levels plus `Portable`), its trampolines unchanged.
- Micro-benchmarks (user+sys seconds, min / median of 7 alternating runs, 5
  for generic; p8/p16: `make_profile8/16` of a 300-letter query with CBS,
  400k/300k calls; anch: `smith_waterman_simd` 16 targets 128 x 64 band,
  4000 calls; band: `simd_banded_score` 300 x 280 width 16, 30k calls;
  machine load 17-30):

  | kernel | arm64 NEON base -> new | arm64 generic | Rosetta SSE4.1 | Rosetta generic |
  |---|---|---|---|---|
  | p8 | 2.84 -> 0.51 (-82%) | 2.82 -> 1.13 (-60%) | 1.25 -> 1.27 (+1.6% min, -0.8% median) | 5.47 -> 2.23 (-59%) |
  | p16 | 2.14 -> 0.40 (-81%) | 2.13 -> 0.84 (-61%) | 1.73 -> 0.93 (-46%) | 4.06 -> 1.63 (-60%) |
  | anch | 1.51 -> 1.52 (+0.7%, same scalar code) | 1.42 -> 1.40 | 4.06 -> 4.08 (scalar both) | 4.08 -> 4.15 (scalar both) |
  | band | 1.24 -> 1.24 (scalar both) | 1.17 -> 1.18 | 2.44 -> 1.86 (-24%) | 1.87 -> 1.90 (scalar both) |

- CLI (`-p 1`, user+sys min / median of 7 alternating runs, x86-parity
  data: `clu.faa` vs `db.dmnd`, long `e1q` vs `e1db`, blastx `reads.fna`;
  upstream = 2.1.24 arm64):

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new (5 runs) |
  |---|---|---|---|---|
  | default | 0.16 / 0.18 | 0.16 / 0.18 | 0.23 / 0.24 | 0.22 -> 0.23 / 0.25 -> 0.24 |
  | `--sensitive` | 0.94 / 0.99 | 0.93 / 0.99 | 1.35 / 1.39 | 1.16 -> 1.11 / 1.24 -> 1.21 |
  | `--very-sensitive` | 0.55 / 0.61 | 0.56 / 0.58 | 0.63 / 0.66 | 0.72 -> 0.72 / 0.79 -> 0.79 |
  | `--ultra-sensitive` | 2.32 / 2.43 | 2.30 / 2.42 | 2.70 / 2.81 | 2.93 -> 2.94 / 3.50 -> 3.88 |
  | long `--ultra-sensitive` | 0.61 / 0.66 | 0.61 / 0.70 | 0.96 / 0.98 | 0.81 -> 0.80 / 0.91 -> 0.91 |
  | blastx `-F 15 --sensitive` | 0.66 / 0.74 | 0.66 / 0.73 | 0.89 / 0.90 | 0.89 -> 0.85 / 0.94 -> 0.94 |

  Profile construction is a small share of a search, so the CLI is flat
  (min within +-2% on arm64; the Rosetta medians are noise, minima within
  +-1.5% except the 0.2 s default case).
- Output: a 162-case CLI set (blastp fast..ultra-sensitive, `--ext
  full/global`, `--swipe`, `--anchored-swipe`, CBS 0-4, matrices, gaps,
  long 14-15k proteins with CBS and custom matrices, blastx incl. `-F 15`,
  cluster/linclust/deepclust, `-p 1` and `-p 2`) is byte-identical (outputs,
  stdout, return codes) between the pre-round build and this round at NEON
  and `DIAMOND_SIMD=generic`, and under Rosetta at SSE4.1 and generic; NEON
  = SSE4.1 = generic. (`--anchored-swipe` cases stop with the upstream
  "requires AVX2" error on these hosts. Rosetta generic blastx `--swipe -p 1`
  exceeds the 300 s case timeout; rerun with 1500 s it is identical in both
  builds and equal to NEON.)
- Tests: `score_profile::tests::every_level_matches_scalar_reference` (i8
  and i16, both CBS rules, all letter codes with the seed mask, lengths
  0-257) and `anchored::tests::every_level_matches_scalar_across_batches_and_bands`
  (blank targets, empty/negative bands, reverse targets, with and without
  profiles) run the kernels at `Portable<16>`, `Portable<32>` and every
  detected level; `level::tests` cover the new ops. They replace
  `randomized_x86_profiles_match_scalar_dispatch_semantics` and
  `anchored_simd_matches_scalar_across_batches_and_bands`.
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of the
  new ops (`store_i8_as_i16`, the `i32` ops), the AVX2 profile kernel
  (previously `matrix8_low/high`, now the `matrix8` row through
  `lookup32_i8`, equal since the stop-score fix), and the anchored kernel at
  eight lanes, which is the only level where it runs. `cargo check`/build
  for x86_64 compile them; the level tests above exercise them on AVX2 CI,
  and `Portable<32>` runs the eight-lane layout here.
- Verification: `cargo test --release -j 4 --no-fail-fast` 2193 passed, 0
  failed, and the same with `DIAMOND_SIMD=generic`; Rosetta `cargo test
  --release --target x86_64-apple-darwin --lib -j 2` 2051 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no warnings in the changed files.
- Left for later rounds: nothing else in this family. `banded_3frame`
  (round 2) and the `swipe/` kernels keep their own intrinsics.

### SIMD migration round 2

Family: banded 3-frame score-only SWIPE. Inventory: only
`dp/swipe/banded_3frame_simd.rs` uses intrinsics (AVX2 16 lanes, SSE2 8
lanes, NEON 8 lanes, three copies of one recurrence);
`dp/swipe/banded_3frame_swipe.rs` is the scalar facade and
`dp/banded_3frame.rs` the caller (`banded_3frame_score_only_simd`).

- **`level.rs` ops added:** an `i16` vector (`I16`, `I16_LANES`: 8 on
  NEON/SSE4.1, 16 on AVX2, `N / 2` for `Portable<N>`, which stores
  `MAX_I16_LANES` values like `I32`) with `splat/load/store`,
  saturating `adds/subs`, `max`, `and/or`, bit `select`, `gt/eq` (all ones
  or zero), `any_negative_i16` and `negative_lanes_i16` (bit k = sign of
  lane k; `packs` + `movemask` on x86, shift/`vaddv` on NEON), plus
  `best_i16_lanes()`.
- **One kernel (`ThreeFrameLanes`)** replaces the three copies; the round 26
  per-lane band mask (`BatchBand::own_row`, rows above a lane's own band
  held at H = 0, E = NEG) is unchanged. Entry points: `score_batch` and
  `native_lane_count` (`pub(crate)`; the old `pub` `score_batch_avx2/sse2/
  neon/simd` are gone, `LaneScore`/`BatchScores`/`Scratch` are
  `pub(crate)`). Layout changes that do not change results: one buffer for
  both columns with H and E interleaved per row (fewer pointer/length
  registers), query letters pre-coded per row (`NO_LETTER` past a shorter
  frame), the column buffers fully reset per batch (before, the current
  column kept the previous batch's values outside the rows it rewrites;
  they were never read), and end points recorded by iterating the set bits
  of the improvement mask (a per-lane unrolled loop made LLVM keep the end
  points in registers and spill the kernel's vectors: +20% on Rosetta).
- **Levels:** AVX2 16 lanes and NEON 8 as before; SSE4.1 replaces the SSE2
  tier (8 lanes, same ops; SSE2-only CPUs now use `Portable`); the generic
  level (`DIAMOND_SIMD=generic`, non-SIMD hosts) now runs the kernel at
  `Portable<16>` (8 lanes) instead of the scalar `i32` per-target path. The
  scalar path still serves the `i32` overflow retry and penalties outside
  the `i16` range. Since round 26 the SIMD and scalar paths give each
  target the same result, so the switch changes no output (checked below).
- **`Sse41` trampoline `#[inline(never)]`:** x86_64-apple-darwin's baseline
  includes SSE4.1, so the trampoline was inlined into the caller next to the
  `Portable` copy and measured 5-10% slower; on targets with an SSE2
  baseline (Linux, Windows) it cannot be inlined anyway, so this only makes
  macOS codegen match them. blastp CLI under Rosetta unchanged (below).
- Counts (`git show HEAD:...` vs now; non-test = lines before
  `#[cfg(test)]`):

  | file | lines (non-test) before -> after | `unsafe` before -> after | `#[target_feature]` before -> after |
  |---|---|---|---|
  | `dp/swipe/banded_3frame_simd.rs` | 1121 (927) -> 688 (443) | 8 -> 0 | 3 -> 0 |
  | `dp/swipe/banded_3frame_swipe.rs` | 177 (94) -> 177 (94) | 0 -> 0 | 0 -> 0 |
  | `dp/banded_3frame.rs` | 2236 (1911) -> 2230 (1905) | 0 -> 0 | 0 -> 0 |
  | `util/simd/level.rs` | 1021 (788) -> 1510 (1145) | 65 -> 104 | 4 -> 4 |

  `std::arch` references in the kernel file 69 -> 0.
- Micro-benchmarks (`work/simd2/mb_*`: `banded_3frame_swipe_worker`
  score-only, query frames of 1200 letters; b64: 64 targets of 300 letters,
  band 64, 500 calls; b16: band 16, 1000 calls; b400: 32 targets of 600,
  band 400, 100 calls; user+sys seconds, min / median of 7 alternating runs,
  5 for generic; machine load 20-40):

  | kernel | arm64 NEON base -> new | arm64 generic | Rosetta SSE4.1 | Rosetta generic |
  |---|---|---|---|---|
  | b64 | 1.07 -> 1.01 / 1.12 -> 1.14 | 3.95 -> 1.59 (-60%) | 1.40 -> 1.50 (+7.1%) / 1.44 -> 1.55 | 5.34 -> 1.64 (-69%) |
  | b16 | 0.81 -> 0.80 / 0.92 -> 0.93 | 2.35 -> 1.29 (-45%) | 1.15 -> 1.19 (+3.5%) / 1.19 -> 1.23 | 3.29 -> 1.38 (-58%) |
  | b400 | 0.71 -> 0.74 / 0.79 -> 0.81 | 4.27 -> 1.14 (-73%) | 0.96 -> 1.05 (+9.4%) / 1.00 -> 1.10 | 6.18 -> 1.17 (-81%) |

  An earlier, quieter NEON run: b64 0.98 -> 0.99, b16 0.79 -> 0.80, b400
  0.70 -> 0.69 (min). Generic is the scalar `i32` path before and the
  `Portable` kernel after.
- **Open: Rosetta SSE4.1 kernel +3.5-9.4%.** The vector code of the
  generated loop matches the old SSE2 kernel; the remaining difference is
  per-row slice bounds checks and register allocation of the out-of-line
  trampoline. Tried without gain: row iterators (`windows().step_by()`,
  `chunks_exact` triples; both slower), an out-of-line end-point update.
  Rosetta is not real x86 hardware and the CLI shows no difference (below);
  real SSE4.1/AVX2 timing is unverified until measured on x86.
- CLI (`-p 1`, user+sys min / median; arm64 7 runs, Rosetta 7 runs; long
  reads: `work/simd2/d/long.fna` 60 reads, `long2.fna` 300 reads of 1-9 kb
  back-translated from `x86-parity/d/db.faa` proteins with codon
  substitutions and frameshift indels, generator `work/simd2/gen.py`; db
  `x86-parity/d/db.dmnd`; upstream = 2.1.24 arm64):

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new |
  |---|---|---|---|---|
  | long `-F 15 --sensitive -k 1` | 0.86 / 0.92 | 0.85 / 0.96 | 1.23 / 1.36 | 1.39 -> 1.36 / 1.47 -> 1.53 |
  | long `-F 15 --ultra-sensitive` | 2.15 / 2.51 | 2.15 / 2.50 | 2.50 / 2.86 | 3.59 -> 3.54 / 4.03 -> 4.06 |
  | long2 `--long-reads` | 0.48 / 0.55 | 0.49 / 0.56 | 0.48 / 0.54 | 0.84 -> 0.85 / 0.91 -> 0.98 |
  | long2 `--long-reads --ultra-sensitive` | 5.77 / 6.34 | 5.75 / 6.51 | 6.37 / 7.81 | 10.72 -> 10.43 / 12.35 -> 12.49 |
  | long2 `--range-culling -F 15 --top 10` | 0.47 / 0.60 | 0.48 / 0.62 | 0.48 / 0.62 | 0.84 -> 0.83 / 0.96 -> 0.97 |
  | short reads `-F 15 --sensitive -k 1` | 0.57 / 0.64 | 0.57 / 0.70 | 0.78 / 0.90 | 0.92 -> 0.91 / 1.06 -> 1.04 |
  | blastp default | 0.15 / 0.18 | 0.14 / 0.18 | 0.20 / 0.23 | 0.25 -> 0.24 / 0.29 -> 0.30 |
  | blastp `--sensitive` | 0.80 / 0.97 | 0.80 / 0.99 | 1.20 / 1.34 | 1.26 -> 1.28 / 1.42 -> 1.50 |

  Minima within +-2% except 0.01 s steps; medians are noise at load 20-40
  (a first Rosetta run showed long2 ultra +18% min, the rerun -2.7%).
- Output: a 112-case CLI set (`work/simd2/cases.py`; blastx on the long
  reads with `-F 15` at all seven sensitivities with and without `-k 1`,
  `--long-reads` at all sensitivities, `-F` 1/10/15/20/30/100,
  `--range-culling` with `-k`/`--top`, `--top 5`, `--max-hsps 0`, gap
  penalties, BLOSUM45, PAM30, CBS 0/1, `--masking 0`, `--query-cover`,
  `--block-size`; 300-read sets with `--long-reads`/ultra and
  `--range-culling`; short reads incl. `-F 15`, `--long-reads`, `--ext
  full`; blastp default/sensitive/full/swipe; cluster; `-p 1` and `-p 2`)
  is byte-identical (outputs and return codes) between the pre-round build
  and this round at NEON and `DIAMOND_SIMD=generic`, and under Rosetta at
  SSE4.1 and generic; NEON = SSE4.1 = generic. A temporary trace build
  counted the kernel batches per case: 84 of the 112 cases reach the kernel
  (8-947 batches); the others are blastx without a score-only ranking stage
  (no `-k`/`--top` below the hit count), blastp and cluster.
- Tests: `banded_3frame_swipe::simd::tests::every_level_matches_scalar`
  (400 random batches in four shapes plus a band wider than `i16::MAX`
  rows, one scratch reused across batches, each lane against the per-target
  scalar kernel, at `Portable<16>`, `Portable<32>` and every detected
  level), `dispatch_matches_portable_and_saturates` (every lane reaches
  `i16::MAX`, overflow mask full, dispatched = portable of the same width),
  `rejects_batches_wider_than_the_level`; `level::tests` cover the `i16`
  ops (saturation edges, masks that are not all ones or zero, both
  `any_negative_i16` outcomes). They replace
  `randomized_simd_scores_and_endpoints_match_scalar`, `wide_band_matches_scalar`
  and `rejects_more_than_sixteen_lanes`.
- **Not verified locally (AVX2 CI only):** the AVX2 `i16` ops (notably
  `negative_lanes_i16`'s in-half packing) and the kernel at 16 lanes;
  `Portable<32>` runs the 16-lane layout here and `cargo check`/build
  compile the AVX2 code.
- Verification: `cargo test --release -j 4 --no-fail-fast` 2193 passed, 0
  failed, same with `DIAMOND_SIMD=generic`; Rosetta `cargo test --release
  --target x86_64-apple-darwin --lib -j 2` 2052 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no warnings in the changed files.
- Round 3 (byte-compare search kernels) is not small: 21 `#[target_feature]`
  functions over four files (`search/hamming.rs`, `hamming_filter.rs`,
  `hamming_all_vs_all.rs`, `sse_dist.rs`), per-pair kernels behind a
  const-generic dispatch plus AVX-512; left for its own round.

### CBS for ambiguous letters on every CPU

Owner decision: composition-based statistics corrections in the long score
profile (`dp/score_profile.rs`, `make_profile8/16`) apply to every row on
every CPU, the non-AVX2 rule, at all levels including AVX2; consistent with
the `ORDER_CHANNELS` decision (one full-matrix order for every level).

- Before: upstream's AVX2 specialization (`score_profile.cpp:52-69`, `if
  (cbs && l < TRUE_AA)`) skips the rows of the ambiguous letters (B, J, Z,
  X, `*`, `_`), its SSE4.1/NEON/generic builds do not, and the port
  followed the host tier (`arch()` AVX2/AVX-512 -> skip; round 1 kept this
  as `skip_ambiguous_cbs`). Now `ProfileRows` has no such flag and the
  `Arch` dependency is gone; the arithmetic (saturating byte add, then
  widening for `i16`) is unchanged.
- Effect: non-AVX2 hosts unchanged (they already applied CBS to every row).
  AVX2/AVX-512 hosts now build the same profile as every other host. The
  only CBS caller besides the `benchmark` tool is the gapped filter
  (`align/gapped_filter.rs`, per-query profiles with the query's CBS
  vector), so an AVX2 host's output can change
  only where a filter score through an ambiguous target letter crosses the
  cutoff. Measured from the other side: an arm64 build with the old AVX2 rule
  forced (`work/simd2/bin/diamond.avx2rule`, temporary) gave output identical
  to the every-row rule on all 126 cases of the set below that use CBS data
  or ambiguous letters and complete (CBS 0-4; 6% of the residues of query
  and database replaced by X/B/Z/J/`*`), so the change is rare in
  practice. Not verifiable locally: upstream AVX2 and the port on an
  AVX2 host (Rosetta has no AVX2).
- UPSTREAM_BUGS.md: new entry "Composition-based score corrections skip
  ambiguous letters only on AVX2 CPUs".
- Tests: `score_profile::tests::ambiguous_rows_get_cbs_at_every_level`
  (sequence with X, B, Z, J, `*`, `_` and ordinary letters, CBS on, i8 and
  i16, at `Portable<16>`, `Portable<32>`, every detected level and the
  dispatched level, against the scalar reference; every ambiguous row
  differs from the no-CBS profile),
  `test_cbs_byte_arithmetic_saturates_in_every_row` (replaces
  `test_cbs_byte_arithmetic_matches_both_cpp_dispatch_paths`), and
  `every_level_matches_scalar_reference` with the single rule.
- Output: a 228-case set (`work/simd2/cbs/cases.py`: blastp on the
  ambiguous-letter data with `--comp-based-stats` 0-4 x default,
  `--sensitive`, `--ultra-sensitive`, `--ext full`, `--swipe`, `--max-hsps
  0`; blastx with CBS 1 incl. `-F 15`; cluster; `-p 1`/`-p 2`; plus the
  162-case round 1 set incl. the long `e1`/`e2` proteins, which contain
  ambiguous letters, with CBS 0-4 and custom matrices) is byte-identical to
  the round 2 build at NEON, `DIAMOND_SIMD=generic` and Rosetta SSE4.1
  (NEON = generic = SSE4.1), and under Rosetta at generic (blastx `--swipe
  -p 1` exceeded the 300 s case timeout once; rerun with 1500 s it is
  identical).
- Verification: `cargo test --release -j 4 --no-fail-fast` 2194 passed, 0
  failed, same with `DIAMOND_SIMD=generic`; Rosetta `cargo test --release
  --target x86_64-apple-darwin --lib -j 2` 2053 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no warnings in the changed file.

### SIMD migration round 3

Family: byte-compare search kernels. Inventory (`#[target_feature]` under
`src/search/`): `hamming.rs` 9 (AVX2/SSE2/NEON fingerprint count and masked
load, AVX2 centre/position/slice compares), `sse_dist.rs` 8 (SSSE3/NEON
`reduce_seq`, `match_block_reduced`, NEON movemask, SSSE3 padded reduced
match, SSE2/NEON seed mask), `hamming_filter.rs` 3 (AVX2/SSE2/NEON pair
count) and `hamming_all_vs_all.rs` 1 (AVX2 tile); 21 in all, plus two
AVX-512BW inline-assembly kernels (no `#[target_feature]`). The per-pair
kernels were selected through `const KERNEL: u8` (`FP_SCALAR/SSE2/AVX2/
AVX512BW/NEON`) threaded through `parallel.rs`; the HitField stage-1 path
(`hamming::all_vs_all*`, the main blastp path) ran a feature test per pair.

- **`level.rs` ops added:** `eq_i8` (all ones or zero), `sub_i8`
  (wrapping), `sum_u8` (horizontal sum of the lanes as unsigned bytes:
  `psadbw` on x86, `uaddlv` on NEON) and `negative_lanes_i8` (movemask;
  NEON sums sign bits weighted 1..128 per half).
- **Fingerprints** (`hamming_all_vs_all.rs`): `load` puts the 48 bytes in
  `ceil(48 / I8_LANES)` vectors (three at 16 lanes; at 32 lanes bytes 0..32
  and an overlapping 16..48), `equal_count_loaded` counts equal lanes by
  subtracting the `eq_i8` masks (the overlap lanes masked off) and one
  `sum_u8`, which needs no `popcnt` (the old SSE2/AVX2 kernels' `count_ones`
  compiled without it). Kernels running whole loops inside one dispatch:
  `PassMasks` (upstream's four-query tile, now at every level; NEON and SSE
  used the per-pair path), `hamming::AllVsAllKernel` (the tile, self,
  mutual-cover and self-mutual-cover HitField loops, one dispatch per tile
  instead of a feature test per pair), `UpperTriangleRows` (the streaming
  self group, now computed in 64-row blocks of pass bits and then visited in
  the same row-major order), `MaskedEqualCount` (`match_positions` /
  `match_centers` interior windows, previously AVX2 only). Per-call
  `equal_count` remains for `FingerPrint::match_count` and the materialized
  filter. `FingerPrint::load` is a fixed-size masked copy that the compiler
  vectorizes at the baseline (a slice-iterator version was not vectorized
  and made `--ultra-sensitive` 7% slower before this was found).
- **`sse_dist.rs`:** `ReducedMatch` and `SeedMask` compute the whole mask
  (up to 64 positions) in one dispatch at the native width; a partial last
  block is read as an overlapping full vector ending at the readable span
  (`len`, or the 16-padded span of the `_padded` variants), lane by lane when
  the span is shorter than one vector. Lane rule `map8[q & 31] ==
  map8b[s & 31]` (upstream's SIMD builds); upstream's generic-build rule
  (`is_amino_acid` + `reduce`) is equal for every byte pair (test below), so
  the old partial-block scalar path is gone. `reduce_seq` and
  `match_block_reduced` keep their signatures (scalar / through
  `reduced_match`; no caller outside tests).
- **AVX-512BW stays an explicit path,** `hamming_all_vs_all::
  equal_count_avx512bw` (safe, returns `None` without AVX-512BW, inline
  assembly inside). It does not fit the level trait: a 64-lane level would
  implement every op of `SimdLevel` for one masked 48-byte compare, raise
  `MAX_I8_LANES` for every family, and `dispatch` would choose it for all
  kernels. Upstream's default build has no AVX-512 code and its stage-1
  dispatcher runs `ARCH_AVX2` there, so production stage 1 uses the AVX2
  level on AVX-512 CPUs (unchanged). Its only user is the materialized
  `retain_hamming_filter_sequence_set` (library API, not reached by the CLI),
  as before. The AVX-512 tile kernel (`all_vs_all_pass_masks_avx512bw`) was
  reachable only from tests and through `FP_AVX512BW`, which no caller
  dispatched, and is removed with the `FP_*` constants and the `const KERNEL` parameter.
- Counts (`git show HEAD:...` vs now; non-test = lines before the last
  `#[cfg(test)]`):

  | file | lines (non-test) before -> after | `unsafe` before -> after | `#[target_feature]` before -> after |
  |---|---|---|---|
  | `search/hamming.rs` | 1571 (1049) -> 1602 (924) | 19 -> 0 | 9 -> 0 |
  | `search/hamming_all_vs_all.rs` | 403 (304) -> 423 (232) | 8 -> 1 (the AVX-512 asm) | 1 -> 0 |
  | `search/hamming_filter.rs` | 1082 (832) -> 871 (589) | 15 -> 0 | 3 -> 0 |
  | `search/sse_dist.rs` | 574 (396) -> 426 (231) | 23 -> 0 | 8 -> 0 |
  | `search/parallel.rs` | 2483 (2188) -> 2421 (2126) | 0 -> 0 | 0 -> 0 |
  | `util/simd/level.rs` | 1510 (1145) -> 1642 (1257) | 104 -> 116 | 4 -> 4 |

  Kernel files: non-test 2581 -> 1976 lines, `unsafe` 65 -> 1,
  `#[target_feature]` 21 -> 0, `std::arch` intrinsics none left (only the
  `asm!`). `src/search/` has no `#[target_feature]` left.
- Micro-benchmarks (`work/simd3/mb_*`, public API; tile: `all_vs_all` 64 x 64,
  200k calls; small: 1-3 x 1-5 tiles, 30M; self: `all_vs_all_self` 40, 400k;
  lm: `reduced_match_padded` + `reduced_match` + `seed_mask_padded` +
  `match_positions`, 20M; load: `FingerPrint::load`, 100M; user+sys seconds,
  min of 7 alternating runs, 5 under Rosetta; load 3-5):

  | kernel | arm64 NEON base -> new | Rosetta SSE4.1 base -> new |
  |---|---|---|
  | tile | 0.68 -> 0.49 (-28%) | 5.22 -> 0.90 (-83%) |
  | small | 0.62 -> 0.32 (-48%) | 2.59 -> 0.52 (-80%) |
  | self | 0.35 -> 0.19 (-46%) | 2.00 -> 0.37 (-82%) |
  | lm | 0.42 -> 0.28 (-33%) | 0.67 -> 0.53 (-21%) |
  | load | 0.13 -> 0.12 | 0.28 -> 0.16 |

- CLI (`-p 1`, user+sys min / median; arm64 7 alternating runs, Rosetta 5;
  `work/simd3/d/qdb.faa`: 800 mutated (10-55%) and partly truncated copies
  of `x86-parity/d/db.faa` proteins vs `db.dmnd`; `cl.faa` = 800 db proteins
  plus those copies; upstream = 2.1.24 arm64, from a 9-round run with the
  same base build; load 3-5, the round-2 Rosetta runs still active):

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new |
  |---|---|---|---|---|
  | blastp `--fast` | 0.15 / 0.15 | 0.15 / 0.15 | 0.18 / 0.19 | 0.24 -> 0.24 / 0.24 -> 0.24 |
  | blastp default | 0.22 / 0.22 | 0.22 / 0.22 | 0.28 / 0.29 | 0.33 -> 0.33 / 0.34 -> 0.33 |
  | blastp `--sensitive` | 0.92 / 0.92 | 0.92 / 0.92 | 1.31 / 1.33 | 1.24 -> 1.22 / 1.25 -> 1.26 |
  | blastp `--ultra-sensitive` | 2.26 / 2.29 | 2.26 / 2.29 | 2.70 / 2.76 | 3.09 -> 3.02 / 3.13 -> 3.07 |
  | blastp `--iterate` | 1.11 / 1.12 | 1.12 / 1.12 | 1.76 / 1.77 | 1.73 -> 1.72 / 1.73 -> 1.73 |
  | blastp self (`clu.faa`) | 0.43 / 0.43 | 0.43 / 0.43 | 0.54 / 0.55 | 0.64 -> 0.63 / 0.64 -> 0.63 |
  | cluster | 0.93 / 0.94 | 0.89 / 0.90 | 0.73 / 0.74 | 1.19 -> 1.14 / 1.19 -> 1.16 |
  | linclust | 0.06 / 0.06 | 0.06 / 0.06 | 0.08 / 0.09 | 0.09 -> 0.09 / 0.09 -> 0.09 |
  | deepclust | 2.30 / 2.31 | 2.23 / 2.26 | 1.74 / 1.78 | 2.94 -> 2.86 / 3.00 -> 2.89 |
  | cluster `--cluster-steps sensitive` (`clu.faa`) | 0.92 / 0.92 | 0.91 / 0.92 | 0.81 / 0.83 | 1.27 -> 1.25 / 1.28 -> 1.25 |

  The byte compares are a small share of a search, so blastp is flat; the
  clustering workflows (streaming self groups) are 2-4% faster.
- Output: a 136-case CLI set (`work/simd3/cases.py`: blastp at all seven
  sensitivities on `qdb.faa` and `q.faa`, `--iterate` (default, `faster
  fast --very-sensitive`, ultra), `--linsearch`, `--lin-stage1`,
  `--sketch-size`, `--motif-masking 0/1`, `--masking 0`, `--tile-size
  64/16`, `--ext full`, `--max-hsps 0`, BLOSUM45, `--approx-id`, query and
  subject cover, `-k 1`, `--top`; blastp self search of `clu.faa` at three
  sensitivities; blastx incl. `-F 15`; long `e1` proteins; cluster (default,
  sensitive, ultra, four-step, approx-id/member-cover, `--mutual-cover`,
  `--kmer-ranking`), linclust (incl. `--approx-id 90`, member cover, mutual
  cover, kmer ranking), deepclust (incl. member and mutual cover) on
  `clu.faa` and `cl.faa`; all at `-p 1` and `-p 2`) is byte-identical
  (outputs, stdout, return codes) between the pre-round build and this round
  at NEON and `DIAMOND_SIMD=generic`, and under Rosetta at SSE4.1 and
  generic; NEON = SSE4.1 = generic.
- Tests: `hamming_all_vs_all::tests::every_level_matches_scalar` (every
  equal count 0..=48 with the differing bytes at every position incl. the
  AVX2 overlap, random pairs, tiles 0..=17 x {0..64} at six thresholds) and
  `dispatched_entry_points_match_scalar` (incl. the AVX-512 path where
  present), `hamming::tests::every_level_matches_scalar` (all four HitField
  loops and the masked compare against a scalar reference),
  `centers_and_positions_match_padded_fingerprint_reference` (every level,
  replaces the AVX2-only test), `sse_dist::tests::every_level_matches_scalar`
  (every letter code with and without the seed-mask bit, all lengths 0..=64,
  four readable spans) and `simd_lane_rule_equals_generic_rule_for_every_byte_pair`
  (default and a custom reduction), `hamming_filter::tests::self_group_visits_the_upper_triangle_row_major`
  (150 locations, several row blocks and words); all run at `Portable<16>`,
  `Portable<32>` and every detected level. `level::tests` cover the new ops.
  They replace the per-ISA x86/NEON kernel tests.
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of the
  four new ops and the kernels at 32 lanes on real AVX2 (`Portable<32>` runs
  the 32-lane layout, including the overlapping second fingerprint vector
  and the overlapping last mask block, here); the AVX-512BW path (no
  AVX-512 here or under Rosetta; unchanged assembly). AVX2 timing is
  unmeasured: the AVX2 pair count trades two `movemask` + software popcount
  for `vpand` + two `vpsubb` + `vpsadbw` and a fold; the left-most masks
  now use 32-byte blocks.
- Left as is: `util/data_structures.rs` (`contains_fingerprint` SSE2/NEON,
  `bit_vector_one_count_neon`) and the AVX2 multiversioned stage-2 loops in
  `commands/blastp.rs` are outside `src/search/` and not byte-compare
  kernels of this family. The round-2 Rosetta SSE4.1 3-frame gap (+3.5-9.4%
  micro, CLI flat) had no cheap fix in `level.rs`: the per-call kernels of
  this round run faster through the same out-of-line `Sse41` trampoline, so
  it stays as documented in round 2.
- Verification: `cargo test --release -j 4 --no-fail-fast` 2199 passed, 0
  failed, same with `DIAMOND_SIMD=generic`; Rosetta `cargo test --release
  --target x86_64-apple-darwin --lib -j 2` 2057 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no warnings in the changed files.

### SIMD migration round 4

Family: SWIPE score-only kernels. Inventory: `dp/swipe/simd_score.rs`
(AVX2 banded `i16` batch, the production 16-bit tier on AVX2 hosts, plus
an AVX2 full-matrix batch), `simd_score_portable.rs` (SSE4.1/NEON banded and
full-matrix `i16` with a per-lane profile gather), `simd_score8.rs` (AVX2
banded `i8`) and `simd_score8_portable.rs` (SSSE3/SSE4.1/NEON banded and
full-matrix `i8`); 44 `#[target_feature]` attributes (12 more as
`cfg_attr`), 75 `unsafe`, 269 `std::arch` lines. Dispatch in
`dp/swipe.rs`: byte tier for bins 0/3, word tier with promotion of
saturated lanes to the 32-bit bin, scalar `i32` fallback.

- **One kernel per tier, written over `SimdLevel`:** `simd_score::Banded16`
  and `simd_score8::Banded8` are ports of the AVX2 kernels (upstream
  `banded_swipe.h`, common moving band, STRICT_BAND row-segment masks,
  semi-global `keep` mask from round 9), at the native width: 16/32 lanes
  with AVX2, 8/16 with SSE4.1 or NEON. Both tiers return
  `simd_score::LaneScores` (`[i32; 32]` scores, `u32` overflow mask); the
  pair kernels' `banded_score_pair` returns it too. Byte-tier overflow is
  `best == i8::MAX` (local score >= 255 or semi-global >= 127), word tier
  `best == i16::MAX`, as before, so the same targets promote at every level.
  The word profile is the byte table widened (`widen_low_i8(lookup32_i8)`);
  `byte_table_holds_the_word_scores` checks that it equals the `i16` table
  for every letter pair of BLOSUM62/45, PAM30 and a custom stop score.
- **`level.rs` ops added:** `subs_i8` (saturating subtract;
  `vqsubq_s8`/`_mm_subs_epi8`/`_mm256_subs_epi8`) and `widen_low_i8` (the
  first `I16_LANES` bytes sign-extended; `vmovl_s8`, `_mm_cvtepi8_epi16`,
  `_mm256_cvtepi8_epi16`), and `has_vector_level()`.
- **Routing unchanged:** NEON and SSE4.1 (`banded_pair_native`) still try
  the round-5 pair kernels first and use the score kernel only for the
  batches the pair declines (lanes with empty bands, a word band wider
  than its row counter, other limits in `banded_score_pair`).
  AVX2 runs the score kernels, as before. Without a vector level (generic)
  SWIPE keeps the scalar `i32` kernel with `fallback_saturates`: running
  the `Portable<16>` kernels there made generic blastp 2-7% slower
  (`--comp-based-stats 0` +5-8%, long `e1` proteins `--very-sensitive`
  +7%), so the two call sites check `has_vector_level()`.
- **Removed dead code:** the full-matrix kernels (`score_full_batch_avx2`,
  `score_full_batch_portable_i16`, the `i8` full-matrix batches) and the
  `FULL_MATRIX` branches of both blocks: both blocks require
  `!FULL_MATRIX`, so none was reachable. `--swipe` and `--ext full` use the
  traceback/endpoint families, unchanged.
- **Byte-tier phantom cells (upstream behaviour, kept):** in local mode a
  byte lane past the end of its subject scores the hard-mask letter
  (upstream `TargetIterator`), plus the query position's composition bias.
  These cells stay at zero while the bias is below the hard-mask penalty
  (12 in BLOSUM62). The old SSE4.1/NEON byte kernel masked those lanes;
  the AVX2 kernel and upstream do not. With CBS biases of +-15 or more the
  two differed in a random test (old-vs-new comparison, below). The
  composition corrections of the built-in matrices stay within +-4, so no
  CLI output changed. The AVX2 semantics are kept, so AVX2 output and
  promotion stay as they were.
- Counts (`git show HEAD:...` vs now; non-test = lines before the last
  `#[cfg(test)]` / `#[cfg(all(test, ...))]`):

  | file | lines (non-test) before -> after | `unsafe` before -> after | `#[target_feature]` before -> after |
  |---|---|---|---|
  | `dp/swipe/simd_score.rs` | 905 (639) -> 809 (431) | 5 -> 0 | 3 -> 0 |
  | `dp/swipe/simd_score_portable.rs` | 1114 (767) -> removed | 23 -> 0 | 13 -> 0 |
  | `dp/swipe/simd_score8.rs` | 859 (569) -> 529 (311) | 10 -> 0 | 5 -> 0 |
  | `dp/swipe/simd_score8_portable.rs` | 931 (613) -> removed | 37 -> 0 | 23 (+12 `cfg_attr`) -> 0 |
  | `dp/swipe.rs` | 7133 (4492) -> 6991 (4358) | 1 -> 1 | 0 -> 0 |
  | `util/simd/level.rs` | 1642 (1257) -> 1701 (1310) | 116 -> 122 | 4 -> 4 |

  Kernel files: non-test 2588 -> 742 lines, `unsafe` 75 -> 0,
  `#[target_feature]` 44 (+12) -> 0, `std::arch` lines 269 -> 0.
- Micro-benchmark (`work/simd4/oldcmp`, a temporary test module holding the
  old portable kernels; query of 400 letters, 48 homologous targets in
  batches of the native width, local, user+sys seconds of the whole test
  binary, min of 7 alternating runs, 5 under Rosetta; arm64 3000 batches,
  Rosetta 1000). "old" is the old SSE4.1/NEON portable kernel, which ran
  only for batches the pair kernels declined. AVX2 had its own kernels,
  not measurable here:

  | kernel | arm64 NEON old -> new | Rosetta SSE4.1 old -> new |
  |---|---|---|
  | `i16` | 0.47 -> 0.10 | 0.29 -> 0.05 |
  | `i8` | 0.90 -> 0.09 | 0.40 -> 0.05 |
  | `i16` at `Portable<16>` | 0.14 | 0.06 |
  | `i8` at `Portable<16>` | 0.16 | 0.07 |

- CLI (`-p 1`, user+sys min / median; arm64 7 alternating runs with
  upstream 2.1.24 arm64, Rosetta 5, generic 7; `qdb.faa` vs `db.dmnd` as in
  round 3, `fs` = `-f 6 qseqid sseqid evalue bitscore score`, `e1` = long
  proteins at `--evalue 1000`; load 3-5):

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new | generic base -> new |
  |---|---|---|---|---|---|
  | blastp default | 0.22 / 0.23 | 0.22 / 0.23 | 0.29 / 0.30 | 0.34 -> 0.33 / 0.34 -> 0.34 | 0.27 -> 0.27 / 0.27 -> 0.27 |
  | blastp default `fs` | 0.21 / 0.22 | 0.21 / 0.22 | 0.28 / 0.29 | 0.30 -> 0.30 / 0.30 -> 0.30 | 0.38 -> 0.37 / 0.38 -> 0.37 |
  | blastp `--sensitive` `fs` | 0.87 / 0.90 | 0.87 / 0.91 | 1.27 / 1.31 | 1.14 -> 1.14 / 1.15 -> 1.15 | 0.92 -> 0.92 / 0.92 -> 0.92 |
  | blastp `--ultra-sensitive` | 2.31 / 2.39 | 2.30 / 2.41 | 2.82 / 2.94 | 3.06 -> 3.08 / 3.10 -> 3.13 | 2.76 -> 2.76 / 2.76 -> 2.76 |
  | blastp `--comp-based-stats 0` | 0.22 / 0.22 | 0.22 / 0.22 | 0.28 / 0.29 | 0.33 -> 0.33 / 0.33 -> 0.33 | 0.27 -> 0.26 / 0.27 -> 0.26 |
  | `e1` default | 0.06 / 0.07 | 0.06 / 0.06 | 0.09 / 0.09 | 0.09 -> 0.09 / 0.09 -> 0.09 | 0.07 -> 0.07 / 0.07 -> 0.07 |
  | `e1` `--very-sensitive` `fs` | 0.13 / 0.13 | 0.13 / 0.13 | 0.17 / 0.17 | 0.17 -> 0.17 / 0.17 -> 0.17 | 0.14 -> 0.14 / 0.14 -> 0.14 |
  | `q.faa` `--swipe` | 1.30 / 1.37 | 1.31 / 1.39 | 2.45 / 2.47 | 1.77 -> 1.76 / 1.77 -> 1.77 | (not run) |

  NEON and SSE4.1 take most batches through the unchanged pair kernels,
  so the CLI is flat there. The SSE4.1 timings are under Rosetta; AVX2
  timing is unmeasured.
- Old-vs-new kernel comparison (`oldcmp`, temporary, not committed): the
  old portable kernels and the new ones on random batches (homologous
  subjects, mixed, empty, negative and overhanging bands, hard-mask, `X`,
  `*` and seed-masked letters, CBS bias or none, local and semi-global), at
  NEON, `Portable<16>`, `Portable<32>` and the dispatcher. `i16`: 12000
  batches, 0 differences, including 88 with overflow. `i8`: 6000 batches
  with |bias| <= 12, 0 differences. Differences appear only at |bias| >= 15
  (phantom cells, above).
- Output: the 249-case CLI set (`work/simd4/cases.py`: blastp at seven
  sensitivities with full and score-only fields on `qdb.faa` and `q.faa`;
  `--swipe`, `--ext full`, `--ext global`, `--max-hsps 0`, `-k 1`, `--top`,
  BLOSUM45, PAM30, `--masking 0`; CBS 0-4 with banded, `--swipe` and
  `--ext full`; blastx incl. `-F 15`; long `e1`/`e2` proteins with default,
  `--ext full`, `--swipe`, `--very-sensitive` and `--ext global` at CBS 0/1/3
  and score-only fields; all at `-p 1` and `-p 2`). Twenty cases exit with
  an error in both builds (gap settings without statistics). The 68-case
  set `cases2.py` adds gap penalties 10/2, 9/1, 13/1, 7/2 (`--swipe`),
  BLOSUM45 15/2, and a +-127 custom matrix with `--gapopen 200 --gapextend
  20`, whose penalties are outside the byte tier's range, so the byte
  kernels decline those batches. Both sets are
  byte-identical (outputs, stdout, return codes) between the pre-round
  build and this round at NEON and under Rosetta at SSE4.1. At
  `DIAMOND_SIMD=generic` (arm64 and Rosetta) the sets without the
  full-matrix modes (`--swipe`, `--ext full`, `--ext global`; scalar DP
  there takes minutes per case, and the family does not serve them) are
  identical too: 149 + 40 cases.
  Before the `has_vector_level` gate, two temporary builds were also
  identical to the pre-round build on both sets: one forced the
  `Portable<32>` kernels at AVX2 batch sizes (32/16 lanes, no pair
  kernels), the other ran the NEON score kernels for every batch (pair
  kernels off). A generic build that ran the `Portable<16>` kernels was
  identical too.
  NEON = SSE4.1 on both sets. Generic differs from NEON only in the
  pre-existing ±127-matrix `--sensitive` cases, identically before and after
  this round. There NEON matches upstream arm64 (no hits) and generic
  reports hits; the cause is outside this family.
- Tests: `simd_score::tests::every_level_matches_scalar` and
  `simd_score8::tests::every_level_matches_scalar` (`Portable<16>`,
  `Portable<32>` and every detected level, against a `Portable` reference of
  the same width and exact `i32` local and semi-global scalar references,
  each lane also scored alone; byte tier: overflow exactly where the scalar
  score reaches the threshold), `dispatch_matches_portable*` (long queries
  saturating both tiers: 32767 / 127 semi-global, scores above 32767 local),
  `semi_global_does_not_clamp_each_cell_to_zero`,
  `seed_mask_is_lookup_only_metadata`,
  `profile_matches_the_matrix_for_every_letter`,
  `rejects_inputs_outside_the_kernel_contract`,
  `byte_table_holds_the_word_scores`; the `dp::swipe` family tests
  (`banded_score_pair_matches_portable_score_kernels`,
  `wide_band_score_pair_matches_portable_and_endpoint_kernels`, the
  as-if-alone tests) now use the new kernels. `level::tests` cover the new
  ops.
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of
  `subs_i8` and `widen_low_i8`, and both kernels on real AVX2. They are
  covered here by `Portable<32>` (same lane layout and batch sizes) and the
  forced-`Portable<32>` CLI build above. The AVX2 trampolines compile, and
  their disassembly (`work/simd4/avx2_b16.s`) shows an inner cell loop with
  no bounds checks or spills, close to the old kernel. AVX2 timing is
  unmeasured.
- Verification: `cargo test --release -j 4 --no-fail-fast` 2199 passed, 0
  failed, same with `DIAMOND_SIMD=generic`; Rosetta `cargo test --release
  --target x86_64-apple-darwin --lib -j 2` 2045 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no new warnings (the two `unreachable statement` warnings in
  `dp::swipe` tests are older).

### Gapped-filter diagonal scan saturates at every level

Found in round 4: with a +-127 custom matrix, `--gapopen 200 --gapextend
20 --sensitive` on the long `e1`/`e2` proteins, `DIAMOND_SIMD=generic`
reported 53 / 48 hits where NEON, SSE4.1 and upstream 2.1.24 arm64 report
none (identical before and after round 4).

- Cause: `dp/scan_diags.rs` (the gapped filter's `scan_diags64/128`)
  chose its arithmetic from `arch()`: saturating biased `i8` lanes
  (0..=255) on SSE4.1/AVX2/NEON as upstream's SIMD branches, unbounded
  `i32` on the generic level as upstream's generic `#else` branch. Windows
  whose diagonal score passes 255 therefore reached `diag_alignment` with
  different scores, and the stage-1/2 cutoffs kept other targets.
- Fix: every level uses the saturating SIMD arithmetic (the generic level
  runs the same kernel at `Portable<16>`); `ScanArithmetic` and the scalar
  accumulation are gone. Same rule as the CBS and `ORDER_CHANNELS`
  decisions: one behaviour at every level, equal to the production builds.
  UPSTREAM_BUGS.md: "Gapped-filter diagonal scores saturate at 255 only in
  SIMD builds". The non-fixed `scan_diags` (tests only) keeps upstream's
  AVX2/other `j0` rule.
- Test: `scan_diags::tests::dispatched_scans_saturate_like_the_cpp_simd_builds`
  (dispatched `scan_diags64/128` give 255 for a window whose unbounded
  score is above 255, equal to `Portable<16>`; it fails on the old code
  under `DIAMOND_SIMD=generic`).
- Output (`work/simd5`): the 68-case `cases2.py` set (gap penalties,
  BLOSUM45, the +-127 matrix with default, `--swipe`, `--ext full`,
  `--sensitive`, CBS 0/1) is byte-identical to the pre-fix build at NEON
  and under Rosetta at SSE4.1; at `DIAMOND_SIMD=generic` (arm64 and
  Rosetta; 40 cases without the full-matrix modes) it now equals NEON,
  including the 12 `--sensitive` +-127 cases (no hits, as upstream). The
  149 non-full-matrix cases of `cases.py` (blastp all sensitivities, CBS
  0-4, blastx, long proteins, custom matrices, clustering, `-p 1/2`) at
  generic are identical before and after and equal NEON.

### SIMD migration round 5

Family: SWIPE endpoint kernels. Inventory: `dp/swipe/simd_endpoint.rs`
(AVX2 banded and full-matrix `i8`/`i16` endpoint batches with row
tracking, the production endpoint path on AVX2 hosts), and
`simd_endpoint_pair.rs` (the 32/16-lane register-pair kernels for NEON and
SSE4.1: banded score-only and row-tracking, full matrix, the refilling
`full_many` of `--swipe` and its shared-counter streams from round 17);
16 `#[target_feature]` attributes, 118 `unsafe`, 300 `std::arch` lines.
Dispatch in `dp/swipe.rs` unchanged.

- **One kernel set, written over `SimdLevel`:** `pair::full_impl`,
  `pair::banded_impl` (`TRACK` const for upstream's `VectorRowCounter` /
  `DummyRowCounter`) and `pair::full_many_impl` are generic over the level,
  the lane type (`trait Lane` for `i8`/`i16`) and the register count `R`.
  `Vector<L, T, R>` holds `R` native registers; a batch is 32 byte / 16
  word lanes at every level (two 128-bit registers on NEON/SSE4.1/
  `Portable<16>`, one 256-bit on AVX2/`Portable<32>`), so the same lanes
  promote to the next tier at every level (C-2). The round-27
  single-register batching is kept: a `Batch` with no more targets than
  one register's lanes runs at `R = 1` (`force_pair` keeps the pair for
  tests). `Many` (refilling, shared-counter streams) always uses the full
  batch. Row scratch is `Row8([i8; 32])` / `Row16([i16; 16])`, 32-byte
  aligned, so the layout does not depend on the level.
- **Profiles:** the standard-matrix byte profile is the 32-entry
  `lookup32_i8` of upstream's split low/high tables; the word profile is
  the unsigned biased byte table looked up, widened (`widen_low_i8` /
  `widen_high_i8`), masked to the low byte and saturating-subtracted by the
  bias, as the AVX2 kernel did. Adjusted (CBS matrix) lanes use the
  gathered per-lane profile, as before.
- **`level.rs` ops added:** `select_eq_i8/i16` (`if a == b { x } else
  { y }`: `vbslq(vceqq)`, `blendv(cmpeq)`), `widen_high_i8`
  (`vmovl_high_s8`, `_mm_cvtepi8_epi16(unpackhi_epi64)`,
  `_mm256_cvtepi8_epi16(extracti128::<1>)`) and `profile_lookup32_i8`
  (default `lookup32_i8`; NEON overrides it with one two-register
  `vqtbl2q_s8`, which made the NEON `i16` banded batches 8-10% faster in
  the micro-benchmark than two one-register lookups; the other users keep
  `lookup32_i8`). `level::tests` cover all three.
- **Routing unchanged:** AVX2 hosts run the batched kernels (now the
  generic ones at `Avx2`; no refilling), NEON/SSE4.1 the pair kernels first
  with refilling and shared-counter streams (`banded_pair_native` =
  `has_vector_level() && !avx2()`), generic keeps the banded kernel at
  `Portable<16>` and the scalar full-matrix path (`endpoint_full_batch`
  returns `None` without a vector level; refilling off), as before.
  `endpoint_batch_avx2_i8/i16` and `endpoint_full_batch_avx2_*` lost the
  `avx2` in their names.
- **Removed:** the AVX2 kernels (`standard_profile_i8/16`, `full_i8/16_impl`,
  `endpoint_i8/16_impl`, `scores_decode_i8`), the per-arch `V8`/`V16`
  vector types and their NEON/SSE4.1 impls, and the file-reading
  `bench_full_many_files` test helper. `bench_full_many` and the new
  `bench_banded` stay as ignored micro-benchmarks.
- Counts (`git show 1a87ef3:...` vs now; non-test = lines before the test
  module):

  | file | lines (non-test) before -> after | `unsafe` before -> after | `target_feature` before -> after | `std::arch` lines before -> after |
  |---|---|---|---|---|
  | `dp/swipe/simd_endpoint.rs` | 3134 (1764) -> 1887 (570) | 26 -> 0 | 6 -> 0 | 151 -> 0 |
  | `dp/swipe/simd_endpoint_pair.rs` | 2300 (1955) -> 1833 (1474) | 92 -> 0 | 10 -> 0 | 149 -> 0 |
  | `dp/swipe.rs` | 6991 (4358) -> 6991 (4358) | 1 -> 1 | 0 -> 0 | 0 -> 0 |
  | `util/simd/level.rs` | 1701 (1310) -> 1840 (1436) | 122 -> 132 | 4 -> 4 | 3 -> 3 |

  Kernel files: non-test 3719 -> 2044 lines, `unsafe` 118 -> 0,
  `target_feature` 16 -> 0, `std::arch` lines 300 -> 0.
- Micro-benchmark (arm64 NEON, test binary of the pre-round tree with the
  same benchmark added vs this round; min / median / max of 7 alternating
  runs; `bench_banded`: query of 400 letters, 64 homologous targets, band
  48, 3000 batches, seconds; `bench_full_many`: Gcells/s, higher is
  better):

  | kernel | base | new |
  |---|---|---|
  | banded `i8` score-only, 32 lanes | 0.090 / 0.094 / 0.096 | 0.093 / 0.096 / 0.099 |
  | banded `i8` score-only, 12 lanes (one register) | 0.065 / 0.065 / 0.068 | 0.065 / 0.066 / 0.068 |
  | banded `i16` score-only, 16 lanes | 0.092 / 0.094 / 0.096 | 0.083 / 0.084 / 0.086 |
  | banded `i16` score-only, 6 lanes (one register) | 0.061 / 0.062 / 0.064 | 0.061 / 0.063 / 0.064 |
  | banded `i8` row-tracking, 32 lanes | 0.102 / 0.105 / 0.107 | 0.100 / 0.105 / 0.106 |
  | banded `i16` row-tracking, 16 lanes | 0.099 / 0.101 / 0.104 | 0.090 / 0.090 / 0.095 |
  | `full_many` `i8` | 14.1 / 17.2 / 17.2 | 15.5 / 17.1 / 17.1 |
  | `full_many` `i8` row-tracking | 15.3 / 16.9 / 16.9 | 14.3 / 16.6 / 16.7 |
  | `full_many` `i16` | 8.0 / 8.6 / 8.7 | 8.6 / 8.9 / 9.0 |
  | `full_many` `i16` row-tracking | 7.8 / 7.9 / 8.5 | 8.1 / 8.5 / 8.6 |

  Two changes came from profiling `--swipe`: the refill resets the lane in
  the score and gap rows with two loops (a chained iterator was slower),
  and `full_many` slices `cbs` to the query length (no bounds check in the
  row loop).
- CLI (user+sys min / median; arm64 7 alternating runs with upstream 2.1.24
  arm64, Rosetta SSE4.1 5, `DIAMOND_SIMD=generic` arm64 7; cases as in
  round 4, `e1_hi` = long proteins with the +-127 matrix, gaps 200/20;
  base = the gapped-filter fix commit):

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new | generic base -> new |
  |---|---|---|---|---|---|
  | blastp default | 0.22 / 0.22 | 0.22 / 0.22 | 0.28 / 0.29 | 0.35 / 0.37 -> 0.34 / 0.36 | 0.27 / 0.27 -> 0.26 / 0.28 |
  | blastp default `fs` | 0.21 / 0.21 | 0.21 / 0.21 | 0.27 / 0.27 | (not run) | (not run) |
  | blastp `--sensitive` `fs` | 0.86 / 0.87 | 0.86 / 0.87 | 1.26 / 1.27 | 1.14 / 1.24 -> 1.16 / 1.24 | 0.90 / 0.91 -> 0.90 / 0.91 |
  | blastp `--ultra-sensitive` | 2.29 / 2.29 | 2.29 / 2.29 | 2.81 / 2.82 | (not run) | (not run) |
  | blastp `--comp-based-stats 0` | 0.22 / 0.22 | 0.22 / 0.22 | 0.28 / 0.28 | 0.33 / 0.36 -> 0.33 / 0.36 | 0.27 / 0.28 -> 0.26 / 0.26 |
  | `e1` default | 0.06 / 0.06 | 0.06 / 0.06 | 0.08 / 0.09 | 0.09 / 0.10 -> 0.09 / 0.10 | 0.07 / 0.07 -> 0.07 / 0.07 |
  | `e1` `--very-sensitive` `fs` | 0.13 / 0.13 | 0.13 / 0.13 | 0.17 / 0.18 | 0.17 / 0.18 -> 0.17 / 0.18 | 0.14 / 0.14 -> 0.14 / 0.14 |
  | `e1` `--sensitive` | 0.18 / 0.18 | 0.18 / 0.18 | 0.32 / 0.33 | (not run) | (not run) |
  | `e1_hi` | 0.18 / 0.18 | 0.18 / 0.18 | 0.12 / 0.13 | 0.31 / 0.31 -> 0.30 / 0.32 | 0.18 / 0.19 -> 0.18 / 0.19 |
  | `q.faa` `--swipe` | 1.31 / 1.31 | 1.31 / 1.31 | 2.45 / 2.46 | 1.79 / 1.95 -> 1.79 / 1.96 | (not run) |
  | `q.faa` `--swipe -p 2 --comp-based-stats 0` | 1.32 / 1.33 | 1.33 / 1.35 | 2.47 / 2.48 | (not run) | (not run) |

  The `-p 2 --comp-based-stats 0` `--swipe` case is the only one above
  noise: +0.8% min, +1.5% median (15-round run: 1.34 / 1.36 -> 1.36 /
  1.38); `-p 1 --comp-based-stats 0` is +0.8%, `-p 2` with CBS 1 flat. Its
  inner cell loop disassembles to the same instructions as before (no
  spills); the rest is per-column overhead. Within the 2% budget. Upstream
  is faster only on `e1_hi`, as before this round (gap penalties outside
  the byte tier's range).
- Output (`work/simd5`): `cases.py` (249: blastp at seven sensitivities,
  `--swipe`, `--ext full/global`, CBS 0-4, blastx, long proteins, custom
  matrices, `-p 1/2`), `cases2.py` (68: gap penalties, BLOSUM45, the +-127
  matrix) and the new `cases3.py` (142, endpoint-focused: long `e1`/`e2`
  proteins with `--sensitive`, `--more-sensitive`, `--ultra-sensitive`,
  `-k 1`, `--max-hsps 0` with full, score-only and CBS fields; `--swipe`
  and `--sensitive` at CBS 2/4; +-127 (gaps 200/20) and +-50 (gaps 50/20)
  custom matrices with default, `--sensitive`, `--swipe`, `-k 1`; `q.faa`
  `--swipe` at CBS 0-4, `--sensitive`, `--ultra-sensitive`, `--ext
  global`; `-p 1` and `-p 2`) are byte-identical (outputs, stdout, return
  codes) to the pre-round build at NEON and under Rosetta at SSE4.1. At
  `DIAMOND_SIMD=generic` (arm64 and Rosetta) the cases without full-matrix
  modes (137 + 40 + 100 outputs) are identical to the pre-round build and
  to NEON; NEON = SSE4.1 on all three sets. The cases that exit with an
  error do so in both builds (gap settings without statistics; the +-50
  matrix with gaps 50/20 fails ALP).
- Tests: `pair::tests::every_level_matches_portable` (160 cases: BLOSUM62,
  BLOSUM62 with stop score 10, PAM30 and a +-127 custom matrix; standard,
  adjusted and +-127 adjusted `TargetMatrix` lanes; CBS none, +-4, +-30;
  banded and full; tracking on and off; pair forced or not; `full_many`;
  at `Portable<16>`, `Portable<32>` and every detected level, against
  `Portable<16>`), `shared_counter_streams_match_single_refilling_call`
  (per level), `batches_have_the_avx2_lane_counts_at_every_level`; the
  `simd_endpoint` tests run the dispatched kernels and every test level
  against the scalar oracle (`banded_kernels`,
  `pair_kernels_match_scalar_model_directly`, gap 300/2 promotion).
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of
  `select_eq_i8/i16` and `widen_high_i8`, and the generic kernels running
  at `Avx2` (they replace the old AVX2 kernels on AVX2 hosts). Covered here
  by `Portable<32>` (same lane layout and batch sizes) in the unit tests;
  the AVX2 trampolines compile. AVX2 timing is unmeasured.
- Verification: `cargo test --release -j 4 --no-fail-fast` 2200 passed, 0
  failed, same with `DIAMOND_SIMD=generic`; Rosetta `cargo test --release
  --target x86_64-apple-darwin --lib -j 2` 2046 passed (also with
  `DIAMOND_SIMD=generic`); `cargo build --all-targets --all-features -j 4`
  and `cargo check --target x86_64-apple-darwin --all-targets -j 2` succeed
  with no warnings in the changed files.

### SIMD migration round 6

Family: SWIPE traceback kernels. Inventory at 784d24a:
`dp/swipe/simd_trace_upstream.rs` (x86_64: the structural port of upstream's
AVX2 `banded_swipe.h` byte/word traceback with `Trace8`/`Trace16` matrices
and BMI2 packers; the narrow traceback tiers on AVX2 hosts),
`simd_trace_narrow.rs` (its AVX2 wrapper), `simd_trace_narrow_portable.rs`
(the 16/8-lane SSE4.1/NEON byte/word traceback, score-only adjusted-matrix
tiers, the scalar semi-global `i32` trace with checkpoints),
`simd_adjusted_narrow.rs` (AVX2 adjusted-matrix byte/word score tiers),
`simd_trace.rs` (AVX2 8-lane `i32` traceback and adjusted score) and
`simd_trace_portable.rs` (the same as SSE2/NEON register pairs); 109
`#[target_feature]`, 125 `unsafe`, 297 `std::arch` lines in non-test code.
Committed in two parts; the third family named in the prompt (the `I4`
lane type of `stat_full.rs` and its kernels) is not migrated (see the end).

**Part 1 (3077461): narrow traceback and adjusted narrow score tiers.**

- **One kernel, written over `SimdLevel`:** `simd_trace_narrow.rs` now holds
  `trace_core<L, T, SEMI>` (row tracking in word lanes, `clear_live_boundary`
  of round 25, unmasked full-lane columns and `rows_unmasked` of round 27,
  the recycled `TRACE_BUFFER`) and `score_core<L, T, SEMI>`, generic over the
  level and the tier (`trait Tier` for `i8`/`i16`: saturating ops, the trace
  flags store, row counters as two word vectors for byte lanes). Batches are
  `I8_LANES` byte / `I16_LANES` word lanes of the level that runs them
  (32/16 with AVX2, 16/8 with NEON/SSE4.1), so `swipe.rs` forms the same
  batches as before. The adjusted score tiers (`score_batch_i8/i16`) were
  the same recurrence in both old files and are one kernel now, at every
  vector level.
- **Two promotion rule sets kept (`Rules`):** the AVX2 port and the 128-bit
  kernel did not promote the same lanes, and their outputs are compared by
  the tests (merged runs), so AVX2 hosts keep the port's rules
  (`Rules::Avx2Port`): the bias add saturates silently; a batch whose row
  counter would wrap (more than 255 / 65535 query rows in a full matrix,
  band rows otherwise) is promoted whole; empty-band targets are accepted
  (score 0); runs of equal operations are merged (upstream's
  `push_operation_run`); no saturation columns (the full-matrix order uses
  the model, as before). Other hosts keep the 128-bit rules
  (`Rules::Lane128`): byte lanes whose substitution score plus bias leaves
  the byte range are promoted, per-lane saturation columns are reported
  (PM-2, `full_matrix_output_order`), one transcript entry per cell. Where
  neither rule promotes a lane both give the same result
  (`every_level_matches_portable_under_both_rules` compares them lane by
  lane). Tier promotion, lane assignment, `ORDER_CHANNELS` and the
  kernel-reported saturation columns are unchanged.
- **Unified on the 128-bit behaviour:** gap-overflow lanes are not traced
  (the port traced them and could fail the walk; their result was dropped
  by the promotion anyway). The semi-global walk's running score (for the
  boundary-gap rule) reads `score(query, subject)`; the port's walk read
  `matrix32[subject * 32 + query]`, which differs only for an asymmetric
  custom matrix in `--ext global`, where the port disagreed with its own
  DP, the scalar paths and every non-AVX2 host (a defect of the port; such
  AVX2 outputs can change, unverified locally).
- **Profiles:** standard lanes look up the 32-entry byte profile
  (`profile_lookup32_i8`) from the column's letter vector when every lane
  is standard; adjusted lanes gather per lane, as before. The row-profile
  threshold of round 27 (`TABLE_PROFILE_MIN_ROWS`) applies at every level
  now (it was aarch64-only; outputs do not depend on it).
- **`level.rs` ops added:** `or_i8`, `andnot_i8`, `add_i8`, `gt_i8`,
  `select_i8`, `any_negative_i8`, `set_bits_i8` (`acc | (cmp & bits)` for
  `acc` without those bits: one `vbslq` on NEON), `set_bits_i16` and
  `store_narrow_i16` (saturating narrow store: `vqmovn_s16`,
  `packs_epi16`, AVX2 `packs` + `permute4x64`). `level::tests` cover them.
- **Removed:** `simd_trace_upstream.rs` (AVX2 port, BMI2 packers),
  `simd_adjusted_narrow.rs`, the old AVX2 wrapper, the per-arch
  `v8_*`/`v16_*` intrinsic helpers of the 128-bit file and
  `trace_batch_tier_avx2` (a test-local helper in `simd_trace.rs` now).
  The scalar semi-global `i32` trace (`trace_semi_global_i32*`) moved with
  the file and is no longer arch-gated.
- **Routing:** unchanged on every host with a vector level. SSE2-only x86
  CPUs (no SSE4.1) have no vector level and take the scalar paths, as
  `DIAMOND_SIMD=generic` does (they ran the SSE2 `i32` pair kernel before).

**Part 2 (693dfe5): `i32` traceback and adjusted score tier.**

- `simd_trace_i32.rs` (`trace_batch`, `score_adjusted_batch`): one kernel
  over `SimdLevel`; a batch of up to eight targets runs in groups of the
  level's `I32_LANES` (4 on NEON/SSE4.1, 8 on AVX2). Lanes are independent,
  so each lane is the scalar recurrence whatever the group width. The
  score-only batch no longer builds the trace (the 128-bit kernel traced
  and dropped it). Live-row ranges and boundary clearing as the old
  128-bit kernel. `eq_i32`/`gt_i32` added to the level trait.
- Removed: the AVX2 `trace_batch_avx2`/`score_adjusted_batch_avx2` kernels
  and `simd_trace_portable.rs`. `simd_trace.rs` keeps the `TraceTarget` /
  `TraceBatch` types and its x86 tests.
- The test levels (`Portable<16>`, `Portable<32>`, detected levels) are one
  shared `#[cfg(test)] level::testing` module now (used by the endpoint,
  narrow and `i32` tests).

Counts (non-test lines = before the test module):

| file | lines (non-test) before -> after | `unsafe` | `target_feature` | `std::arch` lines |
|---|---|---|---|---|
| `dp/swipe/simd_trace_upstream.rs` | 1538 (1435) -> removed | 16 -> 0 | 11 -> 0 | 102 -> 0 |
| `dp/swipe/simd_trace_narrow_portable.rs` | 3044 (1756) -> removed | 78 -> 0 | 75 -> 0 | 75 -> 0 |
| `dp/swipe/simd_trace_narrow.rs` | 81 (80) -> 2572 (1575) | 2 -> 0 | 0 -> 0 | 0 -> 0 |
| `dp/swipe/simd_adjusted_narrow.rs` | 384 (338) -> removed | 4 -> 0 | 2 -> 0 | 40 -> 0 |
| `dp/swipe/simd_trace.rs` | 1309 (431) -> 926 (22) | 4 -> 0 | 2 -> 0 | 40 -> 0 |
| `dp/swipe/simd_trace_portable.rs` / `simd_trace_i32.rs` | 581 (431) -> 461 (294) | 21 -> 0 | 19 -> 0 | 40 -> 0 |
| `dp/swipe.rs` | 6991 (4358) -> 6889 (4282) | 1 -> 1 | 0 -> 0 | 0 -> 0 |
| `util/simd/level.rs` | 1840 (1436) -> 2248 (1706) | 132 -> 165 | 4 -> 4 | 3 -> 3 |

Kernel files: non-test 4471 -> 1891 lines, `unsafe` 125 -> 0,
`target_feature` 109 -> 0, `std::arch` lines 297 -> 0.
- CLI timing (user+sys seconds, min / median; arm64: 7 alternating runs of
  the pre-round build (784d24a), part 2 (693dfe5, includes part 1) and
  upstream 2.1.24 arm64; Rosetta SSE4.1 and `DIAMOND_SIMD=generic` arm64:
  5 runs). New round-6 cases (`work/simd6/d`, generated): `fam.faa` (1591
  proteins of 400 families, 150-700 letters, 5-45% substitutions, short
  indels, low-complexity runs) for `cluster`/`recluster`/`realign` with a
  696-cluster table; `longq.faa` (40 proteins of 2000-9000 letters) against
  `longdb` (3 homologs each plus 200 background proteins, 300-3000
  letters), output fields with `btop`; `long_*` at `--evalue 1e-3`.

  | case | arm64 base | arm64 new | upstream | Rosetta base -> new | generic base -> new |
  |---|---|---|---|---|---|
  | `recluster --approx-id 40` | 0.65 / 0.66 | 0.64 / 0.64 | 0.60 / 0.61 | 1.14 / 1.14 -> 1.10 / 1.10 | 1.03 / 1.05 -> 1.02 / 1.03 |
  | `realign` | 0.54 / 0.56 | 0.55 / 0.56 | 0.52 / 0.52 | (not run) | (not run) |
  | `cluster --approx-id 40` | 2.67 / 2.69 | 2.67 / 2.69 | 2.27 / 2.28 | (not run) | (not run) |
  | long, default | 0.53 / 0.54 | 0.54 / 0.56 | 0.55 / 0.56 | 0.90 / 0.91 -> 0.88 / 0.89 | 0.61 / 0.62 -> 0.62 / 0.62 |
  | long, `--very-sensitive` | 1.37 / 1.37 | 1.38 / 1.39 | 1.21 / 1.22 | 2.27 / 2.29 -> 2.27 / 2.29 | 1.43 / 1.44 -> 1.43 / 1.43 |
  | long, `--swipe` | 21.59 / 21.91 | 21.66 / 21.94 | 29.86 / 29.89 | (not run) | (not run) |
  | long, `--sensitive --comp-based-stats 0` | 1.18 / 1.19 | 1.20 / 1.21 | 2.05 / 2.06 | 1.74 / 1.75 -> 1.72 / 1.75 | 1.28 / 1.30 -> 1.30 / 1.30 |
  | long, `--ext full` | 9.53 / 9.64 | 9.54 / 9.60 | 8.03 / 8.05 | (not run) | (not run) |
  | blastp default | 0.22 / 0.22 | 0.22 / 0.22 | 0.29 / 0.29 | 0.33 / 0.34 -> 0.31 / 0.31 | 0.27 / 0.28 -> 0.27 / 0.27 |
  | blastp default `fs` | 0.21 / 0.21 | 0.21 / 0.22 | 0.27 / 0.27 | (not run) | (not run) |
  | blastp `--sensitive` `fs` | 0.86 / 0.87 | 0.86 / 0.87 | 1.27 / 1.27 | 1.13 / 1.14 -> 1.12 / 1.13 | 0.90 / 0.91 -> 0.91 / 0.91 |
  | blastp `--ultra-sensitive` | 2.28 / 2.29 | 2.30 / 2.30 | 2.81 / 2.82 | (not run) | (not run) |
  | blastp `--comp-based-stats 0` | 0.22 / 0.23 | 0.22 / 0.22 | 0.28 / 0.28 | (not run) | (not run) |
  | `e1` default | 0.06 / 0.06 | 0.06 / 0.06 | 0.09 / 0.09 | (not run) | (not run) |
  | `e1` `--very-sensitive` | 0.23 / 0.23 | 0.23 / 0.23 | 0.24 / 0.24 | (not run) | (not run) |
  | `e1` `--very-sensitive` `fs` | 0.13 / 0.13 | 0.13 / 0.13 | 0.18 / 0.18 | 0.17 / 0.17 -> 0.17 / 0.17 | 0.14 / 0.14 -> 0.14 / 0.14 |
  | `e1` `--sensitive` | 0.18 / 0.18 | 0.19 / 0.19 | 0.32 / 0.33 | 0.25 / 0.25 -> 0.24 / 0.25 | 0.21 / 0.21 -> 0.21 / 0.21 |
  | `e1_hi` | 0.18 / 0.18 | 0.18 / 0.18 | 0.13 / 0.13 | 0.30 / 0.30 -> 0.30 / 0.30 | 0.18 / 0.18 -> 0.18 / 0.18 |
  | `q.faa` `--swipe` | 1.31 / 1.32 | 1.31 / 1.31 | 2.46 / 2.46 | 1.77 / 1.78 -> 1.78 / 1.78 | (not run) |
  | `q.faa` `--swipe -p 2 --comp-based-stats 0` | 1.35 / 1.37 | 1.36 / 1.38 | 2.48 / 2.48 | (not run) | (not run) |

  `e1 --sensitive` reads 0.18 -> 0.19 in every run (the timer has 10 ms
  steps; 15-run means 0.181 -> 0.190). The same queries repeated 20 times
  (`e1q20`, 7 runs, base / part 1 / part 2): `--sensitive` 2.64 / 2.64 ->
  2.68 / 2.68 -> 2.68 / 2.70 (+1.5%), `--very-sensitive` 2.90 / 2.91 ->
  2.93 / 2.95 -> 2.93 / 2.94 (+1.0-1.4%); from part 1. A 3 s `sample`
  profile puts the word traceback tier at 141 -> 159 samples (of about
  1500 busy samples): the generic narrow kernel is somewhat slower on NEON
  than the intrinsic one in this kernel-bound case. Long default (+1.9%
  median, one timer step) and `--comp-based-stats 0` (+1.7% min, +0.8%
  median at 15 runs) are the other cases near the budget; all are within
  2%, none above. Rosetta SSE4.1 is equal or faster, generic flat.
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of the
  new ops (`or/andnot/add/gt/select/any_negative/set_bits_i8`,
  `set_bits_i16`, `store_narrow_i16`, `eq/gt_i32`), and the generic narrow,
  adjusted and `i32` kernels running at `Avx2` under `Rules::Avx2Port`,
  which replace the AVX2 port and the AVX2 adjusted/`i32` kernels on AVX2
  hosts. Covered here by `Portable<32>` (the AVX2 lane layout and batch
  sizes) under both rule sets in the unit tests
  (`every_level_matches_portable_under_both_rules`, `avx2_port_rules`,
  `unmasked_columns_and_column_best_match_scalar`); the x86 tests in
  `simd_trace.rs` that compare the AVX2 tiers with the scalar oracle (merged
  runs, promotion to the next tier, equal-score ties, adjusted lanes) run
  only on AVX2 hosts. The AVX2 trampolines compile; AVX2 timing is
  unmeasured.
- **Not migrated (remaining):** the `I4` lane type of `stat_full.rs`
  (compile-time NEON / SSE2 / array, 28 `unsafe`, 2 `target_feature`
  lines) and its kernels `wave_impl` (round 25 PM-3), `lanes_impl`,
  `banded_impl` and `banded_wave_impl` (round 28). They need lane-shift
  ops (`shift_up`/`shift_down` with fill, cross-lane on AVX2), `ge`,
  `mask_to_one` and `sra1` in the level trait, `Row` state sized by
  `MAX_I32_LANES` and the wavefront's row blocks generic in the lane count
  (8 on AVX2); they run at the compile-time baseline (also under
  `DIAMOND_SIMD=generic`) as before.
- Output (`work/simd6`): `cases.py` (249), `cases2.py` (68), `cases3.py`
  (142) as in round 5, and the new `cases4.py` (72): long proteins with
  default, `--sensitive`, `--very-sensitive` (wavefront banded statistics),
  `--ultra-sensitive`, `--ext full`, `--ext global`, `--swipe`,
  `--max-hsps 0` and CBS 0-4 with and without `--swipe`; `e1` long
  proteins with `--very-sensitive` at CBS 0-4, `--ext full/global`,
  `--swipe`, `--swipe --ext full`, the +-127 matrix (gaps 200/20, `--ext
  full`, saturating scores) and a low-score matrix; `cluster`, `cluster
  --ext full`, `recluster` (40% and 80% / 80% cover), `realign`,
  `reassign`; all at `-p 1` and `-p 2`, traceback fields (pident, nident,
  mismatch, positive, gapopen, gaps, ppos, btop, cigar,
  qstart/qend/sstart/send, qcovhsp/scovhsp). Byte-identical (outputs,
  stdout, return codes) to the pre-round build: part 1 and part 2 at NEON
  and `DIAMOND_SIMD=generic` (arm64), part 1 under Rosetta at SSE4.1 and
  generic, part 2 under Rosetta at SSE4.1. Generic runs skip the
  full-matrix `qdb` and long-protein `--swipe` cases (scalar path, over 5
  minutes each), as in round 5; the `qdb`/long-protein cases ran as a
  separate set (`cases5.py`, 158 cases, generic without full-matrix modes)
  for the pre-round and part-2 builds at NEON, generic, Rosetta SSE4.1 and
  Rosetta generic (150 / 108 / 150 / 108 outputs, all identical). The cases
  that exit with an error do so in both builds.
- Tests: `simd_trace_narrow::tests::every_level_matches_portable_under_both_rules`
  (160 cases: BLOSUM62 11/1, BLOSUM45 14/2, PAM30 9/1; local and
  semi-global, query bias inside and outside the byte range, adjusted
  matrices with gap scales, masked letters, empty and overhanging bands,
  saturating targets; at `Portable<16>`, `Portable<32>` and every detected
  level against `Portable` of the same width, under both rule sets, and the
  two rule sets against each other on every lane neither promotes),
  `unmasked_columns_and_column_best_match_scalar` (every level and rule set
  against the scalar oracle), `avx2_port_rules` (whole-batch promotion of a
  wrapping row counter, empty band, merged runs),
  `score_tiers_match_scalar_reference_at_every_level` (a scalar `i32`
  model of the score tiers with the tier's saturation),
  `dispatched_*`; `simd_trace_i32::tests::every_level_matches_scalar`
  (banded and full, one to eight targets, bias, adjusted matrices, gap
  scales, scores past the 16-bit range) and
  `dispatched_batches_and_invalid_input`; `level::tests` for the new ops;
  `level::testing::test_levels_report_their_lane_count`.
- Verification (part 2 tree): `cargo test --release -j 4 --no-fail-fast`
  2203 passed, 0 failed, same with `DIAMOND_SIMD=generic` (part 1: 2202);
  Rosetta `cargo test --release --target x86_64-apple-darwin --lib -j 2`
  2044 passed (also with `DIAMOND_SIMD=generic`); `cargo build
  --all-targets --all-features -j 4` and `cargo check --target
  x86_64-apple-darwin --all-targets -j 2` succeed with no warnings in the
  changed files.

### SIMD migration round 6b

Family: the statistics lane type and kernels of `dp/swipe/stat_full.rs`,
the part of round 6 left open (see its last item). Inventory at 29cd184: a
compile-time lane type `I4` (`mod lane`: NEON `int32x4_t`, SSE2 `__m128i`
or a `[i32; 4]` array, chosen by `cfg`, so also used under
`DIAMOND_SIMD=generic`), 28 `unsafe`, 2 `#[target_feature]` lines, 3
`std::arch` lines; its kernels `wave_impl` (full-matrix wavefront, round 25
PM-3), `lanes_impl` (one target per lane), `banded_impl` and
`banded_wave_impl` (round-28 banded wavefront).

- **Written once over `SimdLevel`:** `stat_full_sw_lane_jobs` and
  `stat_banded_sw` now call `level::dispatch` (`LaneJobs`, `BandWave`
  kernels); `wave_impl<L, K>`, `lanes_impl<L, K>`, `banded_wave_impl<L, K>`
  and the row helpers (`wave_row`, `Cell6`, `WaveCarry`, `WaveConsts`) are
  generic over the level's `I32` vector (`I32_LANES` = 4 on NEON/SSE4.1, 8
  on AVX2, 4 or 8 for `Portable<16>`/`Portable<32>`). `lanes_impl` takes
  `I32_LANES` targets per group; the wavefront runs `I32_LANES` row blocks
  (lane `b` computes block `b` of column `t - b`; the carry passes between
  lanes with the new lane shifts), and `LaneJobs` takes the wavefront for
  queries of at least `WAVE_MIN_ROWS` rows with up to `I32_LANES / 2` live
  jobs, as before at four lanes. All arithmetic is exact `i32` with the
  scalar tie rules, so results do not depend on the lane count (the
  per-lane recurrences are the scalar ones).
- **Row state:** one flat `Vec<i32>` per scratch (`ROW_FIELDS` = 6 fields
  of `I32_LANES` lanes per row, stride `ROW_FIELDS * I32_LANES`), sized for
  the running level, instead of `Row` structs of four-lane vectors; at four
  lanes it uses the same memory as before (no doubling for
  `MAX_I32_LANES`). Hot loops take plain slices of known length
  (`&rows[r * stride..][..stride]`, the query rows zipped with their
  letters and bias, a stack profile of `32 x MAX_I32_LANES` scores) and
  `#[inline(always)]` helpers (`block_row`, `profile_entries`, `row_mask`)
  instead of closures: a first
  generic version that kept a `&mut Vec` and an `entries` closure was about
  50% slower on long `--very-sensitive` (the closure was not inlined and the
  vector header was reloaded per cell).
- **`level.rs` ops added:** `ge_i32`, `and_i32`, `shr1_i32` (arithmetic
  `>> 1`), `shift_lanes_up_i32(a, fill)` (lane `k` takes lane `k - 1`, lane
  0 takes `fill`'s last lane) and `shift_lanes_down_i32(a, fill)` (lane `k`
  takes lane `k + 1`, the last lane takes `fill`'s lane 0). NEON
  `vcgeq`/`vandq`/`vshrq_n`/`vextq`; SSE4.1 `cmpgt` + xor, `and`, `srai`,
  `alignr`; AVX2 the same plus `permute2x128` to cross the 128-bit halves
  (`alignr` works per half). `Portable` keeps inert lanes past `I32_LANES`
  unchanged. `level::tests` checks them against scalar expectations at every
  test level.
- **Removed:** `mod lane` (`I4`, `LANES`, the per-arch `V` helpers).
- **Routing:** unchanged on NEON and SSE4.1 (four lanes as before). AVX2
  hosts run eight lanes (the old type was SSE2 there). Without a vector
  level (`DIAMOND_SIMD=generic`, SSE2-only x86) the old build still ran the
  compile-time NEON/SSE2 type; the kernels at `Portable<16>` were 2.5-4x
  slower there (long `--very-sensitive` 0.55 -> 1.60 s), so these hosts now
  take the scalar recurrences instead, as the other SWIPE families do
  without a level: `stat_full_sw` per target (the lane kernels' test
  reference) for lane jobs and `banded_impl`/`banded_score_impl` for bands
  (already used below `BAND_WAVE_MIN_WIDTH`). Same results.

Counts (non-test lines = before the test module):

| file | lines (non-test) before -> after | `unsafe` | `target_feature` | `std::arch` lines |
|---|---|---|---|---|
| `dp/swipe/stat_full.rs` | 2364 (1840) -> 2396 (1797) | 28 -> 0 | 2 -> 0 | 3 -> 0 |
| `util/simd/level.rs` | 2248 (1706) -> 2398 (1841) | 165 -> 180 | 4 -> 4 | 3 -> 3 |

- CLI timing (user+sys seconds, min / median, 5 alternating runs of the
  pre-round build (29cd184), this round and upstream 2.1.24 arm64; the host
  was running other verification jobs, so absolute times are higher than in
  round 6). New cases (`work/simd7/d`): `longq` (the 12 very long queries
  above), `ind`, `ind2`; `long_*`, `e1`, `q.faa` and `recl` as in round 6.

  | case | arm64 base | arm64 new | upstream | generic base -> new |
  |---|---|---|---|---|
  | `longq --very-sensitive` | 0.59 / 0.64 | 0.59 / 0.64 | 0.82 / 0.88 | 0.53 / 0.54 -> 0.96 / 0.98 |
  | `longq --very-sensitive -p 2` | 0.61 / 0.66 | 0.61 / 0.67 | 1.36 / 1.46 | (not run) |
  | `longq` default | 0.27 / 0.29 | 0.27 / 0.29 | 0.47 / 0.49 | 0.24 / 0.24 -> 0.47 / 0.48 |
  | `longq --ultra-sensitive` | 1.44 / 1.54 | 1.47 / 1.53 | 1.88 / 1.95 | (not run) |
  | `ind --very-sensitive` | 0.38 / 0.39 | 0.38 / 0.38 | 0.65 / 0.66 | 0.29 / 0.30 -> 0.49 / 0.50 |
  | `ind --very-sensitive --comp-based-stats 3` | 0.37 / 0.40 | 0.38 / 0.40 | 0.64 / 0.67 | 0.30 / 0.30 -> 0.50 / 0.51 |
  | `ind2` default | 0.48 / 0.50 | 0.48 / 0.49 | 0.99 / 1.02 | 0.30 / 0.32 -> 0.73 / 0.76 |
  | long, `--very-sensitive` | 1.08 / 1.13 | 1.11 / 1.13 | 1.32 / 1.36 | 1.09 / 1.12 -> 1.78 / 1.83 |
  | long, default | 0.45 / 0.47 | 0.45 / 0.47 | 0.65 / 0.67 | 0.50 / 0.51 -> 0.79 / 0.81 |
  | long, `--ext full` | 8.67 / 9.35 | 8.70 / 9.68 | 8.44 / 9.35 | (not run) |
  | `e1 --very-sensitive` | 0.19 / 0.20 | 0.20 / 0.20 | 0.27 / 0.28 | 0.20 / 0.21 -> 0.30 / 0.31 |
  | `q.faa` default | 0.12 / 0.13 | 0.12 / 0.13 | 0.15 / 0.16 | 0.13 / 0.14 -> 0.14 / 0.14 |
  | `q.faa --comp-based-stats 2` | 0.12 / 0.13 | 0.12 / 0.13 | 0.15 / 0.17 | 0.14 / 0.14 -> 0.14 / 0.14 |
  | `recluster --approx-id 40` | 0.70 / 0.72 | 0.69 / 0.73 | 0.65 / 0.68 | 1.06 / 1.11 -> 1.07 / 1.09 |

  Long `--ext full` (bound by the `LaneJobs` kernel: 3645 of about 5000
  busy samples) is the case nearest the budget; separate 7-run
  measurements gave base 9.32 / 9.38 vs 9.44 / 9.52 for the first generic
  version and 8.40 / 9.02 vs 8.48 / 8.92 for the final one (+1.0% min,
  medians within the noise); all native cases are within 2%.
  **Generic level (deviation):** without a vector level the old build ran
  these kernels with the compile-time NEON type although
  `DIAMOND_SIMD=generic` asked for no SIMD; now nothing vectorized runs
  there, and statistics-heavy cases are 1.5-2.4x slower at
  `DIAMOND_SIMD=generic` (the scalar recurrences; `Portable<16>` arrays were
  slower still). NEON, SSE4.1 and AVX2 hosts are unaffected; the generic
  level is the reference/fallback level (SSE2-only x86 CPUs), as in rounds
  5-6, where the other SWIPE families also moved to the scalar paths
  there. Rosetta timing was not measured this round.

- **Output:** byte-identical (outputs, stdout, return codes) to the
  pre-round build (`work/simd7`, `diamond.base` = 29cd184) on every case
  set of round 6 (`cases.py` 229, `cases2.py` 68, `cases3.py` 126,
  `cases4.py` 72, `cases5.py` 150 outputs) and the new `cases6.py` (110
  outputs, generated data in `work/simd7/d`: 12 very long queries of
  10450-16951 letters against `longdb`, and two independent query/database
  sets `ind` (30 queries) and `ind2` (6); default, `--sensitive`,
  `--very-sensitive` and `--ultra-sensitive` (banded and wavefront
  statistics) with four output formats, `--very-sensitive` at CBS 0-4,
  BLOSUM45 14/2, `--ext full` (the full-matrix `LaneJobs` kernel, confirmed
  by a profile) on `ind` and the round-6 long set, at `-p 1` and `-p 2`):
  at NEON (the first version of this change on all sets, the final one on
  `cases3`-`cases6`), at `DIAMOND_SIMD=generic` (`cases3`-`cases6`,
  without the full-matrix/`--swipe` modes as in round 6, plus the `ind
  --ext full` statistics cases, which take the new scalar route) and under
  Rosetta at SSE4.1 (`cases3`-`cases6` for the first version, `cases4` and
  `cases6` for the final one; the final changes touch only the lane-job
  row loop and the no-level routing). Cases that exit with an error do so in both
  builds.
- **Tests:** the lane-job, wavefront and banded-wavefront tests run at every
  test level (`Portable<16>`, `Portable<32>`, NEON or SSE4.1/AVX2) and
  compare across levels and with the scalar statistics (`count = 1 +
  rnd(4)` live jobs, over 30 waved queries; band wavefront widths across the
  `BAND_WAVE_MIN_WIDTH` threshold of 8 rows at four lanes, 16 at eight).
  On the part-A tree: `cargo test --release` native 2203 passed; on
  the tree with the next change (CPU-independent traceback rules) applied:
  native 2212 and `DIAMOND_SIMD=generic` 2212 passed, Rosetta `--lib` 2044
  passed (also generic), `cargo build --all-targets --all-features` and
  `cargo check --target x86_64-apple-darwin --all-targets` pass with no
  warnings in the changed files.
- **Not verified locally (AVX2 CI only):** the AVX2 implementations of
  `ge/and/shr1/shift_lanes_up/shift_lanes_down_i32` (the lane shifts cross
  the 128-bit halves) and the eight-lane wavefront and lane groups running
  at `Avx2`. `Portable<32>` (eight lanes) covers the eight-lane wavefront,
  the `I32_LANES / 2` job limit and the lane shifts in the unit tests; the
  AVX2 trampoline compiles; AVX2 timing is unmeasured.

### CPU-independent traceback rules

Round 6 kept two promotion rule sets in the narrow SWIPE traceback kernel
(`simd_trace_narrow::Rules`): `Avx2Port` on AVX2 hosts (the rules of the
removed structural port of upstream's AVX2 `banded_swipe.h`) and `Lane128`
everywhere else (the former SSE4.1/NEON kernel, also modelled by the scalar
`swipe::scalar_lane_plan`). With `swipe::portable_narrow_kernel_selected`
(false on AVX2) they made SWIPE output depend on the CPU, against the
owner's "identical output at every level" and the earlier decisions that
removed such dependencies (`ORDER_CHANNELS`, round 4 ES; CBS saturation on
every ISA, "Behavior changes for previously broken modes"). The switch is
removed: every level follows the `Lane128` rules.

**Every difference, and whether it reaches the output:**

| `Avx2Port` behaviour | user-visible? |
|---|---|
| The query-bias (CBS) add of the byte tier saturates silently instead of promoting the lane. | Yes, for scores and alignments of byte-tier targets whose substitution score plus bias leaves -128..127: only with custom matrices and CBS bias near the byte limits (BLOSUM-family scores stay far inside). The saturated cell scores were wrong (lower than the exact DP); `Lane128` promotes to the word tier and is exact. |
| A batch whose row counter would wrap (more than 255 / 65535 query rows in a full matrix, band rows otherwise) is promoted whole. | Scores and alignments no (the next tier is exact either way). The order in which promoted targets come back can change which of two equal-score HSPs is kept or printed first only through the full-matrix output order, which since round 4 uses the saturation columns (next row). |
| No saturation columns: the full-matrix output order (`full_matrix_output_order`, PM-2) used the scalar model. | No: the model and the kernel's columns agree (`narrow_trace_saturation_column_matches_model`, now on every host). |
| Targets with an empty band (`d_end <= d_begin`) are accepted and score 0. | No: no HSP either way; such targets now take the caller's fallback, as on other hosts. |
| Runs of equal operations are merged in the transcript (upstream's `push_operation_run`). | Only for two adjacent insertion runs (`traceback_hsp` emits each run with the C++ reversal of gaps over 63 cells, so a merged run of two openings prints as one); requires a zero gap-open cost. Matches and deletions are expanded per cell either way. |
| `portable_narrow_kernel_selected` = false: `scalar_lane_plan` returned `None`, so lone full-matrix statistics targets and `banded_stat_swipe` narrow tiers ran the traceback kernel instead of the scalar recurrence. | Possibly, for statistics ties: the scalar statistics path and the traceback kernel can break equal-score end cells differently (the stat path keeps upstream's statistics tie order, round 4 R4-2/R4-3), so `--ext full`/banded `--very-sensitive` statistics (identities, length) of tied alignments could differ. Not reproducible locally; by construction AVX2 hosts now take the same scalar paths as SSE4.1/NEON. |

The round-6 unification items (gap-overflow lanes not traced, the
semi-global walk's `score(query, subject)`) are unchanged.

- **Changes:** `Rules`, `Rules::host`, the `rules` argument of the kernels
  and of `valid`, the `Avx2Port` early returns in `trace_core`,
  `push_operation`/`merge_runs` and `portable_narrow_kernel_selected` are
  removed; `NarrowTraceBatch::saturation_columns` is always present (no
  `Option`); `scalar_lane_plan` and `banded_stat_swipe` no longer return
  early on AVX2 hosts. The R4-2/R4-3 AVX2 exceptions (round 4) and the
  "two rule sets" item of round 6 are superseded.
- **Tests:** `every_level_matches_portable` (was
  `every_level_matches_portable_under_both_rules`, 160 cases) now also
  compares `Portable<16>` with `Portable<32>` (the AVX2 lane layout and
  batch widths): the same lanes promoted, identical results on the others,
  identical saturation columns. `avx2_port_rules` is removed. The tests of
  `simd_trace.rs` that compared the tiers with the scalar oracle only on
  AVX2 hosts (`randomized_narrow_traceback_matches_scalar`,
  `narrow_overflow_promotes_to_exact_next_tier`,
  `narrow_traceback_preserves_equal_score_tie_coordinates`, the adjusted
  and semi-global tests) run on every host with a vector level now (batch
  widths taken from the running level; the merged-run expectation is
  compared after coalescing); `swipe.rs` tests guarded by
  `portable_narrow_kernel_selected` run everywhere.
- Test runs: `cargo test --release` native 2212 passed (2203 before: the
  ten former x86/AVX2-only `simd_trace.rs` tests now run on arm64,
  `avx2_port_rules` is gone), also with
  `DIAMOND_SIMD=generic`; Rosetta `--lib` 2044 passed (`avx2_port_rules`
  removed), also generic; `cargo build --all-targets --all-features` and
  `cargo check --target x86_64-apple-darwin --all-targets` pass, no new
  warnings.
- Counts (non-test lines): `simd_trace_narrow.rs` 2572 (1575) -> 2442
  (1514), `swipe.rs` 6889 (4282) -> 6851 (4264), `simd_trace.rs` 926 (22)
  -> 929 (25); no `unsafe`/`target_feature` change.
- Timing: no code is added on any level (the round-6b benchmark binary
  already contained this change).
- **Output:** NEON, SSE4.1 and generic were already on these rules:
  byte-identical to the round-6b build at NEON and `DIAMOND_SIMD=generic`
  (arm64) and under Rosetta at SSE4.1: the round-6b build and this change
  were checked together against 29cd184 (`cases.py`-`cases6.py` at NEON,
  `cases3`-`cases6` at generic, `cases3`-`cases6` at Rosetta SSE4.1; all
  identical, see round 6b), and this change alone adds no code path on
  those levels. The old AVX2 behaviour
  was emulated on arm64 by a scratch build with `Rules::Avx2Port` and
  `portable_narrow_kernel_selected() == false` forced (NEON batch widths,
  `work/simd7/avx2rule_src`): byte-identical to the unified rules on
  `cases2.py`-`cases6.py` (526 outputs at NEON, including CBS 0-4, the
  +-127 matrix with `--ext full`, long proteins with `--swipe`, `--ext
  full`/`global` and `cluster`/`realign`). The differences of the table
  need byte-range bias overflow, row counters past 255 with tied end cells,
  or zero gap-open costs, which ordinary runs do not reach.
- **Not verified locally (AVX2 CI only):** the AVX2 outputs themselves;
  AVX2 hosts change wherever the table above says "yes". Stand-in:
  `Portable<32>` under the unified rules in the unit tests, and the forced
  old-rules build above.
- Upstream: one `banded_swipe.h` template serves every tier, so the
  promotion rules themselves do not depend on its SIMD build; the CBS add
  does (it wraps in the scalar/SSE4.1 profile and saturates on AVX2,
  UPSTREAM_BUGS.md "Composition-based score corrections wrap in `int8_t` on non-AVX2 paths"), which the port already
  replaced with saturation on every ISA plus `Lane128` promotion of the
  affected byte lanes. No new upstream entry.
- **CI failure at 29cd184 (x86 AVX2 runners), fixed by this change:**
  `dp::swipe::tests::semi_global_kernels_score_targets_as_if_alone_and_agree`
  failed on every AVX2 runner ("transcript score it 0 lane 2, left: 10,
  right: 16"); macOS arm64 passed. Cause: under `Rules::Avx2Port` the
  narrow traceback merged runs of equal operations, and the test rescores a
  transcript assuming one `Match`/`Substitution` entry per cell, so a merged
  run of n cells was scored as one. Established locally by emulating an
  AVX2 host on arm64 in scratch trees whose `level::dispatch` and
  `best_*_lanes` use `Portable<32>` (the AVX2 lane layout) in place of NEON
  (`work/simd7/emul_avx2.py`): 29cd184 with the AVX2 rules forced fails
  with exactly the CI message (iteration 0, lane 2, 10 vs 16); c191cbc
  passes it, and its whole `--lib` suite passes in that mode (2039 passed;
  the only failure is `best_level_follows_the_predicates`, which checks the
  patched lane count itself).

### SIMD migration round 7

Family: the floating-point kernels and the remaining `#[target_feature]` /
`std::arch` users outside `util/simd`. Inventory at c191cbc:
`masking/tantan_simd.rs` (tantan forward/backward steps, `scale`, `sum`:
SSE4.1, AVX2 and NEON versions; 22 `unsafe`, 15 `target_feature` lines, 5
`std::arch` lines), `stats/target_freq_simd.rs` (x86-only SSE2/AVX2
versions of seven composition-optimizer kernels: 24 / 16 / 2), the
AVX2-multiversioned stage-2 partition workers of `commands/blastp.rs`
(`filter_subject_indices_partition_to_hits_avx2`,
`filter_borrowed_partition_to_hits_avx2`: 2 `target_feature`), and
`util/data_structures.rs` (`contains_fingerprint_sse2/neon`,
`bit_vector_one_count_neon`: 3 / 4). Not part of this family:
`search/hamming_all_vs_all.rs` (the AVX-512BW `asm!` compare, kept outside
`SimdLevel` in round 3), `run/tools.rs` (`cfg!(target_feature)` list for
`--version` output) and `dna/alignment.rs` (compile-time ksw flavour).

**FMA decision: plain multiply and add at every level.** The owner policy
forbids emulating compiler FMA contraction, so the choice was between
explicit fused operations everywhere and none anywhere. Fused everywhere
would need software `fmaf` on SSE4.1 and generic hosts (slow, and on x86
it would change the SSE4.1 output too); unfused is one instruction pair on
every level and keeps the SSE4.1 output. The tantan contract
(`tantan_simd`): products and sums are separate IEEE operations; the 48
vector cells are summed in groups of four, each group pairwise (`(v0 + v1)
+ (v2 + v3)`), added to the running sum in cell order; the last two cells
are scalar; `sum` uses four running lane sums summed pairwise. This is
upstream's SSE4.1 build exactly (its `hsum` and `SIMD::sum` order).

- **`tantan`:** `forward_step`, `backward_step`, `scale` and `sum` are
  written once over `SimdLevel` (new `f32` ops below) and the whole
  forward-backward pass of a sequence runs as one kernel
  (`tantan::Passes`, one `level::dispatch` per sequence instead of a CPU
  check per letter). `uses_fma`, `has_avx2`, `has_sse41_ssse3`, the x86
  backend enum and its test override (`FORCE_SCALAR`), the scalar step
  copies and the per-arch step functions are removed; the emission rows
  are indexed safely (17 `unsafe` blocks gone from `tantan.rs`).
  `--anchored-swipe` checks `util::simd::avx2()` (it used tantan's
  `has_avx2`, which equals it in builds without `+fma`).
  This supersedes the round-24 ES-3 note that the vector `fmadd` followed
  `uses_fma()`: no tantan arithmetic depends on the build or the CPU now;
  UPSTREAM_BUGS.md "Tantan masking depends on the SIMD build and the CPU".
  Output: SSE4.1 hosts unchanged. NEON hosts (were fused `vfmaq_f32`, as
  upstream's NEON build), AVX2 hosts (were eight-lane sums; fused in
  `+fma`/MSVC builds) and hosts without a level (generic, SSE2-only x86;
  were sequential scalar sums) change where a posterior lands within
  rounding of `--tantan-minMaskProb` (default 0.9): on six natural
  boundary records from a 1.1-billion-residue database (the
  `natural_boundary.tsv` fixture, captured from upstream's AVX2 builds) the
  new contract agrees with the non-FMA AVX2 column on four records and the
  `-march=native` column on two (pinned at every test level by
  `natural_mask_boundaries_follow_one_contract_at_every_level`, which ran
  only on AVX2 hosts before). No CLI output of the case sets changed (see
  below): such positions are rare and seldom change a hit.
- **`target_freq` (composition-based statistics 2-4):** the x86 SSE2/AVX2
  kernels are removed; every host runs the scalar NCBI order (upstream's
  `matrix_adjust.cpp` vector code is compiled only when the whole build
  defines `__AVX2__`, so its default builds run this order on every CPU,
  as arm64 already did here). Five kernels (`multiply_by_a`,
  `scaled_symmetric_product`, `dual_residuals`, `compute_scores`,
  `evaluate_re`) were already result-identical to the scalar code; three
  were not: `multiply_by_a_transpose` (one add of `x[j] + x[row]` instead
  of two), `factor_lower` and `solve_lower` (two- or four-lane partial dot
  products). x86 outputs (SSE4.1 and AVX2) change where the optimizer's
  iterations or final matrix are that sensitive; arm64 unchanged. The
  CBS 2-4 cases of `cases4.py`/`cases6.py` gave identical output under
  Rosetta SSE4.1. Tests: the SIMD-vs-scalar comparisons are replaced by a
  Cholesky check (factor recovers `L`, `solve` solves `L L^T x = b`) and
  the formula checks of the score/RE functions.
- **`blastp` stage-2 workers:** `filter_*_partition_to_hits_at::<L>` run
  the worker inside `L`'s trampoline through `SimdKernel`
  (`SubjectIndexFilter`, `BorrowedFilter`); the run selects `::<Avx2>` when
  AVX2 is detected (as before), the baseline otherwise. Integer code, same
  results; no `#[target_feature]` left in `blastp.rs`.
- **`data_structures`:** `contains_fingerprint` folds the 16-byte probe
  group branch-free (one vector compare and mask test per fold at the
  SSE2/NEON baseline); `BitVector::one_count` sums `count_ones` (LLVM uses
  `cnt` on NEON). Same results; no `target_feature` left.
- **`level.rs` ops added:** `type F32` (`I32_LANES` lanes), `splat_f32`,
  `load_f32`, `store_f32`, `add_f32`, `mul_f32` and `add_quad_sums_f32`
  (the contract's group sums: NEON `vaddvq_f32` = two `faddp`; SSE4.1
  shuffle/add/`movehl`/`add_ss`; AVX2 the low half then the high half;
  `Portable` the scalar formula). No fused op exists in the trait.

Counts (non-test lines = before the first test module; `level.rs` as in
the earlier rounds):

| file | lines (non-test) before -> after | `unsafe` | `target_feature` | `std::arch` lines |
|---|---|---|---|---|
| `masking/tantan_simd.rs` | 502 (140) -> 214 (116) | 22 -> 0 | 15 -> 0 | 5 -> 0 |
| `masking/tantan.rs` | 988 (581) -> 815 (436) | 18 -> 1 | 0 -> 0 | 0 -> 0 |
| `stats/target_freq_simd.rs` | 607 (607) -> removed | 24 -> 0 | 16 -> 0 | 2 -> 0 |
| `stats/target_freq.rs` | 742 (498) -> 566 (399) | 6 -> 0 | 0 -> 0 | 0 -> 0 |
| `stats/linear_algebra.rs` | 173 (96) -> 148 (67) | 2 -> 0 | 0 -> 0 | 0 -> 0 |
| `util/data_structures.rs` | 2536 (2041) -> 2465 (1970) | 17 -> 10 | 3 -> 0 | 4 -> 0 |
| `commands/blastp.rs` | 7975 (7258) -> 8103 (7386) | 10 -> 12 | 2 -> 0 | 0 -> 0 |
| `util/simd/level.rs` | 2398 (1841) -> 2571 (2014) | 180 -> 199 | 4 -> 4 | 3 -> 3 |

Files of this round (without `level.rs`): `unsafe` 99 -> 23 (the rest are
unrelated: hash-table internals in `data_structures.rs`, two in the new
`blastp` trampoline selection), `target_feature` 36 -> 0, `std::arch`
lines 11 -> 0. Outside `util/simd` no `#[target_feature]` and no
`std::arch` intrinsic remains (`hamming_all_vs_all.rs` keeps its `asm!`).

- CLI timing (user+sys seconds, min / median, 5 alternating runs of the
  part-B build (c191cbc), this round and upstream 2.1.24 arm64; host busy
  with other jobs as in round 6b):

  | case | arm64 before | arm64 new | upstream | generic before -> new | Rosetta SSE4.1 before -> new |
  |---|---|---|---|---|---|
  | `longq --very-sensitive` | 0.56 / 0.60 | 0.58 / 0.60 | 0.79 / 0.82 | (not run) | (not run) |
  | `longq` default | 0.26 / 0.27 | 0.26 / 0.27 | 0.46 / 0.47 | 0.48 / 0.48 -> 0.46 / 0.47 | (not run) |
  | `ind --very-sensitive` | 0.37 / 0.38 | 0.37 / 0.38 | 0.64 / 0.66 | 0.49 / 0.50 -> 0.49 / 0.49 | 0.54 / 0.54 -> 0.53 / 0.54 |
  | `ind --very-sensitive --comp-based-stats 3` | 0.38 / 0.39 | 0.39 / 0.39 | 0.63 / 0.66 | 0.50 / 0.50 -> 0.48 / 0.49 | 0.56 / 0.57 -> 0.56 / 0.57 |
  | `ind2` default | 0.47 / 0.48 | 0.46 / 0.48 | 0.97 / 1.00 | 0.74 / 0.75 -> 0.74 / 0.76 | 0.68 / 0.68 -> 0.68 / 0.68 |
  | long, `--very-sensitive` | 1.07 / 1.09 | 1.07 / 1.09 | 1.28 / 1.33 | (not run) | (not run) |
  | long, default | 0.45 / 0.45 | 0.44 / 0.45 | 0.64 / 0.65 | (not run) | (not run) |
  | `e1 --very-sensitive` | 0.19 / 0.20 | 0.19 / 0.20 | 0.26 / 0.27 | 0.30 / 0.31 -> 0.30 / 0.31 | 0.26 / 0.26 -> 0.25 / 0.26 |
  | `q.faa` default | 0.12 / 0.12 | 0.11 / 0.12 | 0.16 / 0.17 | 0.14 / 0.14 -> 0.12 / 0.12 | 0.17 / 0.17 -> 0.16 / 0.17 |
  | `q.faa --comp-based-stats 2` | 0.12 / 0.12 | 0.12 / 0.12 | 0.15 / 0.16 | 0.14 / 0.14 -> 0.12 / 0.12 | 0.17 / 0.18 -> 0.17 / 0.17 |
  | `recluster --approx-id 40` | 0.68 / 0.70 | 0.68 / 0.70 | 0.64 / 0.67 | 1.05 / 1.08 -> 1.03 / 1.05 | 1.15 / 1.16 -> 1.13 / 1.15 |

  Equal or faster everywhere (one timer step on the `longq
  --very-sensitive` minimum, medians equal); generic gains from the
  vectorized tantan steps (it ran the sequential scalar ones). The scalar
  composition optimizer costs nothing measurable under Rosetta.

- Verification: CLI outputs byte-identical to the part-B build (or to
  29cd184 where part B cannot matter) on arm64 NEON (`cases` 229,
  `cases2` 68, `cases3` 126, `cases4` 72, `cases5` 150, `cases6` 110),
  `DIAMOND_SIMD=generic` (`cases3` 126, `cases4` 42, `cases6` 94; SWIPE and
  full/global-extension cases skipped at generic) and Rosetta SSE4.1
  (`cases2` 48, `cases4` 72, `cases6` 110). `cargo test --release`: native
  2212 passed, native `DIAMOND_SIMD=generic` 2212, Rosetta x86_64 2041,
  Rosetta generic 2041; `cargo build --all-targets --all-features` and
  `cargo check --target x86_64-apple-darwin --all-targets` clean of new
  warnings (the now unused `util::simd::fma()` is removed). The AVX2 code
  (`add_quad_sums_f32` and the `f32` ops of `Avx2`, the `::<Avx2>` stage-2
  workers) is compile-checked only; the AVX2 lane layout is exercised by
  `Portable<32>` in the every-level tests and by a scratch build whose
  dispatched level is `Portable<32>` (all lib tests pass but the
  lane-count predicate test).

### SIMD migration summary (rounds 1-7)

Kernel-file totals as recorded in each round entry (non-test lines;
`level.rs` separately). Round 7 counts whole files of which only parts were
SIMD code (`blastp.rs`, `data_structures.rs`, `tantan.rs`, `target_freq.rs`).

| round | family | non-test lines | `unsafe` | `#[target_feature]` | `std::arch` lines |
|---|---|---|---|---|---|
| 1 | small DP kernels, score profile | 1024 -> 796 | 18 -> 0 | 8 -> 0 | (not counted) |
| 2 | banded 3-frame SWIPE | 927 -> 443 | 8 -> 0 | 3 -> 0 | (not counted) |
| 3 | byte-compare search kernels | 2581 -> 1976 | 65 -> 1 | 21 -> 0 | none left (one `asm!`) |
| 4 | SWIPE score-only | 2588 -> 742 | 75 -> 0 | 44 -> 0 | 269 -> 0 |
| 5 | SWIPE endpoint | 3719 -> 2044 | 118 -> 0 | 16 -> 0 | 300 -> 0 |
| 6 | SWIPE traceback | 4471 -> 1891 | 125 -> 0 | 109 -> 0 | 297 -> 0 |
| 6b | SWIPE statistics lanes | 1840 -> 1797 | 28 -> 0 | 2 -> 0 | 3 -> 0 |
| 7 | float kernels, stage-2 workers, hash probe | 11221 -> 10374 | 99 -> 23 | 36 -> 0 | 11 -> 0 |
| | **kernel files** | 28371 -> 20063 | 536 -> 24 | 239 -> 0 | |
| | `util/simd/level.rs` | 673 (540) -> 2571 (2014) | 41 -> 199 | 4 -> 4 | 3 -> 3 |

Net: `unsafe` 577 -> 223, all but 24 of them inside `level.rs`'s op
implementations (one block per intrinsic call, behind the level tokens);
`#[target_feature]` 243 -> 4 (one trampoline per vector level in
`level.rs`). Outside `util/simd` no `#[target_feature]` function and no
`std::arch` intrinsic remains; the AVX-512BW `asm!` of
`hamming_all_vs_all.rs` stays outside the trait (round 3). Every kernel
family runs at the level detected at run time and gives the same output at
every level, with three recorded exceptions where the old per-CPU outputs
were unified on one rule: the narrow traceback rules (AVX2 hosts, "CPU-
independent traceback rules"), the tantan float contract (NEON, AVX2,
generic) and the composition optimizer's scalar order (x86), round 7.
Generic (`DIAMOND_SIMD=generic`, SSE2-only x86) runs no vector code since
round 6b and is slower there on statistics-heavy runs (round 6b).

### Stack use of threads (debug builds, long alignments)

Rayon and `std` threads have 2 MiB of stack; upstream's have the system
default (8 MiB on Linux). Two things did not fit:

- Unoptimized builds give every inlined copy of a kernel separate stack
  slots. The SWIPE endpoint kernels (`simd_endpoint_pair.rs`) had all
  flag combinations inlined into one level trampoline (1.07 MB on AVX2 for
  the word tier), and `dispatch` held the `Portable` copy as well (1.02 MB),
  so a search needed up to 2.9 MB. Each flag combination is now its own
  `SimdKernel`, and `Portable::vectorize` has a trampoline like the vector
  levels. CI did not show this because it builds the tests with
  `opt-level=1`.
- `Aligner::backtrace_old` called itself once per diagonal of the chain, as
  upstream does: 270 bytes each in a release build, so alignments with more
  than about 7000 gaps aborted (a 400,000 letter pair with a gap every 30
  letters; upstream aligns it). It is a loop over a vector now.

Measured high-water marks afterwards: release 0.33 MB for the thread that
drives the search and 0.06 MB for workers, at any sequence length tried; debug
1.05 MB over all integration tests. The default stack size therefore stays.
