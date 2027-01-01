# Deviations from upstream DIAMOND

- Format: 1
- Upstream: DIAMOND 2.1.24, commit 23d27d1bd210
- Audited: 2026-12-30, 28 rounds
- Not covered: unknown

Intended differences that are not due to upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). Old IDs, with the
audit round, are those of [AUDIT_DECISIONS.md](AUDIT_DECISIONS.md), which has the reasons and alternatives.

### DIAMOND-D001: `--ext full` works with `--comp-based-stats 5`
- Reason: feature
- Output: content
- Upstream: fails with "Traceback with adjusted matrix not supported"
- Here: gives the same output as the banded extension

AUDIT_DECISIONS.md, round 2.

### DIAMOND-D002: A mapped taxid missing from `nodes.dmp` is tolerated
- Reason: feature
- Output: content
- Upstream: fails rank and lineage fields with "No taxonomy node found for taxon id N"
- Here: prints `0` (`sskingdoms`, `skingdoms`, `sphylums`) or `N/A` (`slineages`, `s<rank>`) and exits 0
- Old ID: P2-6 (round 4), R16-RV-3 (round 16)

A taxonmap and `nodes.dmp` from different NCBI dumps are common, and one stale accession should not cost the whole run. For
`--taxon-k` such a target has species 0, also with `-F`. `staxids`, `sscinames` and `-f 102` are as in upstream.

### DIAMOND-D003: A `.dmnd` piped to `cluster -d -` is recognised
- Reason: feature
- Output: content
- Upstream: always reads standard input as FASTA
- Here: copies it to a temporary file, and clusters it as a `.dmnd`

AUDIT_DECISIONS.md, round 4. Not compared further with upstream.

### DIAMOND-D004: `-c/--index-chunks` above 1024 is clamped
- Reason: performance
- Output: none
- Upstream: accepts any value, and sizes the seed partitions by it
- Here: uses 1024 chunks for larger values
- Old ID: F2-1 (round 5)

The results do not depend on the number of chunks; `-c 2147483647` used 36 GB.

### DIAMOND-D005: `-g/--global-ranking` is capped at the number of database sequences
- Reason: performance
- Output: none
- Upstream: allocates `queries x N` entries for any `N`
- Here: allocates at most one entry per query and database sequence
- Old ID: F2-2 (round 5)

No query can have more entries than that. Widths above 2^60-1 are not capped and fail as in upstream, see DIAMOND-B101.

### DIAMOND-D006: `getseq --seq 0` is an error
- Reason: safety
- Output: none
- Upstream: prints nothing
- Here: fails with "Invalid sequence number: 0"

AUDIT_DECISIONS.md, round 6. It follows from the strict parsing of numbers.

### DIAMOND-D007: The `-o` file is kept when option validation fails
- Reason: safety
- Output: none
- Upstream: truncates the file before it reports the error
- Here: does not create or truncate it

AUDIT_DECISIONS.md, round 6. No valid run is affected.

### DIAMOND-D008: OS byte in gzip headers
- Reason: portability
- Output: none
- Upstream: writes 0x13
- Here: writes 0x03

AUDIT_DECISIONS.md, round 6. The byte is informational, and the decompressed content is the same.

### DIAMOND-D009: Names of `--multiprocessing` work files
- Reason: api
- Output: none
- Upstream: `align_todo_000000`
- Here: `align_todo_0`

AUDIT_DECISIONS.md, round 6. Workers of the two programs cannot be mixed in one run in any case.

### DIAMOND-D010: An output file that is also an input is refused
- Reason: safety
- Output: content
- Upstream: truncates the input; `cluster -d x -o x` completes when there is a single superblock, as the input was loaded before
- Here: fails before anything is opened
- Old ID: EP-3 (round 8), R9-RR-1 (round 9)

Checked for `-o` against the database, `--clusters` and `--daa`, and for `--un`/`--al` against the database in `blastp` and
`blastx`. `-q` is not checked, as queries are read before the output is opened.

### DIAMOND-D011: DAA to a standard output that is not a regular file fails at once
- Reason: safety
- Output: none
- Upstream: fails late, in `ftell`, with a truncated file
- Here: reports the error before anything is written
- Old ID: OP-2 (round 11)

The condition is the same.

### DIAMOND-D012: `--no-unlink` files are removed when a run fails part-way
- Reason: api
- Output: none
- Upstream: leaves those that were not yet read
- Here: removes them; a killed run still leaves them

AUDIT_DECISIONS.md, round 13. The option is a debugging aid.

### DIAMOND-D013: A reversed interval is ignored in the interval partition of range culling
- Reason: safety
- Output: none
- Upstream: overwrites the node at the end of the interval
- Here: does nothing
- Old ID: RM-1 (round 15)

No difference in output was seen: the only case observed has an end below 0.

### DIAMOND-D014: DAA files of `-F` searches store the frameshift penalty
- Reason: feature
- Output: formatting
- Upstream: writes 0 in the `reserved1` field of the second header, and never reads it
- Here: writes the penalty there (file offsets 84 to 87)
- Old ID: DV-3 (round 17)

`view` needs it to compute the e-values of the search, see DIAMOND-B136. Upstream can still read the files. For a `-F` DAA
written by upstream, `view` uses the HSP's own frame length for HSPs without a frameshift, a difference of one codon.

### DIAMOND-D015: `approx_pident` at exact ties
- Reason: determinism
- Output: numeric
- Upstream: the arm64 build fuses `raw/m*16.56 + 11.41` into one operation
- Here: rounds twice, as an x86-64 build without FMA

AUDIT_DECISIONS.md, rounds 17 and 25. This changed 5 of 2689 and 12 of 126399 rows, by 0.1.

### DIAMOND-D016: Order of tied seed hits in `--global-ranking`
- Reason: determinism
- Output: content
- Upstream: `std::sort` leaves the order of equal elements to the C++ library
- Here: stable sorts, so ties keep their input order
- Old ID: TO-1, TO-2 (round 23)

In `blastx`, seed hits of different frames can tie. The order then decides the frame of an entry, and with `-g N` which
targets are kept.

### DIAMOND-D017: Order of MCL clusters and of their members
- Reason: determinism
- Output: order
- Upstream: the order of an `unordered_set` and of `std::sort`
- Here: members in ascending order, components of equal size in the order of their first member
- Old ID: TO-3 (round 23)

Not compared with upstream, whose reference binary was built without `WITH_MCL`.

### DIAMOND-D018: Order of tied diagonals in chaining
- Reason: determinism
- Output: content
- Upstream: `std::sort` leaves the order of equal elements to the C++ library
- Here: stable sorts
- Old ID: R10-RR-1 (round 10)

Another copy with an equal score can be reported for perfect tandem repeats. Earlier versions of the port replayed the order
of libc++; this was removed in round 23 ("no C++ library emulation").

### DIAMOND-D019: Order of tied k-mers in sketches
- Reason: determinism
- Output: content
- Upstream: `std::sort` by hash leaves the order of equal k-mers to the C++ library
- Here: ties keep the order of the sequence
- Old ID: CF-1 (round 22)

`--lin-stage1` extends only one copy of a repeated seed in a query, and with the sketches of `--faster` this can be another
copy than in upstream. This can change clusters with `--cluster-steps faster_lin --linclust-banded-ext`. The port replayed
libc++ in round 22; round 23 removed that.

### DIAMOND-D020: Row order of `realign`, `recluster` and `reassign` with several member blocks
- Reason: determinism
- Output: order
- Upstream: rows of one centroid come in the order of the `priority_queue` of the C++ library
- Here: rows come in block order

AUDIT_DECISIONS.md, round 23. The set of rows is the same.

### DIAMOND-D021: Arithmetic of the dense MCL expansion
- Reason: determinism
- Output: numeric
- Upstream: Eigen, whose results depend on SIMD packets, memory alignment and the cache size of the CPU
- Here: plain sequential `f32` arithmetic

AUDIT_DECISIONS.md, rounds 23 and 24. Not compared with upstream, whose reference binary was built without `WITH_MCL`.

### DIAMOND-D022: No fused multiply-add in the ALP area and the corrected bit score
- Reason: determinism
- Output: numeric
- Upstream: the compiler may fuse `a*b + c`, depending on the build
- Here: never fuses
- Old ID: ES-1 (round 24)

`corrected_bitscore` moved by at most 3 ULP when this was changed; no text output changed.

### DIAMOND-D023: Random numbers
- Reason: determinism
- Output: numeric
- Upstream: C `rand()`, which differs between C libraries
- Here: MT19937-64 with a fixed seed
- Old ID: ES-2 (round 24)

Used in the Lambda calculation of tantan and in `random-seqs`. Lambda is bit-identical for BLOSUM62, BLOSUM80, BLOSUM90 and
PAM30, and moved by 1 to 53 ULP for some other matrices. No masking decision changed in the comparisons.

### DIAMOND-D024: Order of full-matrix output does not depend on the CPU
- Reason: determinism
- Output: order
- Upstream: targets come in the order in which SIMD lanes finish, so it depends on the vector width of the build
- Here: always the order of 128-bit lanes (SSE4.1, NEON)

AUDIT_DECISIONS.md, "CI fixes" (2026-12-29), `ORDER_CHANNELS`. Differs only from upstream's AVX2 build, in `realign` and
`--ext full`.

### DIAMOND-D025: Traceback kernels follow the same rules on every CPU
- Reason: determinism
- Output: content
- Upstream: the AVX2 kernels differ from the others: the byte tier saturates when the query bias is added, and adjacent insertion runs are merged
- Here: the rules of the 128-bit kernels everywhere

AUDIT_DECISIONS.md, "CPU-independent traceback rules". The scores can differ only with custom matrices near the byte limits.
Upstream's AVX2 build was not run.

### DIAMOND-D026: Hits are kept in memory by default
- Reason: performance
- Output: none
- Upstream: `blastp` keeps its hit buffer on disk
- Here: `blastp` and `blastx` keep hits in memory until the process uses 16 GB, then move them to disk

See README.md. `--memory-limit 0G` starts on disk.

### DIAMOND-D027: `DIAMOND_SIMD` environment variable
- Reason: feature
- Output: none
- Upstream: does not exist
- Here: can lower the SIMD level, for tests

See README.md. Every level gives the same output.
