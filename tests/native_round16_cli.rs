//! Round 16 audit regressions exercised through the executable.
//!
//! Fixtures: `tests/data/round16/chim3.fna` (a chimeric read with frameshifts
//! whose frame -3 HSP ends past its frame) and `chim3_targets.faa` (the 25
//! proteins it hits); the round-15 taxonomy set in `tests/data/round15/`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round16-{label}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        WorkDir(directory)
    }
    fn path(&self) -> &Path {
        &self.0
    }
    fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
    fn file(&self, name: &str, contents: &[u8]) -> String {
        let path = self.join(name);
        std::fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_string()
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn diamond(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn run_ok(directory: &Path, args: &[&str]) -> Output {
    let output = diamond(directory, args);
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn run_err(directory: &Path, args: &[&str]) -> String {
    let output = diamond(directory, args);
    assert!(!output.status.success(), "diamond {:?} unexpectedly succeeded", args);
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

/// Run a command with `-p 1 --quiet -o <out>` and return the output file.
fn search(dir: &WorkDir, out: &str, args: &[&str]) -> String {
    let path = dir.join(out);
    let mut all = args.to_vec();
    all.extend_from_slice(&["-p", "1", "--quiet", "-o", path.to_str().unwrap()]);
    run_ok(dir.path(), &all);
    std::fs::read_to_string(path).unwrap()
}

fn makedb_tax(dir: &WorkDir, name: &str, map: &str) -> String {
    let db = dir.join(name);
    run_ok(
        dir.path(),
        &[
            "makedb",
            "--in",
            &data("round15/ref.faa"),
            "-d",
            db.to_str().unwrap(),
            "--taxonmap",
            map,
            "--taxonnodes",
            &data("round15/nodes.dmp"),
            "--taxonnames",
            &data("round15/names.dmp"),
            "--quiet",
        ],
    );
    format!("{}.dmnd", db.to_str().unwrap())
}

const TAX_FIELDS: [&str; 7] = ["-f", "6", "qseqid", "sseqid", "staxids", "evalue", "bitscore"];
const BLOCKED: [&str; 4] = ["-b", "0.000001", "-c", "1"];

/// FD-1 (upstream bug): `view` of a `-F` DAA printed the single-frame
/// translation for `qseq_translated` (and aborted when a frameshift moved the
/// HSP end past the frame). It now walks the transcript, as the search does.
#[test]
fn frameshift_view_prints_search_qseq_translated() {
    let dir = WorkDir::new("fd1");
    let query = data("round16/chim3.fna");
    let db = data("round16/chim3_targets.faa");
    let fields = [
        "-f", "6", "qseqid", "sseqid", "qstart", "qend", "sstart", "send", "qframe", "btop",
        "qseq_translated", "score",
    ];
    let mut direct_args = vec!["blastx", "-q", query.as_str(), "-d", db.as_str(), "-F", "15"];
    direct_args.extend_from_slice(&fields);
    let direct = search(&dir, "direct.tsv", &direct_args);
    assert_eq!(direct.lines().count(), 25);
    let daa = dir.join("r.daa");
    run_ok(
        dir.path(),
        &[
            "blastx", "-q", &query, "-d", &db, "-F", "15", "-f", "100", "-p", "1", "--quiet",
            "-o", daa.to_str().unwrap(),
        ],
    );
    let mut view_args = vec!["view", "-a", daa.to_str().unwrap()];
    view_args.extend_from_slice(&fields);
    assert_eq!(search(&dir, "view.tsv", &view_args), direct);
}

/// FD-1: blastx without `-F` (no frameshift ops) keeps the range-based
/// `qseq_translated` in `view`.
#[test]
fn plain_blastx_view_qseq_translated_unchanged() {
    let dir = WorkDir::new("fd1plain");
    let query = data("round16/chim3.fna");
    let db = data("round16/chim3_targets.faa");
    let daa = dir.join("r.daa");
    run_ok(
        dir.path(),
        &[
            "blastx", "-q", &query, "-d", &db, "-f", "100", "-p", "1", "--quiet", "--masking", "0",
            "-o", daa.to_str().unwrap(),
        ],
    );
    let fields = ["-f", "6", "qseqid", "sseqid", "qstart", "qend", "qframe", "qseq_translated"];
    let mut direct_args = vec!["blastx", "-q", query.as_str(), "-d", db.as_str(), "--masking", "0"];
    direct_args.extend_from_slice(&fields);
    let direct = search(&dir, "direct.tsv", &direct_args);
    assert!(!direct.is_empty());
    let mut view_args = vec!["view", "-a", daa.to_str().unwrap()];
    view_args.extend_from_slice(&fields);
    assert_eq!(search(&dir, "view.tsv", &view_args), direct);
}

/// R16-RV-1: blocks that go through the join are spilled per query; output is
/// unchanged (single block equals one-sequence blocks, `-k 0` blocked equals
/// `-k 0` single block), for blastp and blastx.
#[test]
fn spilled_join_blocks_keep_output() {
    let dir = WorkDir::new("rv1");
    let db = makedb_tax(&dir, "full", &data("round15/map_full.tsv"));
    for (command, query) in [("blastp", data("round15/q.faa")), ("blastx", data("round15/q.fna"))] {
        for extra in [&["--taxon-k", "1"][..], &["-k", "0"], &["--taxon-k", "2", "-k", "3"]] {
            let mut args = vec![command, "-q", query.as_str(), "-d", db.as_str()];
            args.extend_from_slice(&TAX_FIELDS);
            args.extend_from_slice(extra);
            let single = search(&dir, "single.tsv", &args);
            args.extend_from_slice(&BLOCKED);
            let blocked = search(&dir, "blocked.tsv", &args);
            assert!(!single.is_empty());
            assert_eq!(single, blocked, "{command} {extra:?}");
        }
    }
}

/// R16-RV-2: targets without a taxonomy mapping form one group (species 0)
/// capped at k, independent of `-b`.
#[test]
fn taxon_k_caps_unmapped_targets_as_one_group() {
    let dir = WorkDir::new("rv2");
    // Leave every fourth reference unmapped.
    let map = std::fs::read_to_string(data("round15/map_full.tsv")).unwrap();
    let partial: String = map
        .lines()
        .enumerate()
        .filter(|(i, _)| *i == 0 || i % 4 != 1)
        .map(|(_, line)| format!("{line}\n"))
        .collect();
    let unmapped: Vec<String> = map
        .lines()
        .enumerate()
        .filter(|(i, _)| *i != 0 && i % 4 == 1)
        .map(|(_, line)| line.split('\t').nth(1).unwrap().to_string())
        .collect();
    let map_path = dir.file("partial.tsv", partial.as_bytes());
    let db = makedb_tax(&dir, "part", &map_path);
    let query = data("round15/q.faa");
    let mut base = vec!["blastp", "-q", query.as_str(), "-d", db.as_str()];
    base.extend_from_slice(&TAX_FIELDS);
    let unculled = search(&dir, "unculled.tsv", &base);
    let unmapped_rows = |text: &str| -> std::collections::BTreeMap<String, usize> {
        let mut counts = std::collections::BTreeMap::new();
        for line in text.lines() {
            let fields: Vec<&str> = line.split('\t').collect();
            if unmapped.iter().any(|acc| acc == fields[1]) {
                *counts.entry(fields[0].to_string()).or_insert(0) += 1;
            }
        }
        counts
    };
    assert!(unmapped_rows(&unculled).values().any(|&n| n > 1));
    for k in ["1", "2"] {
        let mut args = base.clone();
        args.extend_from_slice(&["--taxon-k", k]);
        let single = search(&dir, "single.tsv", &args);
        args.extend_from_slice(&BLOCKED);
        let blocked = search(&dir, "blocked.tsv", &args);
        assert_eq!(single, blocked, "--taxon-k {k}");
        let counts = unmapped_rows(&single);
        assert!(!counts.is_empty());
        let cap: usize = k.parse().unwrap();
        assert!(counts.values().all(|&n| n <= cap), "--taxon-k {k}: {counts:?}");
    }
}

/// R16-RV-3: a taxid missing from nodes.dmp on a *hit* target gets species 0
/// with `-F` as without it (P2-6 tolerance); upstream fails the run.
#[test]
fn frameshift_taxon_k_tolerates_stale_taxid_on_hit_target() {
    let dir = WorkDir::new("rv3");
    let map = std::fs::read_to_string(data("round15/map_full.tsv")).unwrap();
    let stale: String = map
        .lines()
        .map(|line| {
            if line.starts_with("ACC033\t") {
                "ACC033\tACC033.1\t9999999\t0\n".to_string()
            } else {
                format!("{line}\n")
            }
        })
        .collect();
    let map_path = dir.file("stale.tsv", stale.as_bytes());
    let db = makedb_tax(&dir, "stale", &map_path);
    let query = data("round15/q.fna");
    for frameshift in [&[][..], &["-F", "15"]] {
        let mut args = vec!["blastx", "-q", query.as_str(), "-d", db.as_str()];
        args.extend_from_slice(&TAX_FIELDS);
        args.extend_from_slice(frameshift);
        args.extend_from_slice(&["--taxon-k", "1"]);
        let single = search(&dir, "single.tsv", &args);
        assert!(single.contains("\tACC033.1\t"), "{frameshift:?}");
        args.extend_from_slice(&BLOCKED);
        assert_eq!(search(&dir, "blocked.tsv", &args), single, "{frameshift:?}");
    }
}

fn custom_matrix_search(dir: &WorkDir, name: &str, matrix: &[u8]) -> Output {
    let path = dir.file(name, matrix);
    let query = data("round15/q.faa");
    let db = data("round15/ref.faa");
    let out = dir.join("m.tsv");
    diamond(
        dir.path(),
        &[
            "blastp", "-q", &query, "-d", &db, "--custom-matrix", &path, "--gapopen", "11",
            "--gapextend", "1", "-p", "1", "--quiet", "-o", out.to_str().unwrap(),
        ],
    )
}

/// F3-1 (upstream bug): a custom matrix that ends before its last rows (no
/// final newline), or whose last cell is not a number, is rejected.
#[test]
fn custom_matrix_rejects_missing_rows_and_bad_last_cell() {
    let dir = WorkDir::new("f31");
    let letters = "ARNDCQEGHILKMFPSTWYVBZX*";
    let mut full = format!("   {}\n", letters.chars().map(|c| format!("{c} ")).collect::<String>());
    for a in letters.chars() {
        full.push(a);
        for b in letters.chars() {
            full.push_str(if a == b { "  4" } else { " -1" });
        }
        full.push('\n');
    }
    for (name, matrix) in [("full.txt", full.clone()), ("nonl.txt", full.trim_end().to_string())] {
        let output = custom_matrix_search(&dir, name, matrix.as_bytes());
        assert!(output.status.success(), "{name}: {}", String::from_utf8_lossy(&output.stderr));
    }
    let lines: Vec<&str> = full.lines().collect();
    let truncated = lines[..6].join("\n");
    let mut bad_last = full.trim_end().to_string();
    bad_last.truncate(bad_last.len() - 2);
    bad_last.push_str(" -");
    let bad_last_x = format!("{}x\n", &full.trim_end()[..full.trim_end().len() - 2]);
    for (name, matrix) in [
        ("truncated.txt", truncated),
        ("badlast.txt", bad_last),
        ("badlastx.txt", bad_last_x),
    ] {
        let output = custom_matrix_search(&dir, name, matrix.as_bytes());
        assert!(!output.status.success(), "{name} accepted");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("Invalid custom scoring matrix file format."),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

const S1: &str = "MKVLAAGIVGLLLAQWERTYIPASDFGHKLCVNMPQRSTWYACDEFGHIKLMNPQ";
const S2: &str = "WWHHCCMMPPYYFFRRKKEEDDQQNNGGSSTTAAVVIILLWHCMPYFRKEDQNGSTAV";

/// F3-2: a CRLF record with one blank line is the LF record `>a\n\n`
/// ("Missing fields in input line") in every path.
#[test]
fn crlf_blank_sequence_line_matches_lf() {
    let dir = WorkDir::new("f32");
    let q = dir.file("q.fa", format!(">q1\n{S1}\n>q2\n{S2}\n").as_bytes());
    for (name, text) in [
        ("lf.fa", format!(">b\n{S1}\n>a\n\n>c\n{S2}\n")),
        ("crlf.fa", format!(">b\r\n{S1}\r\n>a\r\n\r\n>c\r\n{S2}\r\n")),
        ("mixed.fa", format!(">b\n{S1}\n>a\n\r\n>c\n{S2}\n")),
        ("last.fa", format!(">b\r\n{S1}\r\n>c\r\n{S2}\r\n>a\r\n\r\n")),
    ] {
        let path = dir.file(name, text.as_bytes());
        let db = dir.join("x");
        let out = dir.join("o.tsv");
        let out = out.to_str().unwrap();
        for args in [
            vec!["makedb", "--in", path.as_str(), "-d", db.to_str().unwrap()],
            vec!["blastp", "-q", q.as_str(), "-d", path.as_str(), "-o", out],
            vec!["blastp", "-q", path.as_str(), "-d", q.as_str(), "-o", out],
            vec!["cluster", "-d", path.as_str(), "-o", out],
        ] {
            let stderr = run_err(dir.path(), &args);
            assert!(stderr.contains("Missing fields in input line"), "{name} {args:?}: {stderr}");
        }
    }
}

/// F3-2/F3-4: a record whose sequence lines are all blank (`>a\n\n\n`, or
/// the CRLF form) has a sequence of length 0. makedb drops it (as upstream);
/// a FASTA database keeps its OID, so later records keep their names
/// (upstream shifts them: wrong cluster members and unaligned targets).
#[test]
fn empty_sequence_records_keep_numbering() {
    let dir = WorkDir::new("f34");
    let q = dir.file("q.fa", format!(">q1\n{S1}\n").as_bytes());
    for (name, text) in [
        ("lf.fa", format!(">b\n{S1}\n>a\n\n\n>c\n{S2}\n")),
        ("crlf.fa", format!(">b\r\n{S1}\r\n>a\r\n\r\n\r\n>c\r\n{S2}\r\n")),
    ] {
        let path = dir.file(name, text.as_bytes());
        let db = dir.join("x");
        run_ok(dir.path(), &["makedb", "--in", &path, "-d", db.to_str().unwrap(), "--quiet"]);
        let dmnd = format!("{}.dmnd", db.to_str().unwrap());
        let seqs = search(&dir, "seqs.fa", &["getseq", "-d", &dmnd]);
        assert_eq!(seqs, format!(">b\n{S1}\n>c\n{S2}\n"), "{name}");
        let clusters = search(&dir, "clusters.tsv", &["cluster", "-d", &path]);
        assert_eq!(clusters, "b\tb\na\ta\nc\tc\n", "{name}");
        let unaligned = dir.join("unaligned.fa");
        let hits = search(
            &dir,
            "hits.tsv",
            &[
                "blastp", "-q", &q, "-d", &path, "-f", "6", "qseqid", "sseqid", "--unaligned-targets",
                unaligned.to_str().unwrap(),
            ],
        );
        assert_eq!(hits, "q1\tb\n", "{name}");
        let unaligned = std::fs::read_to_string(unaligned).unwrap();
        assert_eq!(unaligned, "a\nc\n", "{name}");
    }
}

/// F3-5 (upstream bug): C0 control bytes in titles are replaced with U+FFFD
/// in XML output, so `-f 5` stays well-formed XML 1.0.
#[test]
fn xml_replaces_control_characters_in_titles() {
    let dir = WorkDir::new("f35");
    let q = dir.file("q.fa", format!(">q1 query\x02two\x1fx\n{S1}\n").as_bytes());
    let db = dir.file("db.fa", format!(">s1 desc\x1fone\x0btwo\ttab\n{S1}\n").as_bytes());
    let daa = dir.join("r.daa");
    let xml = search(&dir, "o.xml", &["blastp", "-q", &q, "-d", &db, "-f", "5"]);
    run_ok(
        dir.path(),
        &["blastp", "-q", &q, "-d", &db, "-f", "100", "-p", "1", "--quiet", "-o", daa.to_str().unwrap()],
    );
    let view = search(&dir, "v.xml", &["view", "-a", daa.to_str().unwrap(), "-f", "5"]);
    for text in [&xml, &view] {
        assert!(
            !text.bytes().any(|b| b < 0x20 && !matches!(b, b'\t' | b'\n' | b'\r')),
            "control byte in XML"
        );
    }
    assert!(xml.contains("<Iteration_query-def>q1 query\u{FFFD}two\u{FFFD}x</Iteration_query-def>"));
    assert!(xml.contains("<Hit_def>desc\u{FFFD}one\u{FFFD}two\ttab</Hit_def>"));
}
