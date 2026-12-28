//! Round 17 audit regressions exercised through the executable.
//!
//! Fixtures in `tests/data/round17/`:
//! - `r6.fna` (a 276-nt read) and `r6_targets.faa` (the 25 proteins it
//!   hits): at `-F 1` one HSP ends `.../1`, a frameshift op one codon past
//!   the shorter frame followed by a match in the longer frame.
//! - `chim3_1083.fna`: the round-16 chimeric read cut to 1083 nt, so its
//!   frames -1 (361 letters) and -3 (360 letters) differ in length; with
//!   `chim3_targets.faa`.
//! - `z_query.faa` / `z_target.faa`: a query whose only non-standard
//!   letter is a Z aligned to an A of the target (`--linclust-20`).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round17-{label}-{}", std::process::id()));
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
        .join("tests/data/round17")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

/// Run a command with `-p 1 --quiet -o <out>`.
fn run_to(dir: &WorkDir, out: &str, args: &[&str]) -> PathBuf {
    let path = dir.join(out);
    let mut all = args.to_vec();
    all.extend_from_slice(&["-p", "1", "--quiet", "-o", path.to_str().unwrap()]);
    run_ok(dir.path(), &all);
    path
}

/// Run a command with `-p 1 --quiet -o <out>` and return the output file.
fn search(dir: &WorkDir, out: &str, args: &[&str]) -> String {
    std::fs::read_to_string(run_to(dir, out, args)).unwrap()
}

fn tmp(dir: &WorkDir) -> String {
    let path = dir.join("tmp");
    std::fs::create_dir_all(&path).unwrap();
    path.to_str().unwrap().to_string()
}

const FS_FIELDS: &[&str] = &[
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart",
    "send", "evalue", "bitscore", "qframe", "btop", "score", "corrected_bitscore",
];

fn with_fields<'a>(args: &[&'a str], fields: &[&'a str]) -> Vec<&'a str> {
    let mut all = args.to_vec();
    all.push("-f");
    all.push("6");
    all.extend_from_slice(fields);
    all
}

/// R17-RV-1: a frameshift op that sits one codon past the shorter frame
/// reads no query letter; `parse` (blocked join, `view`) must accept it.
#[test]
fn low_frameshift_penalty_blocked_and_view_match_single_block() {
    let dir = WorkDir::new("fs");
    let (q, d) = (data("r6.fna"), data("r6_targets.faa"));
    let t = tmp(&dir);
    for penalty in ["1", "3", "5"] {
        let base = ["blastx", "-q", &q, "-d", &d, "-F", penalty, "-t", &t];
        let single = search(&dir, "single.tsv", &with_fields(&base, FS_FIELDS));
        assert_eq!(single.lines().count(), 25, "-F {penalty}");
        let mut blocked_args = base.to_vec();
        blocked_args.extend_from_slice(&["-b", "0.000001", "-c", "1"]);
        let blocked = search(&dir, "blocked.tsv", &with_fields(&blocked_args, FS_FIELDS));
        assert_eq!(single, blocked, "-F {penalty}: blocked differs from single block");

        let daa = dir.join("r6.daa");
        let mut daa_args = base.to_vec();
        daa_args.extend_from_slice(&["-f", "100"]);
        run_to(&dir, "r6.daa", &daa_args);
        let view = search(
            &dir,
            "view.tsv",
            &with_fields(&["view", "-a", daa.to_str().unwrap()], FS_FIELDS),
        );
        assert_eq!(single, view, "-F {penalty}: view differs from the search");
    }
}

/// The end-of-alignment check still rejects corrupt records cleanly.
#[test]
fn corrupt_frameshift_daa_fails_without_panic() {
    let dir = WorkDir::new("corrupt");
    let t = tmp(&dir);
    let (q, d) = (data("r6.fna"), data("r6_targets.faa"));
    run_to(
        &dir,
        "r6.daa",
        &["blastx", "-q", &q, "-d", &d, "-F", "1", "-t", &t, "-f", "100"],
    );
    let original = std::fs::read(dir.join("r6.daa")).unwrap();
    // Header1 (16) + header2; alignment records follow.
    let begin = 2500.min(original.len() / 2);
    let mut errors = 0;
    for (n, position) in (begin..original.len() - 200).step_by(37).enumerate() {
        let mut bytes = original.clone();
        bytes[position] ^= [0xff, 0x3f, 0xc0, 0x01][n % 4];
        let path = dir.file("c.daa", &bytes);
        for format in [&["6", "qseqid", "evalue", "qseq_translated", "btop"][..], &["0"][..]] {
            let mut args = vec!["view", "-a", path.as_str(), "--quiet", "-o", "out.txt", "-f"];
            args.extend_from_slice(format);
            let output = diamond(dir.path(), &args);
            let code = output.status.code();
            assert!(
                matches!(code, Some(0) | Some(1)),
                "byte {position}: exit {code:?}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            if code == Some(1) {
                errors += 1;
            }
        }
    }
    assert!(errors > 0, "no mutation was rejected");
}

/// R17-RV-2: the query-def is cut at \x01 before escaping.
#[test]
fn xml_query_def_is_cut_before_escaping() {
    let dir = WorkDir::new("xml");
    let seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDW";
    let db = dir.file("db.fa", format!(">s1 desc\n{seq}\n").as_bytes());
    for (title, expected) in [
        ("q1 prot A&B\x01q2 other", "q1 prot A&amp;B"),
        ("q1 a\x02\x01q2 other", "q1 a\u{fffd}"),
        ("q1 <x> & \"y\"", "q1 &lt;x&gt; &amp; &quot;y&quot;"),
        ("q1 plain\x01q2 other", "q1 plain"),
    ] {
        let q = dir.file("q.fa", format!(">{title}\n{seq}\n").as_bytes());
        let out = search(&dir, "out.xml", &["blastp", "-q", &q, "-d", &db, "-f", "5"]);
        let line = out
            .lines()
            .find(|line| line.contains("<BlastOutput_query-def>"))
            .unwrap();
        assert_eq!(
            line.trim(),
            format!("<BlastOutput_query-def>{expected}</BlastOutput_query-def>")
        );
    }
}

/// DV-2: fields a DAA has no data for are refused in `view`.
#[test]
fn view_refuses_fields_without_daa_data() {
    let dir = WorkDir::new("refuse");
    let t = tmp(&dir);
    let (q, d) = (data("chim3_1083.fna"), data("chim3_targets.faa"));
    run_to(&dir, "c.daa", &["blastx", "-q", &q, "-d", &d, "-t", &t, "-f", "100"]);
    let daa = dir.join("c.daa");
    for field in ["qnum", "snum", "full_sseq"] {
        let error = run_err(
            dir.path(),
            &["view", "-a", daa.to_str().unwrap(), "-f", "6", "qseqid", field, "--quiet"],
        );
        assert!(
            error.contains(&format!("Output field {field} is not supported for the DAA format.")),
            "{field}: {error}"
        );
    }
}

/// DV-2/DV-3: `view` e-values use the HSP's own frame length and
/// corrected_bitscore is computed, as in the search.
#[test]
fn view_evalue_and_corrected_bitscore_match_search() {
    let dir = WorkDir::new("evalue");
    let t = tmp(&dir);
    let fields = [
        "qseqid", "sseqid", "qframe", "qstart", "qend", "evalue", "bitscore", "score",
        "corrected_bitscore",
    ];
    for (q, d, extra) in [
        (data("chim3_1083.fna"), data("chim3_targets.faa"), &[][..]),
        (data("chim3_1083.fna"), data("chim3_targets.faa"), &["-F", "15"][..]),
        (data("r6.fna"), data("r6_targets.faa"), &["-F", "1"][..]),
    ] {
        let mut base = vec!["blastx", "-q", q.as_str(), "-d", d.as_str(), "-t", t.as_str()];
        base.extend_from_slice(extra);
        let direct = search(&dir, "direct.tsv", &with_fields(&base, &fields));
        if extra.is_empty() {
            // Frame -3 is one letter shorter than frame -1 here.
            assert!(direct.lines().any(|line| line.split('\t').nth(2) == Some("-3")));
        }
        assert!(direct
            .lines()
            .all(|line| line.split('\t').nth(8) != Some("0.0")));
        let mut daa_args = base.clone();
        daa_args.extend_from_slice(&["-f", "100"]);
        run_to(&dir, "x.daa", &daa_args);
        let daa = dir.join("x.daa");
        let view = search(
            &dir,
            "view.tsv",
            &with_fields(&["view", "-a", daa.to_str().unwrap()], &fields),
        );
        assert_eq!(direct, view, "{extra:?}");
        // Single-block and blocked frameshift searches agree too.
        let mut blocked = base.clone();
        blocked.extend_from_slice(&["-b", "0.000001", "-c", "1"]);
        let blocked = search(&dir, "blocked.tsv", &with_fields(&blocked, &fields));
        assert_eq!(direct, blocked, "{extra:?}");
    }
}

/// DV-3: a `-F` DAA records the frameshift penalty in header2 `reserved1`
/// (file offset 84); merge-daa keeps it, plain searches write 0.
#[test]
fn frameshift_daa_header_records_penalty() {
    let dir = WorkDir::new("header");
    let t = tmp(&dir);
    let (q, d) = (data("r6.fna"), data("r6_targets.faa"));
    let reserved1 = |path: &Path| {
        let bytes = std::fs::read(path).unwrap();
        i32::from_le_bytes(bytes[84..88].try_into().unwrap())
    };
    run_to(&dir, "f.daa", &["blastx", "-q", &q, "-d", &d, "-t", &t, "-F", "15", "-f", "100"]);
    run_to(&dir, "p.daa", &["blastx", "-q", &q, "-d", &d, "-t", &t, "-f", "100"]);
    assert_eq!(reserved1(&dir.join("f.daa")), 15);
    assert_eq!(reserved1(&dir.join("p.daa")), 0);
    let f = dir.join("f.daa");
    let merged = dir.join("m.daa");
    run_ok(
        dir.path(),
        &[
            "merge-daa",
            "--in",
            f.to_str().unwrap(),
            "-o",
            merged.to_str().unwrap(),
            "--quiet",
        ],
    );
    assert_eq!(reserved1(&merged), 15);
}

/// BP-1: B/J/Z seed as reduction bucket 0 (`A`), as upstream's
/// `Reduction::map_`, in the double-indexed search like `--algo 1`.
#[test]
fn ambiguous_letters_seed_like_upstream() {
    let dir = WorkDir::new("bjz");
    let (q, d) = (data("z_query.faa"), data("z_target.faa"));
    let fields = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore"];
    let double = search(
        &dir,
        "double.tsv",
        &with_fields(&["blastp", "-q", &q, "-d", &d, "--linclust-20"], &fields),
    );
    assert_eq!(double.lines().count(), 1, "{double}");
    assert!(double.starts_with("v5\tdom1353_t3\t50.2\t295\t"), "{double}");
    let query_indexed = search(
        &dir,
        "algo1.tsv",
        &with_fields(&["blastp", "-q", &q, "-d", &d, "--linclust-20", "--algo", "1"], &fields),
    );
    assert_eq!(double, query_indexed);
}
