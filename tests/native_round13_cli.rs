//! Round 13 audit regressions exercised through the executable.

#[path = "support/source_startup.rs"]
mod source_startup;

use source_startup::source_file_stdout_text as stdout_text;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round13-{label}-{}", std::process::id()));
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

/// MS-1: the blastx base band comes from the frame-0 query length for every
/// frame (upstream gapped_score.cpp:127). The 300-nt query translates to
/// 100/99/99 aa; the hit is on a 99-aa frame and needs the band of 30 that
/// the 100-aa frame 0 gives (a 29-residue gap), not 20. Expected row from
/// upstream 2.1.24.
#[test]
fn blastx_band_uses_frame_zero_length() {
    let dir = WorkDir::new("ms1");
    std::fs::write(
        dir.join("q.fna"),
        ">q9\ncgagcttggcagttcggagtttgacattggcaacgagtgcttttccctcgcccacgcggtgccggagtgtaattgcataaccatagcgttaacgcgtcccggaggccctggcggtcctggtggcccaggtggcccaggcgggccaggcctactccgccggcttctgcttgagctacttcggcgacgtctactagaacggcggcgagatcgcgatcggctcctagatgacgatctggggcctggcggacctggaggcccgggggggcctggtggaccaccactactttccttctcaccacg\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("t.faa"),
        ">d261\nNLLGLTWTQRRIQGLHATFQGTLRLTSIISADLGLFIIYQRQMGVVPARFLHLMTYKQRKHGAERRCEHQKFGVGREGKHKKIKHNRGVYLYTIGVLDTEGHDAIKTANDVGPIKCPLGERMESQAHVDPCLDGELEKRSVRIAMILRLGFPKPTILGNFVIYYVTLYITDERKLYLVRPGGPGGPGGPGGPGGPGGPGGPGGPGGPGGPGGPGGPGGPGGKVVQCRVLESATGLDDKLLGLENRDESSVTNLFVAAFKDMGAFGLIETGPRHDEGWCACK\n",
    )
    .unwrap();
    let out = run_ok(
        dir.path(),
        &[
            "blastx", "-q", "q.fna", "-d", "t.faa", "-p", "1", "--quiet", "--masking", "0", "-f",
            "6", "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
            "sstart", "send", "evalue", "bitscore", "btop",
        ],
    );
    assert_eq!(
        String::from_utf8_lossy(&out.stdout),
        stdout_text(
            "q9\td261\t50.8\t65\t3\t1\t83\t277\t175\t210\t2.05e-15\t56.2\t\
             ILAY1TV18L-L-R-R-L-L-L-E-L-L-R-R-R-L-L-E-R-R-R-D-R-D-R-L-L-D-D-D-L-14\n"
        )
    );
}

/// MS-2: a shape mask ending in '0' made the left-most filter reject every
/// seed hit (silent empty output, upstream too); it is refused. Leading
/// zeros only shift the seed and keep working.
#[test]
fn shape_mask_must_end_in_one() {
    let dir = WorkDir::new("ms2");
    std::fs::write(dir.join("q.faa"), format!(">q\n{SEQ}\n")).unwrap();
    std::fs::write(dir.join("r.faa"), format!(">r\n{SEQ}\n")).unwrap();
    let base = ["blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "--shape-mask"];
    for mask in ["110110", "1101100000", "0110110"] {
        let mut args = base.to_vec();
        args.push(mask);
        let output = diamond(dir.path(), &args);
        assert!(!output.status.success(), "{mask}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(&format!(
                "Invalid shape mask '{mask}': the last position must be 1."
            )),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let mut args = base.to_vec();
    args.push("011011");
    let out = run_ok(dir.path(), &args);
    assert!(String::from_utf8_lossy(&out.stdout).starts_with("q\tr\t100"));
}

const SEQ: &str = "FHPCQVVWQTHDQWQDDDVMCWERWCKWPCICCELQFVEWLSFEVWHNEDTWFTSSVWHFRNLIGDVDWFESSRLYCEHQHPQSQNDYWMMHSWRDVKSICLWNLPNARNGYESCHYLFIPNDFRPVKFVVKQNRIFDGFKIASWSKMAAQCNTWAQTYCRVHPPPESPCHPHRGEVYEEWEWYDSNYKDHYAFKNQNSEEMSSSKEFVFDSGIAHANFVAKLVK";

/// R13-RV-2: clustering a .dmnd whose title is blank or starts with
/// whitespace failed with "Missing fields in input line". Upstream's
/// read_seqid_list cleans the title (fix_title: leading bytes < 33 removed,
/// blank -> "N/A") and warns; FASTA input (where upstream aborts) gets the
/// same cleanup.
#[test]
fn clustering_cleans_blank_and_space_led_titles() {
    let dir = WorkDir::new("rv2");
    let s = "MKVLAAGIVGLLLAQPAMAEETKSLTEWLHQHLGNGTTALVNGTAYAVSAWQDAQGRPLHVRLQTLGTRGA";
    for (name, title, warning, member) in [
        ("space", "> x", "Warning: Leading spaces in sequence title", "x"),
        ("blank", ">", "Warning: Blank sequence title", "N/A"),
        ("tab", ">\tx y", "Warning: Leading spaces in sequence title", "x"),
    ] {
        let fasta = format!("{name}.faa");
        std::fs::write(
            dir.join(&fasta),
            format!(">t1\n{s}\n>t2 normal\n{s}KK\n{title}\n{s}A\n"),
        )
        .unwrap();
        run_ok(dir.path(), &["makedb", "--in", &fasta, "-d", name, "--quiet"]);
        let dmnd = format!("{name}.dmnd");
        for (command, db) in [
            ("cluster", dmnd.as_str()),
            ("linclust", dmnd.as_str()),
            ("deepclust", dmnd.as_str()),
            ("cluster", fasta.as_str()),
        ] {
            let out = run_ok(dir.path(), &[command, "-d", db, "-p", "1"]);
            assert_eq!(
                String::from_utf8_lossy(&out.stdout),
                stdout_text(&format!("t2\tt1\nt2\tt2\nt2\t{member}\n")),
                "{command} {db}"
            );
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert_eq!(stderr.matches(warning).count(), 1, "{command} {db}: {stderr}");
        }
    }
}

/// Deterministic protein set: `n` random 200-aa sequences named `{prefix}{i}`;
/// with `mutate`, a 20 % mutated copy of the database set.
fn proteins(prefix: &str, n: usize, mutate: bool) -> String {
    const A: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = 0x5eed_1313_u64;
    let mut next = move || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 33) as usize
    };
    let mut text = String::new();
    for i in 0..n {
        let base: Vec<u8> = (0..200).map(|_| A[next() % 20]).collect();
        let mut mutated = base.clone();
        for letter in mutated.iter_mut() {
            if next() % 5 == 0 {
                *letter = A[next() % 20];
            }
        }
        let seq = if mutate { mutated } else { base };
        text.push_str(&format!(">{prefix}{i}\n{}\n", String::from_utf8(seq).unwrap()));
    }
    text
}

fn mp_inputs(dir: &WorkDir) {
    std::fs::write(dir.join("db.faa"), proteins("s", 60, false)).unwrap();
    std::fs::write(dir.join("q.faa"), proteins("q", 30, true)).unwrap();
    run_ok(dir.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
}

// Not --quiet: the checks below read the message stream on stderr.
const MP_SEARCH: [&str; 11] =
    ["blastp", "-q", "q.faa", "-d", "db.dmnd", "-b", "0.000004", "-c", "1", "-p", "1"];

fn mp_args<'a>(out: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = MP_SEARCH.to_vec();
    args.extend(["-o", out, "--multiprocessing", "--parallel-tmpdir", "ptmp"]);
    args.extend(extra);
    args
}

/// Concatenation of the per-query-block outputs `<out>_<i>`.
fn mp_output(dir: &WorkDir, out: &str) -> (Vec<u8>, usize) {
    let mut text = Vec::new();
    let mut blocks = 0;
    while let Ok(bytes) = std::fs::read(dir.join(&format!("{out}_{blocks}"))) {
        text.extend(bytes);
        blocks += 1;
    }
    (text, blocks)
}

fn lines(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .map(str::to_owned)
        .collect()
}

/// SS-1: --mp-init resets a used --parallel-tmpdir, and the join starts when
/// the distinct chunk ids are complete. Upstream (and the port before) left
/// the done lists of the previous run, so a rerun produced no output (the
/// done count never equalled the chunk count) and stale or duplicate entries
/// started the join before every chunk existed.
#[test]
fn multiprocessing_rerun_and_duplicate_done_entries_complete() {
    let dir = WorkDir::new("mp-rerun");
    mp_inputs(&dir);
    std::fs::create_dir(dir.join("ptmp")).unwrap();
    let mut plain = MP_SEARCH.to_vec();
    plain.extend(["-o", "full.tsv"]);
    run_ok(dir.path(), &plain);
    let full = std::fs::read(dir.join("full.tsv")).unwrap();
    assert!(!full.is_empty());

    run_ok(dir.path(), &mp_args("a.tsv", &["--mp-init"]));
    let chunks = lines(&dir.join("ptmp/align_todo_0")).len();
    assert!(chunks >= 2, "need several reference chunks, got {chunks}");
    assert!(dir.join("ptmp/align_todo_1").exists(), "need several query blocks");
    run_ok(dir.path(), &mp_args("a.tsv", &[]));
    let (fresh, blocks) = mp_output(&dir, "a.tsv");
    assert!(blocks >= 2);
    assert_eq!(fresh, full, "fresh multiprocessing run");

    // Rerun in the same directory after a complete run.
    let init = run_ok(dir.path(), &mp_args("b.tsv", &["--mp-init"]));
    assert!(String::from_utf8_lossy(&init.stderr).contains("work files of an earlier run"));
    assert!(lines(&dir.join("ptmp/align_done_0")).is_empty());
    run_ok(dir.path(), &mp_args("b.tsv", &[]));
    assert_eq!(mp_output(&dir, "b.tsv").0, full, "rerun after a complete run");

    // A duplicate done entry (a chunk recorded twice) must not start the
    // join before the last chunk is searched.
    run_ok(dir.path(), &mp_args("c.tsv", &["--mp-init"]));
    let first = lines(&dir.join("ptmp/align_todo_0"))[0].clone();
    std::fs::write(dir.join("ptmp/align_done_0"), format!("{first}\n")).unwrap();
    run_ok(dir.path(), &mp_args("c.tsv", &[]));
    assert_eq!(mp_output(&dir, "c.tsv").0, full, "duplicate done entry");
}

/// SS-1: a chunk left in progress by a worker that is gone (here: an
/// in-progress entry with no live owner) leaves its query block without
/// output. The worker now says so; --mp-recover requeues it (as upstream)
/// and a further worker completes the block.
#[test]
fn multiprocessing_interrupted_chunk_is_reported_and_recoverable() {
    let dir = WorkDir::new("mp-kill");
    mp_inputs(&dir);
    std::fs::create_dir(dir.join("ptmp")).unwrap();
    let mut plain = MP_SEARCH.to_vec();
    plain.extend(["-o", "full.tsv"]);
    run_ok(dir.path(), &plain);
    let full = std::fs::read(dir.join("full.tsv")).unwrap();

    run_ok(dir.path(), &mp_args("k.tsv", &["--mp-init"]));
    let todo = dir.join("ptmp/align_todo_0");
    let mut entries = lines(&todo);
    let claimed = entries.pop().unwrap();
    std::fs::write(&todo, entries.iter().map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    std::fs::write(dir.join("ptmp/align_wip_0"), format!("{claimed}\n")).unwrap();

    let worker = run_ok(dir.path(), &mp_args("k.tsv", &[]));
    let stderr = String::from_utf8_lossy(&worker.stderr);
    assert!(
        stderr.contains("Warning: query block 0 is incomplete: 1 reference chunk(s) were interrupted"),
        "{stderr}"
    );
    assert!(!dir.join("k.tsv_0").exists());
    assert!(dir.join("k.tsv_1").exists());

    let recover = run_ok(dir.path(), &mp_args("k.tsv", &["--mp-recover"]));
    assert!(String::from_utf8_lossy(&recover.stderr).contains("Restored 1 align chunks for query 0"));
    let worker = run_ok(dir.path(), &mp_args("k.tsv", &[]));
    assert!(!String::from_utf8_lossy(&worker.stderr).contains("incomplete"));
    assert_eq!(mp_output(&dir, "k.tsv").0, full);
}

/// --no-unlink keeps temporary files named while they are in use, but a
/// successful run removes them once read back (upstream
/// InputFile::close_and_delete); the port used to leave every one.
#[test]
fn no_unlink_leaves_no_temporary_files_after_success() {
    let dir = WorkDir::new("no-unlink");
    mp_inputs(&dir);
    std::fs::create_dir(dir.join("tmp")).unwrap();
    let mut args = MP_SEARCH.to_vec();
    args.extend(["-o", "out.tsv", "-t", "tmp", "--no-unlink"]);
    run_ok(dir.path(), &args);
    let mut plain = MP_SEARCH.to_vec();
    plain.extend(["-o", "plain.tsv"]);
    run_ok(dir.path(), &plain);
    assert_eq!(
        std::fs::read(dir.join("out.tsv")).unwrap(),
        std::fs::read(dir.join("plain.tsv")).unwrap()
    );
    let left: Vec<_> = std::fs::read_dir(dir.join("tmp")).unwrap().flatten().map(|e| e.file_name()).collect();
    assert!(left.is_empty(), "{left:?}");
}
