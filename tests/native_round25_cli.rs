//! Round 25 audit regressions (multiprocessing) exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round25-{label}-{}", std::process::id()));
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

fn command(directory: &Path, args: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_diamond"));
    command.current_dir(directory).args(args);
    command
}

fn diamond(directory: &Path, args: &[&str]) -> Output {
    command(directory, args).output().unwrap()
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

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// Deterministic protein set: `n` random 200-aa sequences named `{prefix}{i}`;
/// with `mutate`, a 20 % mutated copy of the database set, of which every
/// third sequence is replaced by an unrelated one (so some queries align and
/// some do not).
fn proteins(prefix: &str, n: usize, mutate: bool) -> String {
    const A: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = 0x5eed_2525_u64;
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
        let unrelated: Vec<u8> = (0..200).map(|_| A[next() % 20]).collect();
        let seq = match (mutate, i % 3) {
            (false, _) => base,
            (true, 0) => unrelated,
            (true, _) => mutated,
        };
        text.push_str(&format!(">{prefix}{i}\n{}\n", String::from_utf8(seq).unwrap()));
    }
    text
}

fn mp_inputs(dir: &WorkDir) {
    std::fs::write(dir.join("db.faa"), proteins("s", 60, false)).unwrap();
    std::fs::write(dir.join("q.faa"), proteins("q", 30, true)).unwrap();
    std::fs::write(dir.join("other.faa"), proteins("o", 24, true)).unwrap();
    run_ok(dir.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
    std::fs::create_dir(dir.join("ptmp")).unwrap();
}

const SEARCH: [&str; 11] =
    ["blastp", "-q", "q.faa", "-d", "db.dmnd", "-b", "0.000004", "-c", "1", "-p", "1"];

fn args<'a>(extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = SEARCH.to_vec();
    args.extend(extra);
    args
}

fn mp<'a>(out: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    args(&[&["-o", out, "--multiprocessing", "--parallel-tmpdir", "ptmp"], extra].concat())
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

fn single(dir: &WorkDir) -> Vec<u8> {
    run_ok(dir.path(), &args(&["-o", "full.tsv"]));
    let full = std::fs::read(dir.join("full.tsv")).unwrap();
    assert!(!full.is_empty());
    full
}

const AUX: [&str; 6] = ["--un", "un.fa", "--al", "al.fa", "--unaligned-targets", "ut.txt"];

/// MP-2: with several concurrent workers, --un, --al and
/// --unaligned-targets are complete (each worker used to write the queries
/// and targets of only the chunks it searched, the last writer winning),
/// and byte-identical to a single-process run. MP-1: no worker reports a
/// block as incomplete in such an ordinary run.
#[test]
fn concurrent_workers_write_complete_auxiliary_outputs() {
    let dir = WorkDir::new("aux");
    mp_inputs(&dir);
    let single_aux = ["--un", "s.un", "--al", "s.al", "--unaligned-targets", "s.ut"];
    run_ok(dir.path(), &args(&[&["-o", "full.tsv"], &single_aux[..]].concat()));
    let full = std::fs::read(dir.join("full.tsv")).unwrap();
    for name in ["s.un", "s.al", "s.ut"] {
        assert!(!std::fs::read(dir.join(name)).unwrap().is_empty(), "{name}");
    }

    run_ok(dir.path(), &mp("mp.tsv", &[&["--mp-init"], &AUX[..]].concat()));
    let worker_args = mp("mp.tsv", &AUX);
    let workers: Vec<_> = (0..3)
        .map(|_| {
            command(dir.path(), &worker_args)
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::piped())
                .spawn()
                .unwrap()
        })
        .collect();
    for worker in workers {
        let output = worker.wait_with_output().unwrap();
        assert!(output.status.success(), "{}", stderr(&output));
        assert!(!stderr(&output).contains("incomplete"), "{}", stderr(&output));
    }
    let (joined, blocks) = mp_output(&dir, "mp.tsv");
    assert!(blocks >= 2, "need several query blocks");
    assert_eq!(joined, full);
    for (single, mp) in [("s.un", "un.fa"), ("s.al", "al.fa"), ("s.ut", "ut.txt")] {
        assert_eq!(
            std::fs::read(dir.join(mp)).unwrap(),
            std::fs::read(dir.join(single)).unwrap(),
            "{mp}"
        );
    }
}

/// MP-3: workers whose inputs or options do not match the --mp-init run
/// fail instead of silently losing chunks, and a second job cannot reset a
/// --parallel-tmpdir that holds another unfinished job.
#[test]
fn manifest_mismatch_is_an_error() {
    let dir = WorkDir::new("manifest");
    mp_inputs(&dir);
    let full = single(&dir);

    let missing = diamond(dir.path(), &mp("m.tsv", &[]));
    assert!(!missing.status.success());
    assert!(stderr(&missing).contains("run with --mp-init first"), "{}", stderr(&missing));

    run_ok(dir.path(), &mp("m.tsv", &["--mp-init"]));
    // Another block size: another reference partition.
    let mut other_block = mp("m.tsv", &[]);
    other_block[6] = "0.00001";
    let output = diamond(dir.path(), &other_block);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("set up by --mp-init for a different run"), "{}", stderr(&output));
    // Other queries.
    let mut other_queries = mp("m.tsv", &[]);
    other_queries[2] = "other.faa";
    let output = diamond(dir.path(), &other_queries);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("query_block_0"), "{}", stderr(&output));
    // Options the join depends on.
    let output = diamond(dir.path(), &mp("m.tsv", &["--un", "un.fa"]));
    assert!(!output.status.success());
    assert!(stderr(&output).contains("aux_outputs"), "{}", stderr(&output));
    // A second job must not reset the unfinished first one.
    let mut other_init = mp("o.tsv", &["--mp-init"]);
    other_init[2] = "other.faa";
    let output = diamond(dir.path(), &other_init);
    assert!(!output.status.success());
    assert!(stderr(&output).contains("holds an unfinished multiprocessing run"), "{}", stderr(&output));

    // The matching worker is unaffected; afterwards another job may reuse
    // the directory.
    run_ok(dir.path(), &mp("m.tsv", &[]));
    assert_eq!(mp_output(&dir, "m.tsv").0, full);
    run_ok(dir.path(), &other_init);
}

/// MP-5: a join that fails (here: its output path is a directory) keeps the
/// dictionaries, so after --mp-recover a worker redoes it; the source deleted
/// them as it loaded them, which lost the block for good. A worker started
/// without recovery reports the interrupted join. MP-4: a work file with a
/// query id outside the block is an error, not an out-of-bounds panic.
#[test]
fn interrupted_join_is_recoverable_and_bad_query_ids_are_errors() {
    let dir = WorkDir::new("join");
    mp_inputs(&dir);
    let full = single(&dir);
    run_ok(dir.path(), &mp("j.tsv", &["--mp-init"]));
    std::fs::create_dir(dir.join("j.tsv_0")).unwrap();
    let failed = diamond(dir.path(), &mp("j.tsv", &[]));
    assert!(!failed.status.success());
    assert!(dir.join("ptmp/ref_dict_0_0").exists());
    std::fs::remove_dir(dir.join("j.tsv_0")).unwrap();

    let next = run_ok(dir.path(), &mp("j.tsv", &[]));
    assert!(
        stderr(&next).contains("Warning: query block 0 is incomplete: its join was interrupted"),
        "{}",
        stderr(&next)
    );
    assert!(!dir.join("j.tsv_0").exists());

    // A query id beyond the block in one chunk file.
    let block = dir.join("ptmp/ref_block_0_0");
    let mut bytes = std::fs::read(&block).unwrap();
    let saved = bytes.clone();
    bytes[..4].copy_from_slice(&0x7fff_ffffu32.to_le_bytes());
    std::fs::write(&block, &bytes).unwrap();
    run_ok(dir.path(), &mp("j.tsv", &["--mp-recover"]));
    let bad = diamond(dir.path(), &mp("j.tsv", &[]));
    assert!(!bad.status.success());
    assert!(!stderr(&bad).contains("panicked"), "{}", stderr(&bad));
    assert!(stderr(&bad).contains("outside the query block"), "{}", stderr(&bad));

    std::fs::write(&block, &saved).unwrap();
    let recover = run_ok(dir.path(), &mp("j.tsv", &["--mp-recover"]));
    assert!(stderr(&recover).contains("Restored join of query 0"), "{}", stderr(&recover));
    run_ok(dir.path(), &mp("j.tsv", &[]));
    assert_eq!(mp_output(&dir, "j.tsv").0, full);
    assert!(!dir.join("ptmp/ref_dict_0_0").exists());
    assert!(!dir.join("ptmp/ref_block_0_0").exists());
}
