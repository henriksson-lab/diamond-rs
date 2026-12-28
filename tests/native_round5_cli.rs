//! Round 5 audit regressions exercised through the executable.

use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn work_dir(label: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("diamond-round5-{label}-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

fn fixture(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(path)
}

fn diamond(directory: &Path, args: &[&str], stdin: Option<&Path>) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_diamond"));
    command.current_dir(directory).args(args);
    if let Some(path) = stdin {
        command.stdin(Stdio::from(File::open(path).unwrap()));
    }
    command.output().unwrap()
}

fn assert_success(output: &Output, label: &str) {
    assert!(
        output.status.success(),
        "{label}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// R5-1/R5-2: realign, recluster and reassign read a stream `-d` (`-`,
/// `/dev/stdin`) once into a temporary copy; the output equals the output for
/// the file. They used to panic in `Block::oid_begin` (realign/recluster) or
/// fail with "Subdatabase OID out of range." (reassign).
#[test]
fn cluster_workflows_read_stream_database_once() {
    let directory = work_dir("stream-db");
    let cases = [
        ("realign", "realign/compact.faa", "realign/compact.clusters.tsv"),
        ("recluster", "recluster/reference.faa", "recluster/clusters.tsv"),
        ("reassign", "reassign/reference.faa", "reassign/clusters.tsv"),
    ];
    for (command, database, clusters) in cases {
        let database = fixture(database);
        let clusters = fixture(clusters);
        let run = |db: &str, out: &str, stdin: Option<&Path>| {
            let output = diamond(
                &directory,
                &[
                    command,
                    "-d",
                    db,
                    "--clusters",
                    clusters.to_str().unwrap(),
                    "--header",
                    "-o",
                    out,
                    "-p1",
                    "--quiet",
                ],
                stdin,
            );
            assert_success(&output, &format!("{command} -d {db}"));
            std::fs::read(directory.join(out)).unwrap()
        };
        let from_file = run(database.to_str().unwrap(), "file.tsv", None);
        assert!(!from_file.is_empty(), "{command}");
        let from_dash = run("-", "dash.tsv", Some(&database));
        assert_eq!(from_dash, from_file, "{command} -d -");
        #[cfg(unix)]
        {
            let from_dev = run("/dev/stdin", "dev.tsv", Some(&database));
            assert_eq!(from_dev, from_file, "{command} -d /dev/stdin");
        }
    }
    // An empty stream is a clean error, not a panic.
    let empty = directory.join("empty.faa");
    std::fs::write(&empty, "").unwrap();
    let clusters = fixture("realign/compact.clusters.tsv");
    let output = diamond(
        &directory,
        &[
            "realign",
            "-d",
            "-",
            "--clusters",
            clusters.to_str().unwrap(),
            "--header",
            "-o",
            "e.tsv",
            "--quiet",
        ],
        Some(&empty),
    );
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Error: "), "{stderr}");
    assert!(!stderr.contains("panicked"), "{stderr}");
    // The temporary copies are removed again.
    let leftovers: Vec<_> = std::fs::read_dir(&directory)
        .unwrap()
        .filter_map(|entry| entry.ok())
        .filter(|entry| is_diamond_temp_name(&entry.file_name().to_string_lossy()))
        .collect();
    assert!(leftovers.is_empty());
    std::fs::remove_dir_all(directory).unwrap();
}

fn small_search_inputs(directory: &Path) -> (PathBuf, PathBuf) {
    let query = directory.join("q.faa");
    let target = directory.join("t.faa");
    let base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
    let mut queries = String::new();
    let mut targets = String::new();
    for i in 0..6 {
        let mut sequence: Vec<u8> = base.bytes().collect();
        sequence[(i * 7) % base.len()] = b"ACDEFGHIKLMNPQRSTVWY"[i % 20];
        let sequence = String::from_utf8(sequence).unwrap();
        queries.push_str(&format!(">q{i}\n{sequence}\n"));
        targets.push_str(&format!(">t{i}\n{sequence}\n"));
    }
    std::fs::write(&query, queries).unwrap();
    std::fs::write(&target, targets).unwrap();
    (query, target)
}

fn search(directory: &Path, query: &Path, target: &Path, extra: &[&str]) -> Vec<u8> {
    let output = diamond(
        directory,
        &[
            &["blastp", "-q", query.to_str().unwrap(), "-d", target.to_str().unwrap()][..],
            &["-p1", "--quiet", "-o", "out.tsv"][..],
            extra,
        ]
        .concat(),
        None,
    );
    assert_success(&output, &format!("{extra:?}"));
    std::fs::read(directory.join("out.tsv")).unwrap()
}

/// F2-1/F2-2: an absurd `--index-chunks` or `--global-ranking` value no longer
/// allocates tens of GB (the chunk count is clamped; the ranking width is
/// capped at the database size). Results do not change.
#[test]
fn absurd_index_chunks_and_global_ranking_are_bounded() {
    let directory = work_dir("bounds");
    let (query, target) = small_search_inputs(&directory);
    let default = search(&directory, &query, &target, &[]);
    assert!(!default.is_empty());
    for chunks in ["1", "1024", "2147483647", "4294967295"] {
        assert_eq!(
            search(&directory, &query, &target, &["-c", chunks]),
            default,
            "-c {chunks}"
        );
    }
    let ranked = search(&directory, &query, &target, &["-g", "6"]);
    assert!(!ranked.is_empty());
    for width in ["7", "2147483647", "2147483648"] {
        assert_eq!(
            search(&directory, &query, &target, &["-g", width]),
            ranked,
            "-g {width}"
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}

/// blastx --lin-stage1 is rejected with a user-facing message (upstream fails
/// with "Error: vector" or SIGSEGV).
#[test]
fn blastx_lin_stage1_message_is_user_facing() {
    let directory = work_dir("lin-stage1");
    let reads = directory.join("r.fna");
    let target = directory.join("t.faa");
    std::fs::write(
        &reads,
        ">r1\nATGAAAACCGCGTATATTGCGAAACAGCGCCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGCCAG\n",
    )
    .unwrap();
    std::fs::write(&target, ">t1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ\n").unwrap();
    let output = diamond(
        &directory,
        &[
            "blastx",
            "-q",
            reads.to_str().unwrap(),
            "-d",
            target.to_str().unwrap(),
            "--lin-stage1",
            "-p1",
            "--quiet",
            "-o",
            "out.tsv",
        ],
        None,
    );
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Error: Option --lin-stage1 is not supported for translated searches"),
        "{stderr}"
    );
    std::fs::remove_dir_all(directory).unwrap();
}

/// Temporary file names of `TempFileData::init_in`: `diamond-tmp-XXXXXX`
/// (Unix `mkstemp`, and other non-Windows targets `diamond-tmp-{pid}-{n}.tmp`)
/// or `diamond-{hash}-{n}.tmp` (Windows). The test's own files are named
/// otherwise.
fn is_diamond_temp_name(name: &str) -> bool {
    name.starts_with("diamond-tmp") || (name.starts_with("diamond-") && name.ends_with(".tmp"))
}
