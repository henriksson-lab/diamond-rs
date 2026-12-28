//! Round 24 audit regressions exercised through the executable.
//!
//! Fixture: `tests/data/round24/mcl_components.faa` (11 synthetic proteins:
//! three two-member families, a longer singleton and five unrelated
//! singletons; from the cluster fuzz set d050).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round24-{label}-{}", std::process::id()));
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

fn run_ok(directory: &Path, args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// GS-1: makedb then getseq round-trips every residue in every feature
/// configuration. Under `extra` the Header2 size prefix used to advertise 56
/// bytes (C struct padding) while 52 were written, so the sequential reader
/// swallowed the first 4 bytes of the first record.
#[test]
fn getseq_round_trips_first_record_in_every_build() {
    let dir = WorkDir::new("gs1");
    let fasta = dir.join("in.fa");
    let first = "MKVLAAGIVGLPNVGKSTLFNALTKAGAEAANYPFCTIEPNTGVVPMPDPRLDALAEIVKPERVLPTTMEFVDIAGLVKGAS";
    let second = "MSTNPKPQRKTKRNTNRRPQDVKFPGG";
    std::fs::write(&fasta, format!(">b desc\n{first}\n>a\n\n\n>c\n{second}\n")).unwrap();
    let db = dir.join("x");
    run_ok(
        dir.path(),
        &["makedb", "--in", fasta.to_str().unwrap(), "-d", db.to_str().unwrap(), "--quiet"],
    );
    let dmnd = format!("{}.dmnd", db.to_str().unwrap());
    let expected = format!(">b desc\n{}\n{}\n>c\n{second}\n", &first[..80], &first[80..]);
    let out = dir.join("all.fa");
    run_ok(dir.path(), &["getseq", "-d", &dmnd, "-o", out.to_str().unwrap()]);
    assert_eq!(std::fs::read_to_string(&out).unwrap(), expected);
    let out = dir.join("one.fa");
    run_ok(
        dir.path(),
        &["getseq", "-d", &dmnd, "--seq", "1", "-o", out.to_str().unwrap()],
    );
    assert_eq!(
        std::fs::read_to_string(&out).unwrap(),
        format!(">b desc\n{}\n{}\n", &first[..80], &first[80..])
    );
}

/// MC-1: MCL cluster numbering does not depend on -p or on scheduling.
/// Upstream (and the port before round 24) gave worker t the IDs t, t+T,
/// ... in claim order; the port now numbers clusters in component order,
/// which is upstream's -p 1 numbering.
#[cfg(feature = "mcl")]
#[test]
fn mcl_cluster_numbering_is_independent_of_threads() {
    let dir = WorkDir::new("mc1");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    for (name, faa, extra) in [
        ("components", data.join("round24/mcl_components.faa"), &[][..]),
        (
            "components_dense",
            data.join("round24/mcl_components.faa"),
            &["--mcl-sparsity-switch", "1"][..],
        ),
        (
            "components_sparse",
            data.join("round24/mcl_components.faa"),
            &["--mcl-sparsity-switch", "0"][..],
        ),
        ("cbs", data.join("cbs/reference.faa"), &[][..]),
    ] {
        let mut outputs = Vec::new();
        for (run, threads) in ["1", "2", "2", "2", "2", "3", "4"].iter().enumerate() {
            let out = dir.join(&format!("{name}.{run}.tsv"));
            let mut args = vec![
                "cluster",
                "--cluster-algo",
                "mcl",
                "-d",
                faa.to_str().unwrap(),
                "-o",
                out.to_str().unwrap(),
                "-p",
                threads,
                "--quiet",
            ];
            args.extend_from_slice(extra);
            run_ok(dir.path(), &args);
            outputs.push((threads, std::fs::read_to_string(&out).unwrap()));
        }
        for (threads, output) in &outputs[1..] {
            assert_eq!(output, &outputs[0].1, "{name}: -p {threads} differs from -p 1");
        }
        if name == "components" {
            assert_eq!(
                outputs[0].1,
                "lc\t3\ts\nf1_m1\t1\ta\nsingle2\t4\ts\nf1_m0\t1\ta\nsingle1\t5\ts\n\
                 single3\t6\ts\nf0_m1\t2\ta\nf2_m0\t7\ts\nsingle4\t8\ts\nf0_m0\t2\ta\n\
                 single0\t9\ts\n"
            );
        }
    }
}

/// BF3-1: `-f 102` with a taxon filter that selects no database sequence.
/// No reference block is loaded, so no taxonomy tree was built and the query
/// epilog failed with "Missing search taxonomy metadata". The run now prints
/// the same unaligned `query\t0\t0` rows as a no-hit run without a filter
/// (D18-1), for blastp and blastx, single-block and blocked, `-g` and
/// `--iterate`.
#[test]
fn taxon_filter_removing_every_sequence_keeps_lca_output() {
    let dir = WorkDir::new("bf31");
    std::fs::write(dir.join("q.faa"), ">q1\nMKVLAAGIVGLLLAQWERTYIPASDFGHKLCVNM\n").unwrap();
    std::fs::write(
        dir.join("r.fna"),
        ">r1\nATGAAAGTTCTGGCTGCTGGTATCGTTGGTCTGCTGCTGGCTCAGTGGGAACGTACCTACATCCCGGCTTCTGACTTCGGTCACAAACTGTGCGTTAACATG\n",
    )
    .unwrap();
    std::fs::write(dir.join("t.faa"), ">t1\nPPPPGGGGSSSSTTTTNNNNQQQQ\n").unwrap();
    std::fs::write(dir.join("map.tsv"), "accession.version\ttaxid\nt1\t562\n").unwrap();
    std::fs::write(
        dir.join("nodes.dmp"),
        "1\t|\t1\t|\tno rank\t|\t\t|\n562\t|\t1\t|\tspecies\t|\t\t|\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("names.dmp"),
        "1\t|\troot\t|\t\t|\tscientific name\t|\n562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n",
    )
    .unwrap();
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    run_ok(
        dir.path(),
        &[
            "makedb", "--in", &path("t.faa"), "-d", &path("t"), "--taxonmap", &path("map.tsv"),
            "--taxonnodes", &path("nodes.dmp"), "--taxonnames", &path("names.dmp"), "--quiet",
        ],
    );
    let out = path("o.txt");
    for (command, query, name) in [("blastp", "q.faa", "q1"), ("blastx", "r.fna", "r1")] {
        for extra in [
            &[][..],
            &["-b", "0.000002", "-c", "1"][..],
            &["-g", "10"][..],
            &["--iterate"][..],
        ] {
            for filter in [&["--taxon-exclude", "562"][..], &["--taxonlist", "1234"][..]] {
                let mut args: Vec<String> = [
                    command.to_owned(),
                    "-q".to_owned(),
                    path(query),
                    "-d".to_owned(),
                    path("t"),
                    "-f".to_owned(),
                    "102".to_owned(),
                    "-o".to_owned(),
                    out.clone(),
                    "--quiet".to_owned(),
                ]
                .into();
                args.extend(filter.iter().chain(extra).map(|s| s.to_string()));
                let args: Vec<&str> = args.iter().map(String::as_str).collect();
                run_ok(dir.path(), &args);
                assert_eq!(
                    std::fs::read_to_string(&out).unwrap(),
                    format!("{name}\t0\t0\n"),
                    "{args:?}"
                );
            }
        }
    }
}
