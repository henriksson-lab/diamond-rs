//! Upstream bugs that the port had reproduced at first (see UPSTREAM_BUGS.md),
//! exercised through the executable.

use std::path::PathBuf;
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-upstream-{label}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        let dir = WorkDir(directory);
        dir.write("db.faa", &format!(">s1\n{S1}\n>s2\n{S2}\n"));
        dir.write("q.faa", &format!(">q1\n{S1}\n"));
        dir
    }
    fn write(&self, name: &str, contents: &str) {
        std::fs::write(self.0.join(name), contents).unwrap();
    }
    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap()
    }
    fn diamond(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_diamond"))
            .current_dir(&self.0)
            .args(args)
            .args(["-p", "1", "--quiet"])
            .output()
            .unwrap()
    }
    fn run_ok(&self, args: &[&str]) {
        let output = self.diamond(args);
        assert!(output.status.success(), "{args:?}: {}", stderr(&output));
    }
    fn fails_with(&self, args: &[&str], message: &str) {
        let output = self.diamond(args);
        assert_eq!(
            output.status.code(),
            Some(1),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(
            stderr(&output).contains(message),
            "{args:?}: {}",
            stderr(&output)
        );
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

const S1: &str = "MKVLAAGIVGLLLAQWERTYIPASDFGHKLCVNMPQRSTWYACDEFGHIKLMNPQ";
const S2: &str = "WWHHCCMMPPYYFFRRKKEEDDQQNNGGSSTTAAVVIILLWHCMPYFRKEDQNGSTAV";

const SEARCH: [&str; 7] = ["blastp", "-q", "q.faa", "-d", "db.faa", "-o", "out.tsv"];

fn search<'a>(extra: &[&'a str]) -> Vec<&'a str> {
    [&SEARCH[..], extra].concat()
}

/// DIAMOND-B012: shapes of weight 17 to 19 need too large an index.
#[test]
fn shapes_that_need_a_too_large_index_are_refused() {
    let dir = WorkDir::new("b012");
    for weight in 17..=19 {
        let mask = "1".repeat(weight);
        for extra in [&[][..], &["--algo", "1"], &["--iterate"], &["--sensitive"]] {
            dir.fails_with(
                &search(&[&["--shape-mask", mask.as_str()][..], extra].concat()),
                "because the seed index would be too large (the maximum is 16).",
            );
        }
    }
    // Zeros do not count.
    dir.run_ok(&search(&["--shape-mask", "1111111011111111"]));
    assert!(dir.read("out.tsv").starts_with("q1\ts1\t100\t"));
}

/// DIAMOND-B015: gap penalties for which ALP cannot finish.
#[test]
fn huge_gap_penalties_for_a_custom_matrix_are_refused() {
    let dir = WorkDir::new("b015");
    let letters = "ARNDCQEGHILKMFPSTWYV";
    let mut matrix = format!(
        "   {}\n",
        letters.chars().map(|c| format!("{c} ")).collect::<String>()
    );
    for a in letters.chars() {
        matrix.push(a);
        for b in letters.chars() {
            matrix.push_str(if a == b { " 5" } else { " -2" });
        }
        matrix.push('\n');
    }
    dir.write("m.txt", &matrix);
    let with_gaps = |open, extend| {
        search(&[
            "--custom-matrix",
            "m.txt",
            "--gapopen",
            open,
            "--gapextend",
            extend,
        ])
    };
    for (open, extend) in [("11", "2147483647"), ("2147483647", "1"), ("1000001", "1")] {
        dir.fails_with(
            &with_gaps(open, extend),
            "Gap penalty settings are outside the supported range for a custom scoring matrix (the maximum is 1000000).",
        );
    }
    dir.run_ok(&with_gaps("200", "20"));
    assert!(dir.read("out.tsv").starts_with("q1\ts1\t100\t"));
}

/// DIAMOND-B025: a quality that is not as long as the sequence.
#[test]
fn fastq_quality_of_another_length_is_an_error() {
    let dir = WorkDir::new("b025");
    let record =
        |id: &str, seq: &str, quality: usize| format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(quality));
    let good = record("s1", S1, S1.len()) + &record("s2", S2, S2.len());
    for quality in [5, S2.len() - 1, S2.len() + 1] {
        dir.write(
            "bad.fq",
            &(record("s1", S1, S1.len()) + &record("s2", S2, quality)),
        );
        for args in [
            &["blastp", "-q", "bad.fq", "-d", "db.faa", "-o", "bad.out"][..],
            &["blastp", "-q", "q.faa", "-d", "bad.fq", "-o", "bad.out"],
            &["makedb", "--in", "bad.fq", "-d", "bad"],
            &["cluster", "-d", "bad.fq", "-o", "bad.out"],
        ] {
            dir.fails_with(args, "Malformed FASTQ record on line 5");
        }
    }
    dir.run_ok(&["blastp", "-q", "db.faa", "-d", "db.faa", "-o", "fasta.out"]);
    let expected = dir.read("fasta.out");
    assert!(expected.lines().count() >= 2);
    for contents in [
        good.clone(),
        good.replace('\n', "\r\n"),
        good.trim_end().to_string(),
    ] {
        dir.write("good.fq", &contents);
        dir.run_ok(&["blastp", "-q", "good.fq", "-d", "good.fq", "-o", "good.out"]);
        assert_eq!(dir.read("good.out"), expected);
    }
}

/// DIAMOND-B042: negative and too large sizes, in all commands with sizes.
#[test]
fn sizes_out_of_range_are_refused() {
    let dir = WorkDir::new("b042");
    dir.run_ok(&["cluster", "-d", "db.faa", "-o", "clusters.tsv"]);
    let clustered = [
        "-d",
        "db.faa",
        "--clusters",
        "clusters.tsv",
        "-o",
        "out.tsv",
    ];
    for size in ["-1G", "-0.5K", "1e300T", "9300000T"] {
        let message = format!("Size is out of range: {size}. ");
        for option in ["--memory-limit", "-M"] {
            dir.fails_with(&search(&[option, size]), &message);
            for command in ["realign", "reassign", "recluster"] {
                dir.fails_with(
                    &[&[command][..], &clustered, &[option, size]].concat(),
                    &message,
                );
            }
        }
        for command in ["cluster", "deepclust", "linclust"] {
            for option in ["--memory-limit", "--linclust-chunk-size"] {
                dir.fails_with(
                    &[command, "-d", "db.faa", "-o", "out.tsv", option, size],
                    &message,
                );
            }
        }
        for command in ["reassign", "recluster"] {
            dir.fails_with(
                &[&[command][..], &clustered, &["--linclust-chunk-size", size]].concat(),
                &message,
            );
        }
    }
    for command in ["realign", "reassign", "recluster"] {
        dir.run_ok(&[&[command][..], &clustered, &["-M", "1G"]].concat());
    }
}

/// DIAMOND-B168: taxids above the range of the vectors give the same results.
/// The database has entries for all taxids up to the largest one, as
/// upstream's.
#[test]
fn large_taxids_work() {
    let dir = WorkDir::new("b168");
    let table = |rows: &[(u32, &str)]| {
        rows.iter()
            .map(|(taxid, fields)| format!("{taxid}\t|\t{fields}\t|\n"))
            .collect::<String>()
    };
    let mut results = Vec::new();
    for species in [9_606_u32, 9_000_001] {
        dir.write(
            "nodes.dmp",
            &table(&[
                (species, "20\t|\tspecies\t|\t"),
                (1, "1\t|\tno rank\t|\t"),
                (20, "1\t|\tphylum\t|\t"),
            ]),
        );
        dir.write(
            "names.dmp",
            &table(&[
                (species, "Some species\t|\t\t|\tscientific name"),
                (20, "Some phylum\t|\t\t|\tscientific name"),
            ]),
        );
        dir.write(
            "map.tsv",
            &format!("accession\taccession.version\ttaxid\tgi\ns1\ts1\t{species}\t0\n"),
        );
        dir.run_ok(&[
            "makedb",
            "--in",
            "db.faa",
            "-d",
            "tax",
            "--taxonmap",
            "map.tsv",
            "--taxonnodes",
            "nodes.dmp",
            "--taxonnames",
            "names.dmp",
        ]);
        // 5 bytes of nodes and 1 of an empty name for each taxid.
        let size = std::fs::metadata(dir.0.join("tax.dmnd")).unwrap().len();
        assert!(
            (6 * species as u64..6 * species as u64 + 1000).contains(&size),
            "{size}"
        );
        dir.run_ok(&[
            "blastp",
            "-q",
            "q.faa",
            "-d",
            "tax",
            "-o",
            "out.tsv",
            "--taxonlist",
            "20",
            "-f",
            "6",
            "qseqid",
            "sseqid",
            "staxids",
            "sscinames",
            "sphylums",
            "slineages",
        ]);
        results.push(dir.read("out.tsv").replace(&species.to_string(), "ID"));
    }
    assert!(
        results[0].starts_with("q1\ts1\tID\tSome species\tSome phylum\t"),
        "{}",
        results[0]
    );
    assert_eq!(results[0], results[1]);
}
