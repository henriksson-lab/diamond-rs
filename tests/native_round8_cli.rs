//! Round 8 audit regressions exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round8-{label}-{}", std::process::id()));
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

fn run_ok(directory: &Path, args: &[&str]) -> String {
    let output = diamond(directory, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

const RR1_QUERY: &str = ">q0_0
LRMRWHTILSADRKMVDKFITLADWEPELPDAAHHASPPQDWHKYDLMAQEFIEACRSGVHRTAFQPEPQHAKWSAHGPSWECLFRKAYMLPDVDAIIAYWNYRCWSWFPGFRIYINNVHPSYDQCEECIKIPKQYSLTGDFNSVSYNKHHADKQYACCGLNTWFDNFRMTWFWVASNLCADDRDRMFDDRVNHFMNDVDQASGAYPPWHNDDDEKQMPNRRRVDSTAL
";

const RR1_TARGETS: &[(&str, &str)] = &[
    ("dupA", "VRRTWHGTSYGERLFDVCYPRYGYATDCCHIYARMRWHTILSADRKQVDKMITLADWEPELPDAAHHCSPPQDWHKMDLMAQEFIEACRSGVHRTHFQPEPQHAKWLAHGPYWECFHRKAYMLPDDDHWIAYNNYRFWSWFPGFLIYIHGVHPSYDQCEECTKIPKQYSLTGDFISVYYDKHHADKQRICCGLNTWFDNFRMTWFWCASNLCAYDSDLMFDDRVNCFMNDSDQASWAYPPWAYDDDEKQMPWRRRVDTTAL"),
    ("dupB", "VRRTWHGTSYGERLFDVCYPRYGYATDCCHIYARMRWHTILSADRKQVDKMITLADWEPELPDAAHHCSPPQDWHKMDLMAQEFIEACRSGVHRTHFQPEPQHAKWLAHGPYWECFHRKAYMLPDDDHWIAYNNYRFWSWFPGFLIYIHGVHPSYDQCEECTKIPKQYSLTGDFISVYYDKHHADKQRICCGLNTWFDNFRMTWFWCASNLCAYDSDLMFDDRVNCFMNDSDQASWAYPPWAYDDDEKQMPWRRRVDTTAL"),
    ("t0_0", "VRRTWHGTSYGERSFDVCYPRYGYATDCCHIYARMRWHTILSADRKQVDKMITLADWEPELPDAAHHCSPTQDWHKMDLMEQEFNEACRSGVHRTHFQPEPQHAKWLAHGIYWECFHRKAYMLPDDDHWIAYNNYRRWSWFPGFQIYIHGVHPSYDQCEECTKIPKQYSLTGDFISVYEDKHHADKQRICCGLNTWFDNFRPTWFWPASNLCAYDSDLMFDDRVNCFMNDSDQASWAYPPWAYHDDEKQMPWRVRVDTTAL"),
    ("t0_1", "VSRTWHGTWYGERLFDVCYPTYCYATDCCHIYARMRWHTILSIDRKQVDKMITLADWEPELPKAAHHCSPGQDWHPMDLMQQEFIEACRSGVHRTHFQPEPQWWKWLAHGPYWECFHRKAYMLPDDDIWIAYNNYRFWSWFPGFLIYIHGGHPSYDQCEECTKIPKEYSLTGDFISVYYDKHHADKQRICCGLNTWRDNFRMRWFWCASNLYAYDSDLMFDDRVNCFMNDSDQASWAYPVWAYDDDEKEQPWRRRVDTTAL"),
    ("t0_2", "VRRTWHGTSYGEPLFVVCYPRYGAATDCWVIYARMRWHTILSADRKQVDKMITLADWWAELCDAAHHCSPQQVWAKMDLMAFEFIEACRSGVHRTHFQPERSHANWLAHGVYWQCMHRKAYMLPDDDHWNIYNNYRFWSWFPGFLTGIHGVHVSYDQCEECTKIPKQYSLTGDAIFVYYDKHHWDKQRICCGLNTWFDNFRMTWFWCAVNKTWYDSDVMFDKIVNDVMNDNDFASWAYPPWAYDDDEKPMPWRRRVDTTAL"),
    ("t0_3", "VRRTWRGTSYHERLFDVTYPRYGPAQDKCHIYARDRWHLILSADFKQFDKMITLAYCKPNLPDAAHHCSPPQDWPKMPLMKQEFIEACRSGHHMHHTQIELQLMKMLAHGPYWESFHRKAYMLPDDDHWAAHNNYRDWSWNPGFLIYIHDQHPSTDMCEECTKIPFQVPLTGDFISVYYDCHHADKQRICRGNNTWFDNHEMNGHLCASNQCAHDDDLMQDDRVNCFMNDSDQASWFYPPCAYDDDEKKWCWRVRVDTTAG"),
    ("t0_4", "QRRTWIGTSYFERTFDVIYPYYAYATLCSHSYWRMCWHTIASADRKQVDKMDTLADWNPYLCDAAHHCMPPQDWHKMWLMWQFFSEAAESGVHRTQFQPELVHAKWLAHTPCQECFHEKAYMLYDCDWSIANNYYRFWSSFPGFPIHLIPVKFSYYLCEECTKSPKQYSLTGSYISHYYDKFGKEKYRMCCGLVTNFFNFRMQNFRCASNLCAYHRDAWFDNRVNCPMDDSSQFSRAYPPWAYDDDEHQMPWRRRCDTTQL"),
    ("t0_5", "VRRTWHGTYYWERLFTTCYPRYGEATDNCDIFARVGWYMILSNDRKQLDKMILLAAWQPELGYEAIHCSPKQDGWDMDLMAQPFIECPRFGRFQWHFQPEMQHAKVLAHGNYIECFNRKAYMVHVLDHWIAFNFEMFSGTQPGRLIFIHWHHPNYPYQTEMTKIPKLMSHPGSFPSVYYDVGLADKQRICCGGNTVFCFFTMTWFWEFMNCNAYWSTLDFCDRVNEFMNDSKQYEWNALIWTFDDDEMTMPWRRRVDIRAH"),
];

fn scores(tsv: &str) -> Vec<(String, String)> {
    let mut rows: Vec<(String, String)> = tsv
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[1].to_string(), fields[2].to_string())
        })
        .collect();
    rows.sort();
    rows
}

/// R8-RR-1: `--ext global` score-only lanes whose subject starts later than
/// the other targets of the batch received a gap penalty in the columns
/// before their start (upstream only gives them the SUPER_HARD_MASK
/// substitution), so t0_3 scored 701 in a batch instead of 707 (its score
/// alone, the traceback score and upstream's score).
#[test]
fn ext_global_score_only_matches_alone_and_traceback_scores() {
    let dir = WorkDir::new("ext-global");
    std::fs::write(dir.join("q.faa"), RR1_QUERY).unwrap();
    let all: String = RR1_TARGETS.iter().map(|(id, seq)| format!(">{id}\n{seq}\n")).collect();
    std::fs::write(dir.join("t.faa"), all).unwrap();
    let common = ["blastp", "-q", "q.faa", "--ext", "global", "-p", "1", "--quiet"];
    let fields = ["-f", "6", "qseqid", "sseqid", "score"];
    let batch = scores(&run_ok(dir.path(), &[&common[..], &["-d", "t.faa"], &fields].concat()));
    let traceback =
        scores(&run_ok(dir.path(), &[&common[..], &["-d", "t.faa"], &fields, &["pident"]].concat()));
    assert_eq!(batch, traceback);
    assert_eq!(batch.len(), RR1_TARGETS.len());
    let expected = [("t0_3", "707"), ("t0_5", "460")];
    for (id, score) in expected {
        assert!(batch.contains(&(id.to_string(), score.to_string())), "{id}: {batch:?}");
    }
    for (id, seq) in RR1_TARGETS {
        std::fs::write(dir.join("one.faa"), format!(">{id}\n{seq}\n")).unwrap();
        let alone = scores(&run_ok(dir.path(), &[&common[..], &["-d", "one.faa"], &fields].concat()));
        assert_eq!(alone.len(), 1, "{id}");
        assert!(batch.contains(&alone[0]), "{id}: alone {alone:?} batch {batch:?}");
    }
}

fn write_fasta(path: &Path, records: &[(&str, &str)]) {
    let mut text = String::new();
    for (id, sequence) in records {
        text.push('>');
        text.push_str(id);
        text.push_str(" description\n");
        for chunk in sequence.as_bytes().chunks(60) {
            text.push_str(std::str::from_utf8(chunk).unwrap());
            text.push('\n');
        }
    }
    std::fs::write(path, text).unwrap();
}

/// EP-2: a FASTA `-d` is read in place (no copy in the tmp dir) and gives the
/// same result as its `.dmnd`, also over several reference blocks.
/// EP-1: no temporary file is left in the tmp dir.
#[test]
fn fasta_database_is_read_in_place_and_leaves_no_temporaries() {
    let work = WorkDir::new("fasta-db");
    std::fs::write(work.join("q.faa"), RR1_QUERY).unwrap();
    write_fasta(&work.join("db.faa"), RR1_TARGETS);
    let tmp = work.join("tmp");
    std::fs::create_dir_all(&tmp).unwrap();
    let tmp = tmp.to_str().unwrap();
    run_ok(work.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
    let fields = ["-f", "6", "qseqid", "sseqid", "stitle", "full_sseq", "score"];
    let mut expected = vec!["blastp", "-q", "q.faa", "-d", "db.dmnd", "-p", "1", "--quiet", "-t", tmp];
    expected.extend(fields);
    let expected = run_ok(work.path(), &expected);
    assert!(expected.lines().count() >= 8, "{expected}");
    for blocks in [&[][..], &["-b", "0.000001", "-c", "1"][..]] {
        let mut args = vec!["blastp", "-q", "q.faa", "-d", "db.faa", "-p", "1", "--quiet", "-t", tmp];
        args.extend(blocks);
        args.extend(fields);
        assert_eq!(run_ok(work.path(), &args), expected, "{blocks:?}");
        assert_eq!(std::fs::read_dir(tmp).unwrap().count(), 0);
    }
}

/// EP-3: `-o` naming an input that is read after the output is opened is
/// refused before anything is truncated.
#[test]
fn output_that_is_an_input_is_refused_without_truncating_it() {
    let work = WorkDir::new("same-file");
    std::fs::write(work.join("q.faa"), RR1_QUERY).unwrap();
    write_fasta(&work.join("db.faa"), RR1_TARGETS);
    let original = std::fs::read(work.join("db.faa")).unwrap();
    run_ok(work.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
    let dmnd = std::fs::read(work.join("db.dmnd")).unwrap();
    // A hard link is the same file under another name.
    std::fs::hard_link(work.join("db.faa"), work.join("link.faa")).unwrap();
    for args in [
        &["cluster", "-d", "db.faa", "-o", "db.faa"][..],
        &["cluster", "-d", "db.faa", "-o", "link.faa"][..],
        &["linclust", "-d", "db.faa", "-o", "./db.faa"][..],
        &["blastp", "-q", "q.faa", "-d", "db", "-o", "db.dmnd"][..],
    ] {
        let output = diamond(work.path(), args);
        assert!(!output.status.success(), "{args:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("is the same file as the input file"), "{args:?}: {stderr}");
        assert_eq!(std::fs::read(work.join("db.faa")).unwrap(), original);
        assert_eq!(std::fs::read(work.join("db.dmnd")).unwrap(), dmnd);
    }
    // Queries are read before the output is opened (upstream handles it).
    run_ok(work.path(), &["blastp", "-q", "q.faa", "-d", "db", "-o", "q.faa", "--quiet"]);
    assert!(std::fs::read_to_string(work.join("q.faa")).unwrap().contains("q0_0\t"));
}
