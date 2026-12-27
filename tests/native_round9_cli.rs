//! Round 9 audit regressions exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round9-{label}-{}", std::process::id()));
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

fn fasta(records: &[(&str, &str)]) -> String {
    records.iter().map(|(id, seq)| format!(">{id}\n{seq}\n")).collect()
}

/// Rows of `subject` as (score, evalue, rest) for the three field sets:
/// score only (no coordinates: plain score DP), coordinates (endpoint DP)
/// and identity (traceback DP).
fn rows_by_fields(dir: &Path, common: &[&str], subject: &str) -> Vec<String> {
    let field_sets: [&[&str]; 3] = [
        &["qseqid", "sseqid", "score", "evalue"],
        &["qseqid", "sseqid", "score", "evalue", "qstart", "qend", "sstart", "send"],
        &["qseqid", "sseqid", "score", "evalue", "qstart", "qend", "sstart", "send", "pident"],
    ];
    field_sets
        .iter()
        .map(|fields| {
            let tsv = run_ok(dir, &[common, &["-f", "6"], fields].concat());
            tsv.lines()
                .find(|line| line.split('\t').nth(1) == Some(subject))
                .unwrap_or_else(|| panic!("{subject} missing for {fields:?}: {tsv}"))
                .to_string()
        })
        .collect()
}

/// Score and e-value columns of rows from `rows_by_fields`.
fn score_evalue(row: &str) -> String {
    row.split('\t').skip(2).take(2).collect::<Vec<_>>().join("\t")
}

const Q0_0: &str = "FEQEYEKEEEYDWSGYEEEKWGSYLHIKKMEGMCSLEKDFEKEKEEDGVKFEYKWKKCEMIETQWFSEEEGMKEEVEEEVKKKRLKNLRRAENTWPLMKEKKKEEEEEEEHKEEPFQKMIEEHALKHRCFKLTKEKIIEEYKYGHHETKMECQEELKCEPGTEEMKRKKKERSEAPEV";
const T0: &[(&str, &str)] = &[
    ("t0_7", "NIWEKFYHPRWMQMRKGNKWKKGDWQLMAVEYRLAKWRTNLLLEMGETKLFIKKLELEKDFEKEKEEFGVTFEYKWKKCEKRIFEQWKSENEGMKWEVKEIVKDKLLYNLTHENTWALKIAQYHQPEAKKEKEFEEYRQCFEHKYHWPMHNVAAYVAGVQAHSMYAVSHSRGCSNDVI"),
    ("t0_8", "DIDLWWKLLTMMHWQEYAHPVHYGWHPEHEYMSQHFEQEKEKEEQFSHGGYCEEKWFQKKELEGCFEKIKMEFGVKFEYKWKKCKLMIEILWKSDEIGGKEEVKREVKQKRVGNLRRAENTWAQAPTKKEWKEEHEEEEEHIEEPFQSMVEEHYLKHECFQLTKEKIIEMKKYGLDETLMECQLELYCEYPCEESRKWKRHTRAKIEWERVQNTLTQCTPMFYRKDSLIRAED"),
    ("t0_10", "CIMWRWINYWSMQMNSGLPTYEIANRNEAEQFVFKWQYAKTFPMMCDHISPMFDHTMKHWEERDEKWKLKTYFNHPEHEFEQEKEKEEEYSNSGYEEEKDFIKNMELEKDFEKEAEIFGVKFEYRWKKCEKMIEEQWWEERGMKEEVKEEVKKKRLGNLICCAGLRRAENYWALKKEKDKEELEEREHKEEPFQKMIEEHMLKHEHFQKATSEKIIEFKKYGLHEAKMECQEELFMNPPRIMLHSCPMLCRYHWRPIIGYGMVQLDKTDARGWKGH"),
];

/// SP-3/SP-4/SP-5 (round 9 decision): `--ext global` scores a target as if
/// it were alone in its SIMD batch, whatever fields are requested.  Upstream
/// scores t0_7 208 alone and 158 next to t0_8 and t0_10 with score-only
/// fields (the later-starting and narrower-band lanes inherit pre-start and
/// masked cells), and stops with "Traceback error." for identity fields.
/// The forward semi-global score of the target alone is 203.
#[test]
fn ext_global_scores_do_not_depend_on_the_batch_or_the_fields() {
    let dir = WorkDir::new("ext-global-batch");
    std::fs::write(dir.join("q.faa"), format!(">q0_0\n{Q0_0}\n")).unwrap();
    std::fs::write(dir.join("all.faa"), fasta(T0)).unwrap();
    std::fs::write(dir.join("one.faa"), fasta(&T0[..1])).unwrap();
    let mut seen = Vec::new();
    for db in ["one.faa", "all.faa"] {
        let common = [
            "blastp", "-q", "q.faa", "-d", db, "--ext", "global", "-p", "1", "--quiet",
            "--evalue", "10", "--comp-based-stats", "0",
        ];
        let rows = rows_by_fields(dir.path(), &common, "t0_7");
        assert!(rows.iter().all(|row| row.split('\t').nth(2) == Some("203")), "{db}: {rows:?}");
        assert_eq!(score_evalue(&rows[0]), score_evalue(&rows[1]), "{db}");
        assert_eq!(rows[1], rows[2].rsplit_once('\t').unwrap().0, "{db}");
        seen.push(rows[2].clone());
    }
    // The e-value depends on the database size, the alignment does not.
    let strip = |row: &str| {
        let f: Vec<&str> = row.split('\t').collect();
        format!("{} {}", f[2], f[4..].join(" "))
    };
    assert_eq!(strip(&seen[0]), strip(&seen[1]));
}

/// Semi-global traceback of a path that begins with a gap leaving the
/// computed region (no opening penalty in the DP).  The walk used to fail
/// and promote the lane to the 32-bit tier, which is local, so identity
/// fields reported the local score 246 while score-only fields reported the
/// semi-global 237 (upstream: "Traceback error.").  Round 9 kept the DP end
/// score 237 for the printed alignment; since round 10 (R10-RR-2) every
/// field set reports 246, the score of the printed alignment.
#[test]
fn ext_global_traceback_accepts_a_leading_boundary_gap() {
    let dir = WorkDir::new("ext-global-boundary-gap");
    std::fs::write(
        dir.join("q.faa"),
        ">q20_0\nLLHDLKKRNHTTTQLWLLLLKRLLMPLLSECCYPGLGFLLLCYLVLLFNLLPLIKLICRSADDLLCHRYSLDLLALYGFLLLELGLTKMGNISCLIKKCIGYLLGLSMYLRHEQSL\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("t.faa"),
        ">t20_7\nKKRHPYHSIMSRLYHPSSWWNVQEDIVMTTTILWLLLTRSLMPLLAECSLFLLLCYLVLLFNDLPLIDYKCRSADALLCHRYSIMLLMLYLLLQLGKVAMEYSHLGGFKSLKGRIQYLFDLPVYLRHETVMTSWHYWLPNFHKACRNHKVPEQVTGPSKEPMFNDMATTRNDNC\n",
    )
    .unwrap();
    let common = [
        "blastp", "-q", "q.faa", "-d", "t.faa", "--ext", "global", "-p", "1", "--quiet",
        "--evalue", "10", "--comp-based-stats", "0",
    ];
    let rows = rows_by_fields(dir.path(), &common, "t20_7");
    assert!(rows.iter().all(|row| row.split('\t').nth(2) == Some("246")), "{rows:?}");
    assert_eq!(rows[1], rows[2].rsplit_once('\t').unwrap().0);
}

/// SP-2: the reversed (start coordinate) pass of the endpoint DP ran t17_6
/// 70 columns late next to t17_3 and reported 449 (upstream 437) instead of
/// its score alone, 506.
#[test]
fn ext_global_coordinates_keep_the_score_of_the_target_alone() {
    let dir = WorkDir::new("ext-global-coords");
    std::fs::write(
        dir.join("q.faa"),
        ">q17_0\nYWSHSMSARYMSSSSGDMSRQDHVQPFSENSGNPSSSNFISHKECEDPWFWTFPYQSDNWRKWVNNSSNMGSSSKSSSGNNESSLDVSSHSISWSHNSSLKGSDYGSSSWCHAYVQSVKADSASGWSIAGIGKSSIAAEDDHFSMDTNMLQSSSKMCDKGTDDYCSFFSSRMMTSFHYVSCSFSSQPLSAILYQDSDSSEDWFHSSRSRSSRYDSSSWQFKAHWHESSRIYKTQTVMSCAESMITLHSSSRYHGHLSKFCIGSMSSCSSSSLPLTVLCSQMD\n",
    )
    .unwrap();
    let t17_6 = ("t17_6", "GFIWQTTSYDTLGGPVECWPCSSKPIQNDKSDSSCYSGVMGSASMSSSSGRMSIQDHPPYSINSYNSSSSNFIESEECTRPYQSDEWIMWVNNSSCFGSSSADSSRPNESSLSVSHSGSQSWNSSLSKGSDYASSFWCHAWGDWTVAGSASYDSIGGIGKSSFAAEDIHWSIDNMIQASSKMCDRGKDDACMEFSGSMMTSFHYVSCTIWSYPLSKGHADIHWWHGTYPYDWQAFTEWDRIMCRCSQMEHTSEHWPRVFEGCPQAVKKHPKIHFHM");
    let t17_3 = ("t17_3", "EHRPLESCQNALCCLTIFPNVQHVMTPSLSEITDTSSSTWERESSTWSSNTVHQDWKWPGSSVSIQNTKSSFSSCFSSHSMSARSMSSSSGRMSIQDHVQPFSINSSNPSSSMFISHKECTFPYQSDSWRMWVNNSSQAGSSSASSSGANESSLSVSHSISLSHNSSLSKGSDYRSSSWCHAYVQSVKADSASGKSIAGIGKSSIAAEDDHFSMDTNMLQSSSKMCDKGKDDYCSKFSSSMMTSFHYVSCSFSSQPLSAIQSDESEGWFHSSRSRSSIYDSSSWQFAHWHESSRISKTQTVMSCAISAITLHSSSRYHGHLSKFGCIRSMSSSSSCSCNCAWILPMTSLCEYIWYEIKSYKWECQCHMWEEVWFVDMPDNKMALGCN");
    std::fs::write(dir.join("two.faa"), fasta(&[t17_6, t17_3])).unwrap();
    std::fs::write(dir.join("one.faa"), fasta(&[t17_6])).unwrap();
    let mut seen = Vec::new();
    for db in ["one.faa", "two.faa"] {
        let common = [
            "blastp", "-q", "q.faa", "-d", db, "--ext", "global", "-p", "1", "--quiet",
            "--comp-based-stats", "0", "--masking", "0",
        ];
        let rows = rows_by_fields(dir.path(), &common, "t17_6");
        assert!(rows.iter().all(|row| row.split('\t').nth(2) == Some("506")), "{db}: {rows:?}");
        seen.push(rows[1].split('\t').skip(4).collect::<Vec<_>>().join(" "));
    }
    assert_eq!(seen[0], seen[1]);
}

/// SP-1: a semi-global band of 128..254 diagonals passed the byte tier's
/// u8 counter check but not its i8 row counter and aborted the run ("Band
/// size exceeds row counter maximum.", as upstream does).  It now goes to
/// the 16-bit tier.
#[test]
fn ext_global_wide_band_moves_to_the_next_score_width() {
    let dir = WorkDir::new("ext-global-wide-band");
    std::fs::write(
        dir.join("q.faa"),
        ">q11_0\nWRFHLLNCLLLRGQLFLLALEFAFLFPLNELGRLPIQMLVLPMCWIHLLLACPTYIWQLELACMDEESFTQIGILTFLLWCVVTETNLSDNHLILDKLGAKKSVHDCHTCTLVNKAMLCLRVLVMLQLLLKPQMVQPFPLPQLFLAIYSKLYLPILHWEDLYLCLCPLVYHWIAMLLRVLMRWASLLLSTTWVPILLLLLDNLDPTKGLLLMDLNVHIYLKKLSLLNTWSWEFIETNTMEYLLILGFLLRGLLLLLCMPNLLLLQEQFLIKRWKPETYLLTTLHLDKPLLELSLLGLNFHLFNSKLIYATMLPKAVHAWKCWGLLVYMK\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("t.faa"),
        ">t11_3\nSDGGLLIAYIKSFLGQVEYGTGPDLTDPSITKQCMKWANNPHVCNHWCLMDTGLVGWEPTQILWFKFELETNTAAQILSVEHLSLDKLGNLNSCVKCLLVHWLCCCPRTLVEFLQLLLKPQMVQRFCLPTLFLAGYGWLILPILWIEIELLVLPPRVVLIRVLYRWQSLLVNNMSIPSLRLLLPNLVITKHLLLSDKLVLIYLKNISWLNTEFWIMDLTNTHTGEYIKTFLLRGALESLFMTNLLWQKCFDKPKWNLLTTTRLQMWFEGNLELAVQQHHSQPIAMFIVMYDTSCFCIYQHIHFYH\n",
    )
    .unwrap();
    let common = ["blastp", "-q", "q.faa", "-d", "t.faa", "--ext", "global", "-p", "1", "--quiet"];
    let rows = rows_by_fields(dir.path(), &common, "t11_3");
    assert!(rows.iter().all(|row| row.split('\t').nth(2) == Some("243")), "{rows:?}");
    assert_eq!(rows[1], rows[2].rsplit_once('\t').unwrap().0);
}

/// R9-RR-2: three HSP bands of a repeat query against the same target run
/// in one batch.  With upstream's batch effect the later bands lose their
/// score (1699/1698 instead of 1849/1848), so upstream picks a different
/// band above the default sensitivity than at the default one.  Batch
/// independent scoring reports the same alignment at every sensitivity.
#[test]
fn ext_global_repeat_query_reports_the_same_alignment_at_every_sensitivity() {
    let dir = WorkDir::new("ext-global-repeat");
    let unit = "DSAIESYSKANLFYHTGMRSIMPKHQHHPIWMHFFSNCDKGERSKHQPTSMYRMDCKYCKWNLWAFPRHAKIFCEREVNDHHSKGASVCGIKNVTTYGPIDQPFRRHAPVWTMRMHEEHIPDLVMKANTDCRMVQKSAHDQCGVMFSFTTRSWDIRTVLVGTTVKLPYHLFVTKWSHQVETAYPAVCTPVWESDGDVRQPKISSFMQSTMEHQYAKFACHFIALMNIYSESWETYKHTQAPQTYGVHVHTHVYWFINGMYMHHHEFIFDKPEQQVFHPAEHWNNETMTHDSEACVYTWSFHGEHGGLEWCFRDEMPRQTNQHYNACHGQRNNPHYGE";
    std::fs::write(dir.join("q.faa"), format!(">qrep\n{}\n", unit.repeat(3))).unwrap();
    std::fs::write(
        dir.join("t.faa"),
        ">t1_0\nDSAIESYSKANLFYHTGMRSIYPKHQHHPIWMHFFSNCDKGERSKHQPTSMYRMDPKYCKWNLWAFPRHAKIFCEREVNDHHSKGASVCGIKNVTTYGPIDQPFRRHDPVWTMRMHEEHIPDLVMKANTDCRMVQKSAHDQCFVMFSFTTRSWDIRTVWVGTTVKLPYHLFVTKWSHQVETAYPAVCPPVWESDGDVRQPKISSFMYSTMEHQYAKFACHFIALMNIYSESLETYKHLQMPQTYGVHVHTHVYWFINGMYMHHHEFIFDKPEQQVFHPAEHWNNETMTHDYEACVYTWSFHGEHGGLEWCFRDEMPRQTNQHYNACHGQRNNPHYGE\n",
    )
    .unwrap();
    for sensitivity in [&[][..], &["--mid-sensitive"][..], &["--very-sensitive"][..]] {
        let mut common = vec!["blastp", "-q", "q.faa", "-d", "t.faa", "--ext", "global", "-p", "1", "--quiet"];
        common.extend(sensitivity);
        let rows = rows_by_fields(dir.path(), &common, "t1_0");
        assert_eq!(score_evalue(&rows[0]), score_evalue(&rows[1]), "{sensitivity:?}");
        assert_eq!(rows[1], rows[2].rsplit_once('\t').unwrap().0, "{sensitivity:?}");
        let fields: Vec<&str> = rows[1].split('\t').collect();
        assert_eq!(fields[2], "1849", "{sensitivity:?}: {rows:?}");
        assert_eq!(&fields[4..8], ["338", "674", "1", "337"], "{sensitivity:?}");
    }
}

/// R9-RR-1: `--un` and `--al` are opened before the reference is read, so
/// naming the FASTA database (read in place) or its `.dmnd` truncated it.
#[test]
fn unaligned_and_aligned_outputs_that_are_the_database_are_refused() {
    let dir = WorkDir::new("un-al-database");
    std::fs::write(dir.join("q.faa"), format!(">q0_0\n{Q0_0}\n")).unwrap();
    std::fs::write(dir.join("db.faa"), fasta(T0)).unwrap();
    run_ok(dir.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
    let original = std::fs::read(dir.join("db.faa")).unwrap();
    let dmnd = std::fs::read(dir.join("db.dmnd")).unwrap();
    for args in [
        &["blastp", "-q", "q.faa", "-d", "db.faa", "--un", "db.faa"][..],
        &["blastp", "-q", "q.faa", "-d", "db.faa", "--al", "./db.faa"][..],
        &["blastp", "-q", "q.faa", "-d", "db", "--un", "db.dmnd"][..],
        &["blastp", "-q", "q.faa", "-d", "db.dmnd", "--al", "db.dmnd"][..],
        &["blastx", "-q", "q.faa", "-d", "db", "--al", "db.dmnd"][..],
    ] {
        let output = diamond(dir.path(), args);
        assert!(!output.status.success(), "{args:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("is the same file as the input file"), "{args:?}: {stderr}");
        assert_eq!(std::fs::read(dir.join("db.faa")).unwrap(), original);
        assert_eq!(std::fs::read(dir.join("db.dmnd")).unwrap(), dmnd);
    }
    // Other paths still work.
    run_ok(
        dir.path(),
        &["blastp", "-q", "q.faa", "-d", "db", "--un", "un.faa", "--al", "al.faa", "--quiet"],
    );
    assert!(std::fs::read_to_string(dir.join("al.faa")).unwrap().contains(">q0_0"));
}
