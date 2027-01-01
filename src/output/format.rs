use std::io::{self, Write};

use crate::align::hsp::HspContext;
use crate::basic::packed_transcript::EditOperation;
use crate::basic::value::{TaxId, AMINO_ACID_ALPHABET, LETTER_MASK, NUCLEOTIDE_ALPHABET};
use crate::data::taxonomy::TaxonomyTree;
use crate::dp::swipe::HspValues;
use crate::util::escape_sequences::{EscapeSequences, XML};
use crate::util::sequence::FASTA_HEADER_SEP;

/// C++ iostream `defaultfloat` at its default six significant digits.
/// Select fixed/scientific notation after rounding, including exponent carry.
pub fn format_default_float(value: f64) -> String {
    if let Some(text) = format_non_finite(value) {
        return text.to_owned();
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".to_owned()
        } else {
            "0".to_owned()
        };
    }
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').unwrap();
    let exponent: i32 = exponent.parse().unwrap();
    if !(-4..6).contains(&exponent) {
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        format!("{mantissa}e{exponent:+03}")
    } else {
        let decimals = (5 - exponent) as usize;
        let fixed = format!("{value:.decimals$}");
        if decimals == 0 {
            fixed
        } else {
            fixed.trim_end_matches('0').trim_end_matches('.').to_owned()
        }
    }
}

/// C printf/defaultfloat spellings, including the sign of a NaN.
pub(crate) fn format_non_finite(value: f64) -> Option<&'static str> {
    if value.is_nan() {
        Some(if value.is_sign_negative() {
            "-nan"
        } else {
            "nan"
        })
    } else if value.is_infinite() {
        Some(if value.is_sign_negative() {
            "-inf"
        } else {
            "inf"
        })
    } else {
        None
    }
}

/// C `snprintf("%lf", value)`: six fractional digits for finite values.
pub fn format_fixed_float(value: f64) -> String {
    format_fixed_precision(value, 6)
}

pub(crate) fn format_fixed_precision(value: f64, precision: usize) -> String {
    format_non_finite(value).map_or_else(|| format!("{value:.precision$}"), str::to_owned)
}

/// Matches Source's format_double, including its signed remainder for
/// negative values (for example -0.5 prints as "0.-5").
pub fn format_double(x: f64) -> String {
    crate::util::string::format_double(x)
}

/// Matches C++ `print_e(x)`.
///
/// Zero → "0.0". Otherwise scientific with 2 fractional digits, an explicit
/// `+`/`-` exponent sign, and the exponent padded to at least 2 digits.
/// Rust's `{:.2e}` omits the sign for positive exponents and the leading zero
/// for single-digit exponents (`8.35e-9` instead of `8.35e-09`).
pub fn format_evalue(x: f64) -> String {
    if let Some(text) = format_non_finite(x) {
        return text.to_owned();
    }
    if x == 0.0 {
        return "0.0".to_string();
    }
    let s = format!("{:.2e}", x);
    let bytes = s.as_bytes();
    let Some(epos) = bytes.iter().position(|&b| b == b'e') else {
        return s;
    };
    let (mantissa, exp) = s.split_at(epos);
    let exp = &exp[1..]; // strip 'e'
    let (sign, digits) = match exp.as_bytes().first() {
        Some(b'-') => ("-", &exp[1..]),
        Some(b'+') => ("+", &exp[1..]),
        _ => ("+", exp),
    };
    if digits.len() == 1 {
        format!("{}e{}0{}", mantissa, sign, digits)
    } else {
        format!("{}e{}{}", mantissa, sign, digits)
    }
}

/// Output format codes matching the C++ enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FormatCode {
    Pairwise = 0,
    Xml = 5,
    Tabular = 6,
    /// Source internal binary-clustering tag; CLI spellings require WITH_MCL.
    Bin1 = 8,
    /// Source OutputFormat::EDGE internal tag; CLI spelling is `edge`.
    Edge = 9,
    Daa = 100,
    Sam = 101,
    Taxon = 102,
    Paf = 103,
    JsonFlat = 104,
}

impl FormatCode {
    pub fn parse(s: &str) -> Option<Self> {
        Self::parse_bytes(s.as_bytes())
    }
    pub fn parse_bytes(s: &[u8]) -> Option<Self> {
        match s {
            b"0" => Some(Self::Pairwise),
            b"5" | b"xml" => Some(Self::Xml),
            b"6" | b"tab" => Some(Self::Tabular),
            b"edge" => Some(Self::Edge),
            b"bin1" | b"clus" if cfg!(feature = "mcl") => Some(Self::Bin1),
            b"100" | b"daa" => Some(Self::Daa),
            b"101" | b"sam" => Some(Self::Sam),
            b"102" => Some(Self::Taxon),
            b"103" | b"paf" => Some(Self::Paf),
            b"104" | b"json-flat" => Some(Self::JsonFlat),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct OutputFlags(pub u32);

impl OutputFlags {
    pub const NONE: OutputFlags = OutputFlags(0);
    pub const FULL_TITLES: OutputFlags = OutputFlags(1);
    pub const ALL_SEQIDS: OutputFlags = OutputFlags(1 << 1);
    pub const TARGET_SEQS: OutputFlags = OutputFlags(1 << 2);
    pub const SELF_ALN_SCORES: OutputFlags = OutputFlags(1 << 3);
    pub const IS_STRING: OutputFlags = OutputFlags(1 << 4);
    pub const IS_ARRAY: OutputFlags = OutputFlags(1 << 5);
    pub const SSEQID: OutputFlags = OutputFlags(1 << 6);
    pub const DEFAULT_REPORT_UNALIGNED: OutputFlags = OutputFlags(1 << 7);
    pub const NO_REALIGN: OutputFlags = OutputFlags(1 << 8);

    pub fn any(self, rhs: OutputFlags) -> bool {
        self.0 & rhs.0 != 0
    }
}

impl std::ops::BitOr for OutputFlags {
    type Output = OutputFlags;

    fn bitor(self, rhs: OutputFlags) -> OutputFlags {
        OutputFlags(self.0 | rhs.0)
    }
}

impl std::ops::BitOrAssign for OutputFlags {
    fn bitor_assign(&mut self, rhs: OutputFlags) {
        self.0 |= rhs.0;
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormatKind {
    Daa,
    BlastTab,
    BlastXml,
    Sam,
    BlastPairwise,
    Null,
    Taxon,
    Paf,
    Edge,
    Json,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputCommand {
    BlastP,
    BlastX,
    View,
    Other,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OutputFormatSpec {
    pub code: OutputFormatKind,
    pub query_separator: char,
    pub needs_taxon_id_lists: bool,
    pub needs_taxon_nodes: bool,
    pub needs_taxon_scientific_names: bool,
    pub needs_taxon_ranks: bool,
    pub needs_paired_end_info: bool,
    pub hsp_values: HspValues,
    pub flags: OutputFlags,
}

impl OutputFormatSpec {
    pub fn new(
        code: OutputFormatKind,
        hsp_values: HspValues,
        flags: OutputFlags,
        query_separator: char,
    ) -> Self {
        Self {
            code,
            query_separator,
            needs_taxon_id_lists: false,
            needs_taxon_nodes: false,
            needs_taxon_scientific_names: false,
            needs_taxon_ranks: false,
            needs_paired_end_info: false,
            hsp_values,
            flags,
        }
    }

    pub fn null_format() -> Self {
        Self::new(
            OutputFormatKind::Null,
            HspValues::TRANSCRIPT,
            OutputFlags::NONE,
            '\0',
        )
    }

    pub fn daa_format(salltitles: bool, sallseqid: bool) -> Self {
        let flags = OutputFlags::SSEQID
            | if salltitles {
                OutputFlags::FULL_TITLES | OutputFlags::ALL_SEQIDS
            } else if sallseqid {
                OutputFlags::ALL_SEQIDS
            } else {
                OutputFlags::NONE
            };
        Self::new(OutputFormatKind::Daa, HspValues::TRANSCRIPT, flags, '\0')
    }

    pub fn paf_format() -> Self {
        Self::new(
            OutputFormatKind::Paf,
            HspValues::TRANSCRIPT,
            OutputFlags::SSEQID | OutputFlags::DEFAULT_REPORT_UNALIGNED,
            '\0',
        )
    }

    pub fn sam_format() -> Self {
        Self::new(
            OutputFormatKind::Sam,
            HspValues::TRANSCRIPT,
            OutputFlags::SSEQID | OutputFlags::DEFAULT_REPORT_UNALIGNED,
            '\0',
        )
    }

    pub fn xml_format() -> Self {
        Self::new(
            OutputFormatKind::BlastXml,
            HspValues::TRANSCRIPT,
            OutputFlags::FULL_TITLES
                | OutputFlags::SSEQID
                | OutputFlags::DEFAULT_REPORT_UNALIGNED
                | OutputFlags::ALL_SEQIDS,
            '\0',
        )
    }

    pub fn pairwise_format() -> Self {
        Self::new(
            OutputFormatKind::BlastPairwise,
            HspValues::TRANSCRIPT,
            OutputFlags::FULL_TITLES
                | OutputFlags::SSEQID
                | OutputFlags::DEFAULT_REPORT_UNALIGNED
                | OutputFlags::ALL_SEQIDS,
            '\0',
        )
    }

    pub fn taxon_format(include_lineage: bool) -> Self {
        let mut format = Self::new(
            OutputFormatKind::Taxon,
            HspValues::NONE,
            OutputFlags::DEFAULT_REPORT_UNALIGNED,
            '\0',
        );
        format.needs_taxon_id_lists = true;
        format.needs_taxon_nodes = true;
        format.needs_taxon_scientific_names = include_lineage;
        format
    }

    pub fn edge_format() -> Self {
        Self::new(
            OutputFormatKind::Edge,
            HspValues::COORDS,
            OutputFlags::SSEQID,
            '\0',
        )
    }

    pub fn report_unaligned(&self, report_unaligned: i32) -> bool {
        report_unaligned != 0
            && (report_unaligned != -1 || self.flags.any(OutputFlags::DEFAULT_REPORT_UNALIGNED))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ResolvedOutputFormat {
    Tabular(TabularFormat),
    Spec(OutputFormatSpec),
}

pub const DEFAULT_MAX_TARGET_SEQS: i64 = 25;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutputInitConfig<'a> {
    pub output_format: &'a [&'a str],
    pub daa_file: &'a str,
    pub command: OutputCommand,
    pub include_lineage: bool,
    pub frame_shift: i32,
    pub query_translated: bool,
    pub score_matrix_name: &'a str,
    pub ext: &'a str,
    pub multiprocessing: bool,
    pub global_ranking_targets: u32,
    pub toppercent: Option<f64>,
    pub max_target_seqs: Option<i64>,
    pub min_bit_score: f64,
    pub query_range_culling: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutputInitConfigBytes<'a> {
    pub output_format: &'a [&'a [u8]],
    pub daa_file: &'a std::path::Path,
    pub command: OutputCommand,
    pub include_lineage: bool,
    pub frame_shift: i32,
    pub query_translated: bool,
    pub score_matrix_name: &'a [u8],
    pub ext: &'a [u8],
    pub multiprocessing: bool,
    pub global_ranking_targets: u32,
    pub toppercent: Option<f64>,
    pub max_target_seqs: Option<i64>,
    pub min_bit_score: f64,
    pub query_range_culling: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct OutputInit {
    pub output_format: ResolvedOutputFormat,
    pub max_target_seqs: i64,
    pub toppercent: Option<f64>,
    pub message: String,
    pub dp_fields: HspValues,
}

fn raw_output_error(prefix: &[u8], value: &[u8], suffix: &[u8]) -> std::io::Error {
    let mut message = prefix.to_vec();
    message.extend_from_slice(value);
    message.extend_from_slice(suffix);
    std::io::Error::other(crate::util::io::RawDiagnosticError(message))
}

/// Matches C++ `get_output_format(output_format, daa_file, command)`.
pub fn get_output_format(
    output_format: &[&str],
    daa_file: &str,
    command: OutputCommand,
    include_lineage: bool,
    frame_shift: i32,
    query_translated: bool,
    score_matrix_name: &str,
) -> Result<ResolvedOutputFormat, String> {
    let fields = output_format
        .iter()
        .map(|value| value.as_bytes())
        .collect::<Vec<_>>();
    get_output_format_bytes(
        &fields,
        std::path::Path::new(daa_file),
        command,
        include_lineage,
        frame_shift,
        query_translated,
        score_matrix_name.as_bytes(),
    )
    .map_err(|error| error.to_string())
}

pub fn get_output_format_bytes(
    output_format: &[&[u8]],
    daa_file: &std::path::Path,
    command: OutputCommand,
    include_lineage: bool,
    frame_shift: i32,
    query_translated: bool,
    score_matrix_name: &[u8],
) -> std::io::Result<ResolvedOutputFormat> {
    if output_format.is_empty() {
        if daa_file.as_os_str().is_empty() || command == OutputCommand::View {
            return Ok(ResolvedOutputFormat::Tabular(TabularFormat::new_bytes(
                output_format,
                false,
                frame_shift,
                query_translated,
                score_matrix_name,
            )?));
        } else if matches!(command, OutputCommand::BlastP | OutputCommand::BlastX)
            && !daa_file.as_os_str().is_empty()
        {
            return Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::daa_format(
                false, false,
            )));
        }
    }

    let Some(&format) = output_format.first() else {
        return Err(std::io::Error::other("Invalid output format"));
    };
    match format {
        b"tab" | b"6" => Ok(ResolvedOutputFormat::Tabular(TabularFormat::new_bytes(
            output_format,
            false,
            frame_shift,
            query_translated,
            score_matrix_name,
        )?)),
        b"sam" | b"101" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::sam_format())),
        b"xml" | b"5" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::xml_format())),
        b"daa" | b"100" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::daa_format(
            false, false,
        ))),
        b"0" => Ok(ResolvedOutputFormat::Spec(
            OutputFormatSpec::pairwise_format(),
        )),
        b"null" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::null_format())),
        b"102" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::taxon_format(
            include_lineage,
        ))),
        b"paf" | b"103" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::paf_format())),
        b"edge" => Ok(ResolvedOutputFormat::Spec(OutputFormatSpec::edge_format())),
        b"json-flat" | b"104" => Ok(ResolvedOutputFormat::Tabular(TabularFormat::new_bytes(
            output_format,
            true,
            frame_shift,
            query_translated,
            score_matrix_name,
        )?)),
        _ => Err(raw_output_error(
            b"Invalid output format: ",
            format,
            b"\nAllowed values: 0,5,xml,6,tab,100,daa,101,sam,102,103,104,paf",
        )),
    }
}

/// Matches C++ `init_output(int64_t& max_target_seqs)`.
pub fn init_output(cfg: &OutputInitConfig<'_>) -> Result<OutputInit, String> {
    let fields = cfg
        .output_format
        .iter()
        .map(|value| value.as_bytes())
        .collect::<Vec<_>>();
    init_output_bytes(&OutputInitConfigBytes {
        output_format: &fields,
        daa_file: std::path::Path::new(cfg.daa_file),
        score_matrix_name: cfg.score_matrix_name.as_bytes(),
        ext: cfg.ext.as_bytes(),
        command: cfg.command,
        include_lineage: cfg.include_lineage,
        frame_shift: cfg.frame_shift,
        query_translated: cfg.query_translated,
        multiprocessing: cfg.multiprocessing,
        global_ranking_targets: cfg.global_ranking_targets,
        toppercent: cfg.toppercent,
        max_target_seqs: cfg.max_target_seqs,
        min_bit_score: cfg.min_bit_score,
        query_range_culling: cfg.query_range_culling,
    })
    .map_err(|error| error.to_string())
}

pub fn init_output_bytes(cfg: &OutputInitConfigBytes<'_>) -> std::io::Result<OutputInit> {
    let mut output_format = get_output_format_bytes(
        cfg.output_format,
        cfg.daa_file,
        cfg.command,
        cfg.include_lineage,
        cfg.frame_shift,
        cfg.query_translated,
        cfg.score_matrix_name,
    )?;

    if cfg.ext == b"none" && cfg.frame_shift != 0 {
        return Err(std::io::Error::other(
            "Frameshift alignment does not support --ext none.",
        ));
    }
    if cfg.ext == b"none"
        && matches!(
            output_format,
            ResolvedOutputFormat::Spec(OutputFormatSpec {
                code: OutputFormatKind::Daa,
                ..
            })
        )
    {
        return Err(std::io::Error::other(
            "--ext none is not supported for DAA output.",
        ));
    }

    let needs_taxonomy = match &output_format {
        ResolvedOutputFormat::Tabular(format) => {
            format.needs_taxon_id_lists
                || format.needs_taxon_nodes
                || format.needs_taxon_scientific_names
        }
        ResolvedOutputFormat::Spec(format) => {
            format.needs_taxon_id_lists
                || format.needs_taxon_nodes
                || format.needs_taxon_scientific_names
        }
    };
    if cfg.command == OutputCommand::View && needs_taxonomy {
        return Err(std::io::Error::other(
            "Taxonomy features are not supported for the DAA format.",
        ));
    }

    if matches!(
        output_format,
        ResolvedOutputFormat::Spec(OutputFormatSpec {
            code: OutputFormatKind::Daa,
            ..
        })
    ) && cfg.multiprocessing
    {
        return Err(std::io::Error::other(
            "The DAA format is not supported in multiprocessing mode.",
        ));
    }
    if matches!(
        output_format,
        ResolvedOutputFormat::Spec(OutputFormatSpec {
            code: OutputFormatKind::Daa,
            ..
        })
    ) && cfg.global_ranking_targets != 0
    {
        return Err(std::io::Error::other(
            "The DAA format is not supported in global ranking mode.",
        ));
    }

    let mut toppercent = cfg.toppercent;
    if matches!(
        output_format,
        ResolvedOutputFormat::Spec(OutputFormatSpec {
            code: OutputFormatKind::Taxon,
            ..
        })
    ) && toppercent.is_none()
        && cfg.min_bit_score == 0.0
    {
        toppercent = Some(10.0);
    }

    let max_target_seqs;
    let message;
    if let Some(top) = toppercent {
        // The source's comparisons let NaN through; reject it as well.
        if !(0.0..=100.0).contains(&top) {
            return Err(std::io::Error::other(
                "Allowed value range for --top is between 0.0 and 100.0",
            ));
        }
        if top == 100.0 {
            toppercent = None;
            max_target_seqs = i64::MAX;
            message = "#Target sequences to report alignments for: unlimited\n".to_string();
        } else {
            // Search::Config initializes this output parameter to zero. C++
            // leaves it untouched while top-percent culling is active.
            max_target_seqs = 0;
            message = format!("Percentage range of top alignment score to report hits: {top}\n");
        }
    } else {
        let max = cfg.max_target_seqs.unwrap_or(DEFAULT_MAX_TARGET_SEQS);
        max_target_seqs = if cfg.max_target_seqs == Some(0) {
            i64::MAX
        } else {
            max
        };
        message = if max_target_seqs == i64::MAX {
            "#Target sequences to report alignments for: unlimited\n".to_string()
        } else {
            format!("#Target sequences to report alignments for: {max_target_seqs}\n")
        };
    }

    if cfg.frame_shift != 0 {
        match &mut output_format {
            ResolvedOutputFormat::Tabular(format)
                if format.hsp_values != HspValues::NONE || cfg.query_range_culling =>
            {
                format.hsp_values = HspValues::TRANSCRIPT;
            }
            ResolvedOutputFormat::Spec(format)
                if format.hsp_values != HspValues::NONE || cfg.query_range_culling =>
            {
                format.hsp_values = HspValues::TRANSCRIPT;
            }
            _ => {}
        }
    }

    let dp_fields = match &output_format {
        ResolvedOutputFormat::Tabular(format) => format.hsp_values,
        ResolvedOutputFormat::Spec(format) => format.hsp_values,
    };

    Ok(OutputInit {
        output_format,
        max_target_seqs,
        toppercent,
        message,
        dp_fields,
    })
}

/// Field IDs for tabular output (matching C++ FieldId enum).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u32)]
pub enum FieldId {
    QSeqId = 0,
    QGi = 1,
    QAcc = 2,
    QAccVer = 3,
    QLen = 4,
    SSeqId = 5,
    SAllSeqId = 6,
    SGi = 7,
    SAcc = 8,
    SAccVer = 9,
    SAllacc = 10,
    Stitle0 = 11,
    SLen = 12,
    QStart = 13,
    QEnd = 14,
    SStart = 15,
    SEnd = 16,
    QSeq = 17,
    SSeq = 18,
    EValue = 19,
    BitScore = 20,
    Score = 21,
    Length = 22,
    PIdent = 23,
    NIdent = 24,
    Mismatch = 25,
    Positive = 26,
    GapOpen = 27,
    Gaps = 28,
    PPos = 29,
    QFrameField = 30,
    QFrame = 31,
    BTop = 33,
    STaxIds = 34,
    SSciNames = 35,
    SSKingdoms = 38,
    STitle = 39,
    SAllTitles = 40,
    SStrand = 41,
    QCovS = 42,
    QCovHsp = 43,
    QTitle = 45,
    FullSSeq = 48,
    QQual = 49,
    QNum = 50,
    SNum = 51,
    SCovHsp = 52,
    FullQQual = 53,
    FullQSeq = 54,
    QSeqGapped = 55,
    SSeqGapped = 56,
    QStrand = 57,
    Cigar = 58,
    SKingdoms = 59,
    SPhylums = 60,
    FullQSeqMate = 62,
    QSeqTranslated = 63,
    HspNum = 66,
    NormalizedBitscore = 67,
    NormalizedNident = 68,
    ApproxPIdent = 71,
    CorrectedBitScore = 72,
    NegEValue = 73,
    Reserved1 = 74,
    Reserved2 = 75,
    SLineages = 76,
    // COUNT is also the source registry's first dynamically allocated ID.
    Count = 77,
    SCellularRoot = 78,
    SAcellularRoot = 79,
    SDomain = 80,
    SRealm = 81,
    SKingdom = 82,
    SSubkingdom = 83,
    SSuperphylum = 84,
    SPhylum = 85,
    SSubphylum = 86,
    SSuperclass = 87,
    SClassRank = 88,
    SSubclass = 89,
    SInfraclass = 90,
    SCohort = 91,
    SSubcohort = 92,
    SSuperorder = 93,
    SOrder = 94,
    SSuborder = 95,
    SInfraorder = 96,
    SParvorder = 97,
    SSuperfamily = 98,
    SFamily = 99,
    SSubfamily = 100,
    STribe = 101,
    SSubtribe = 102,
    SGenus = 103,
    SSubgenus = 104,
    SSection = 105,
    SSubsection = 106,
    SSeries = 107,
    SSpeciesGroup = 108,
    SSpeciesSubgroup = 109,
    SSpecies = 110,
    SSubspecies = 111,
    SVarietas = 112,
    SForma = 113,
    SStrain = 114,
    SBiotype = 115,
    SClade = 116,
    SFormaSpecialis = 117,
    SGenotype = 118,
    SIsolate = 119,
    SMorph = 120,
    SPathogroup = 121,
    SSerogroup = 122,
    SSerotype = 123,
    SSubvariety = 124,
}

impl FieldId {
    pub fn taxonomy_rank(self) -> Option<crate::data::taxonomy_nodes::Rank> {
        let id = self as u32;
        if (77..=124).contains(&id) {
            crate::data::taxonomy_nodes::Rank::from_index((id - 76) as usize)
        } else {
            None
        }
    }

    pub fn from_name(name: &str) -> Option<Self> {
        Self::from_name_bytes(name.as_bytes())
    }
    pub fn from_name_bytes(name: &[u8]) -> Option<Self> {
        match name {
            b"qseqid" => Some(Self::QSeqId),
            b"qlen" => Some(Self::QLen),
            b"sseqid" => Some(Self::SSeqId),
            b"sallseqid" => Some(Self::SAllSeqId),
            b"slen" => Some(Self::SLen),
            b"qstart" => Some(Self::QStart),
            b"qend" => Some(Self::QEnd),
            b"sstart" => Some(Self::SStart),
            b"send" => Some(Self::SEnd),
            b"qseq" => Some(Self::QSeq),
            b"sseq" => Some(Self::SSeq),
            b"evalue" => Some(Self::EValue),
            b"bitscore" => Some(Self::BitScore),
            b"score" => Some(Self::Score),
            b"length" => Some(Self::Length),
            b"pident" => Some(Self::PIdent),
            b"nident" => Some(Self::NIdent),
            b"mismatch" => Some(Self::Mismatch),
            b"positive" => Some(Self::Positive),
            b"gapopen" => Some(Self::GapOpen),
            b"gaps" => Some(Self::Gaps),
            b"ppos" => Some(Self::PPos),
            b"qframe" => Some(Self::QFrame),
            b"btop" => Some(Self::BTop),
            b"staxids" => Some(Self::STaxIds),
            b"sscinames" => Some(Self::SSciNames),
            b"sskingdoms" => Some(Self::SSKingdoms),
            b"stitle" => Some(Self::STitle),
            b"salltitles" => Some(Self::SAllTitles),
            b"qcovhsp" => Some(Self::QCovHsp),
            b"qtitle" => Some(Self::QTitle),
            b"full_sseq" => Some(Self::FullSSeq),
            b"qqual" => Some(Self::QQual),
            b"qnum" => Some(Self::QNum),
            b"snum" => Some(Self::SNum),
            b"scovhsp" => Some(Self::SCovHsp),
            b"full_qqual" => Some(Self::FullQQual),
            b"full_qseq" => Some(Self::FullQSeq),
            b"qseq_gapped" => Some(Self::QSeqGapped),
            b"sseq_gapped" => Some(Self::SSeqGapped),
            b"qstrand" => Some(Self::QStrand),
            b"cigar" => Some(Self::Cigar),
            b"skingdoms" => Some(Self::SKingdoms),
            b"sphylums" => Some(Self::SPhylums),
            b"full_qseq_mate" => Some(Self::FullQSeqMate),
            b"qseq_translated" => Some(Self::QSeqTranslated),
            b"hspnum" => Some(Self::HspNum),
            // C++ `blast_tab_format.cpp` registers exactly these spellings.
            // Do not accept BLAST aliases absent from upstream DIAMOND: its
            // CLI reports them as invalid output fields.
            b"normalized_nident" => Some(Self::NormalizedNident),
            b"normalized_bitscore" => Some(Self::NormalizedBitscore),
            b"approx_pident" => Some(Self::ApproxPIdent),
            b"corrected_bitscore" => Some(Self::CorrectedBitScore),
            b"slineages" => Some(Self::SLineages),
            b"ssuperkingdom" => Some(Self::Count),
            b"scellular_root" => Some(Self::SCellularRoot),
            b"sacellular_root" => Some(Self::SAcellularRoot),
            b"sdomain" => Some(Self::SDomain),
            b"srealm" => Some(Self::SRealm),
            b"skingdom" => Some(Self::SKingdom),
            b"ssubkingdom" => Some(Self::SSubkingdom),
            b"ssuperphylum" => Some(Self::SSuperphylum),
            b"sphylum" => Some(Self::SPhylum),
            b"ssubphylum" => Some(Self::SSubphylum),
            b"ssuperclass" => Some(Self::SSuperclass),
            b"sclass" => Some(Self::SClassRank),
            b"ssubclass" => Some(Self::SSubclass),
            b"sinfraclass" => Some(Self::SInfraclass),
            b"scohort" => Some(Self::SCohort),
            b"ssubcohort" => Some(Self::SSubcohort),
            b"ssuperorder" => Some(Self::SSuperorder),
            b"sorder" => Some(Self::SOrder),
            b"ssuborder" => Some(Self::SSuborder),
            b"sinfraorder" => Some(Self::SInfraorder),
            b"sparvorder" => Some(Self::SParvorder),
            b"ssuperfamily" => Some(Self::SSuperfamily),
            b"sfamily" => Some(Self::SFamily),
            b"ssubfamily" => Some(Self::SSubfamily),
            b"stribe" => Some(Self::STribe),
            b"ssubtribe" => Some(Self::SSubtribe),
            b"sgenus" => Some(Self::SGenus),
            b"ssubgenus" => Some(Self::SSubgenus),
            b"ssection" => Some(Self::SSection),
            b"ssubsection" => Some(Self::SSubsection),
            b"sseries" => Some(Self::SSeries),
            b"sspecies_group" => Some(Self::SSpeciesGroup),
            b"sspecies_subgroup" => Some(Self::SSpeciesSubgroup),
            b"sspecies" => Some(Self::SSpecies),
            b"ssubspecies" => Some(Self::SSubspecies),
            b"svarietas" => Some(Self::SVarietas),
            b"sforma" => Some(Self::SForma),
            b"sstrain" => Some(Self::SStrain),
            b"sbiotype" => Some(Self::SBiotype),
            b"sclade" => Some(Self::SClade),
            b"sforma_specialis" => Some(Self::SFormaSpecialis),
            b"sgenotype" => Some(Self::SGenotype),
            b"sisolate" => Some(Self::SIsolate),
            b"smorph" => Some(Self::SMorph),
            b"spathogroup" => Some(Self::SPathogroup),
            b"sserogroup" => Some(Self::SSerogroup),
            b"sserotype" => Some(Self::SSerotype),
            b"ssubvariety" => Some(Self::SSubvariety),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OutputField {
    pub id: FieldId,
    pub key: &'static str,
    pub clust_key: &'static str,
    pub description: &'static str,
    pub is_string: bool,
    pub is_array: bool,
}

impl FieldId {
    pub fn output_field(self) -> Option<OutputField> {
        if let Some(rank) = self.taxonomy_rank() {
            const KEYS: [&str; 48] = [
                "ssuperkingdom",
                "scellular_root",
                "sacellular_root",
                "sdomain",
                "srealm",
                "skingdom",
                "ssubkingdom",
                "ssuperphylum",
                "sphylum",
                "ssubphylum",
                "ssuperclass",
                "sclass",
                "ssubclass",
                "sinfraclass",
                "scohort",
                "ssubcohort",
                "ssuperorder",
                "sorder",
                "ssuborder",
                "sinfraorder",
                "sparvorder",
                "ssuperfamily",
                "sfamily",
                "ssubfamily",
                "stribe",
                "ssubtribe",
                "sgenus",
                "ssubgenus",
                "ssection",
                "ssubsection",
                "sseries",
                "sspecies_group",
                "sspecies_subgroup",
                "sspecies",
                "ssubspecies",
                "svarietas",
                "sforma",
                "sstrain",
                "sbiotype",
                "sclade",
                "sforma_specialis",
                "sgenotype",
                "sisolate",
                "smorph",
                "spathogroup",
                "sserogroup",
                "sserotype",
                "ssubvariety",
            ];
            const DESCRIPTIONS: [&str; 48] = [
                "Unique subject superkingdom(s), separated by a ';'",
                "Unique subject cellular root(s), separated by a ';'",
                "Unique subject acellular root(s), separated by a ';'",
                "Unique subject domain(s), separated by a ';'",
                "Unique subject realm(s), separated by a ';'",
                "Unique subject kingdom(s), separated by a ';'",
                "Unique subject subkingdom(s), separated by a ';'",
                "Unique subject superphylum(s), separated by a ';'",
                "Unique subject phylum(s), separated by a ';'",
                "Unique subject subphylum(s), separated by a ';'",
                "Unique subject superclass(s), separated by a ';'",
                "Unique subject class(s), separated by a ';'",
                "Unique subject subclass(s), separated by a ';'",
                "Unique subject infraclass(s), separated by a ';'",
                "Unique subject cohort(s), separated by a ';'",
                "Unique subject subcohort(s), separated by a ';'",
                "Unique subject superorder(s), separated by a ';'",
                "Unique subject order(s), separated by a ';'",
                "Unique subject suborder(s), separated by a ';'",
                "Unique subject infraorder(s), separated by a ';'",
                "Unique subject parvorder(s), separated by a ';'",
                "Unique subject superfamily(s), separated by a ';'",
                "Unique subject family(s), separated by a ';'",
                "Unique subject subfamily(s), separated by a ';'",
                "Unique subject tribe(s), separated by a ';'",
                "Unique subject subtribe(s), separated by a ';'",
                "Unique subject genus(s), separated by a ';'",
                "Unique subject subgenus(s), separated by a ';'",
                "Unique subject section(s), separated by a ';'",
                "Unique subject subsection(s), separated by a ';'",
                "Unique subject series(s), separated by a ';'",
                "Unique subject species group(s), separated by a ';'",
                "Unique subject species subgroup(s), separated by a ';'",
                "Unique subject species(s), separated by a ';'",
                "Unique subject subspecies(s), separated by a ';'",
                "Unique subject varietas(s), separated by a ';'",
                "Unique subject forma(s), separated by a ';'",
                "Unique subject strain(s), separated by a ';'",
                "Unique subject biotype(s), separated by a ';'",
                "Unique subject clade(s), separated by a ';'",
                "Unique subject forma specialis(s), separated by a ';'",
                "Unique subject genotype(s), separated by a ';'",
                "Unique subject isolate(s), separated by a ';'",
                "Unique subject morph(s), separated by a ';'",
                "Unique subject pathogroup(s), separated by a ';'",
                "Unique subject serogroup(s), separated by a ';'",
                "Unique subject serotype(s), separated by a ';'",
                "Unique subject subvariety(s), separated by a ';'",
            ];
            let index = rank as usize - 1;
            return Some(OutputField {
                id: self,
                key: KEYS[index],
                clust_key: "",
                description: DESCRIPTIONS[index],
                is_string: false,
                is_array: true,
            });
        }
        Some(match self {
            FieldId::QSeqId => OutputField {
                id: self,
                key: "qseqid",
                clust_key: "cseqid",
                description: "Query Seq - id",
                is_string: true,
                is_array: false,
            },
            FieldId::QLen => OutputField {
                id: self,
                key: "qlen",
                clust_key: "clen",
                description: "Query sequence length",
                is_string: false,
                is_array: false,
            },
            FieldId::SSeqId => OutputField {
                id: self,
                key: "sseqid",
                clust_key: "mseqid",
                description: "Subject Seq - id",
                is_string: true,
                is_array: false,
            },
            FieldId::SAllSeqId => OutputField {
                id: self,
                key: "sallseqid",
                clust_key: "",
                description: "All subject Seq - id(s), separated by a ';'",
                is_string: false,
                is_array: true,
            },
            FieldId::SLen => OutputField {
                id: self,
                key: "slen",
                clust_key: "mlen",
                description: "Subject sequence length",
                is_string: false,
                is_array: false,
            },
            FieldId::QStart => OutputField {
                id: self,
                key: "qstart",
                clust_key: "cstart",
                description: "Start of alignment in query",
                is_string: false,
                is_array: false,
            },
            FieldId::QEnd => OutputField {
                id: self,
                key: "qend",
                clust_key: "cend",
                description: "End of alignment in query",
                is_string: false,
                is_array: false,
            },
            FieldId::SStart => OutputField {
                id: self,
                key: "sstart",
                clust_key: "mstart",
                description: "Start of alignment in subject",
                is_string: false,
                is_array: false,
            },
            FieldId::SEnd => OutputField {
                id: self,
                key: "send",
                clust_key: "mend",
                description: "End of alignment in subject",
                is_string: false,
                is_array: false,
            },
            FieldId::QSeq => OutputField {
                id: self,
                key: "qseq",
                clust_key: "",
                description: "Aligned part of query sequence",
                is_string: true,
                is_array: false,
            },
            FieldId::SSeq => OutputField {
                id: self,
                key: "sseq",
                clust_key: "",
                description: "Aligned part of subject sequence",
                is_string: true,
                is_array: false,
            },
            FieldId::EValue => OutputField {
                id: self,
                key: "evalue",
                clust_key: "evalue",
                description: "Expect value",
                is_string: false,
                is_array: false,
            },
            FieldId::BitScore => OutputField {
                id: self,
                key: "bitscore",
                clust_key: "Bitscore",
                description: "Bit score",
                is_string: false,
                is_array: false,
            },
            FieldId::Score => OutputField {
                id: self,
                key: "score",
                clust_key: "score",
                description: "Raw score",
                is_string: false,
                is_array: false,
            },
            FieldId::Length => OutputField {
                id: self,
                key: "length",
                clust_key: "length",
                description: "Alignment length",
                is_string: false,
                is_array: false,
            },
            FieldId::PIdent => OutputField {
                id: self,
                key: "pident",
                clust_key: "pident",
                description: "Percentage of identical matches",
                is_string: false,
                is_array: false,
            },
            FieldId::NIdent => OutputField {
                id: self,
                key: "nident",
                clust_key: "nident",
                description: "Number of identical matches",
                is_string: false,
                is_array: false,
            },
            FieldId::Mismatch => OutputField {
                id: self,
                key: "mismatch",
                clust_key: "mismatch",
                description: "Number of mismatches",
                is_string: false,
                is_array: false,
            },
            FieldId::Positive => OutputField {
                id: self,
                key: "positive",
                clust_key: "positive",
                description: "Number of positive - scoring matches",
                is_string: false,
                is_array: false,
            },
            FieldId::GapOpen => OutputField {
                id: self,
                key: "gapopen",
                clust_key: "gapopen",
                description: "Number of gap openings",
                is_string: false,
                is_array: false,
            },
            FieldId::Gaps => OutputField {
                id: self,
                key: "gaps",
                clust_key: "gaps",
                description: "Total number of gaps",
                is_string: false,
                is_array: false,
            },
            FieldId::PPos => OutputField {
                id: self,
                key: "ppos",
                clust_key: "ppos",
                description: "Percentage of positive - scoring matches",
                is_string: false,
                is_array: false,
            },
            FieldId::QFrame => OutputField {
                id: self,
                key: "qframe",
                clust_key: "",
                description: "Query frame",
                is_string: false,
                is_array: false,
            },
            FieldId::BTop => OutputField {
                id: self,
                key: "btop",
                clust_key: "",
                description: "Blast traceback operations (BTOP)",
                is_string: true,
                is_array: false,
            },
            FieldId::STaxIds => OutputField {
                id: self,
                key: "staxids",
                clust_key: "",
                description:
                    "Unique Subject Taxonomy ID(s), separated by a ';' (in numerical order)",
                is_string: false,
                is_array: true,
            },
            FieldId::SSciNames => OutputField {
                id: self,
                key: "sscinames",
                clust_key: "",
                description: "Unique Subject Scientific Name(s), separated by a ';'",
                is_string: false,
                is_array: true,
            },
            FieldId::SSKingdoms => OutputField {
                id: self,
                key: "sskingdoms",
                clust_key: "",
                description: "Unique Subject Super Kingdom(s), separated by a ';'",
                is_string: false,
                is_array: true,
            },
            FieldId::STitle => OutputField {
                id: self,
                key: "stitle",
                clust_key: "",
                description: "Subject Title",
                is_string: true,
                is_array: false,
            },
            FieldId::SAllTitles => OutputField {
                id: self,
                key: "salltitles",
                clust_key: "",
                description: "All Subject Title(s), separated by a '<>'",
                is_string: false,
                is_array: true,
            },
            FieldId::QCovHsp => OutputField {
                id: self,
                key: "qcovhsp",
                clust_key: "ccovhsp",
                description: "Query coverage per HSP",
                is_string: false,
                is_array: false,
            },
            FieldId::QTitle => OutputField {
                id: self,
                key: "qtitle",
                clust_key: "",
                description: "Query title",
                is_string: true,
                is_array: false,
            },
            FieldId::FullSSeq => OutputField {
                id: self,
                key: "full_sseq",
                clust_key: "",
                description: "Subject sequence",
                is_string: true,
                is_array: false,
            },
            FieldId::QQual => OutputField {
                id: self,
                key: "qqual",
                clust_key: "",
                description: "Query quality values for the aligned part of the query",
                is_string: true,
                is_array: false,
            },
            FieldId::QNum => OutputField {
                id: self,
                key: "qnum",
                clust_key: "",
                description: "Query ordinal id",
                is_string: false,
                is_array: false,
            },
            FieldId::SNum => OutputField {
                id: self,
                key: "snum",
                clust_key: "",
                description: "Subject ordinal id",
                is_string: false,
                is_array: false,
            },
            FieldId::SCovHsp => OutputField {
                id: self,
                key: "scovhsp",
                clust_key: "mcovhsp",
                description: "Subject coverage per HSP",
                is_string: false,
                is_array: false,
            },
            FieldId::FullQQual => OutputField {
                id: self,
                key: "full_qqual",
                clust_key: "",
                description: "Query quality values",
                is_string: true,
                is_array: false,
            },
            FieldId::FullQSeq => OutputField {
                id: self,
                key: "full_qseq",
                clust_key: "",
                description: "Query sequence",
                is_string: true,
                is_array: false,
            },
            FieldId::QSeqGapped => OutputField {
                id: self,
                key: "qseq_gapped",
                clust_key: "",
                description: "Aligned part of query sequence (with gaps)",
                is_string: true,
                is_array: false,
            },
            FieldId::SSeqGapped => OutputField {
                id: self,
                key: "sseq_gapped",
                clust_key: "",
                description: "Aligned part of subject sequence (with gaps)",
                is_string: true,
                is_array: false,
            },
            FieldId::QStrand => OutputField {
                id: self,
                key: "qstrand",
                clust_key: "",
                description: "Query strand",
                is_string: true,
                is_array: false,
            },
            FieldId::Cigar => OutputField {
                id: self,
                key: "cigar",
                clust_key: "",
                description: "CIGAR string",
                is_string: true,
                is_array: false,
            },
            FieldId::SKingdoms => OutputField {
                id: self,
                key: "skingdoms",
                clust_key: "",
                description: "Unique Subject Kingdom(s), separated by a ';'",
                is_string: false,
                is_array: true,
            },
            FieldId::SPhylums => OutputField {
                id: self,
                key: "sphylums",
                clust_key: "",
                description: "Unique Subject Phylum(s), separated by a ';'",
                is_string: false,
                is_array: true,
            },
            FieldId::FullQSeqMate => OutputField {
                id: self,
                key: "full_qseq_mate",
                clust_key: "",
                description: "Query sequence of the mate",
                is_string: true,
                is_array: false,
            },
            FieldId::QSeqTranslated => OutputField {
                id: self,
                key: "qseq_translated",
                clust_key: "",
                description: "Aligned part of query sequence (translated)",
                is_string: true,
                is_array: false,
            },
            FieldId::HspNum => OutputField {
                id: self,
                key: "hspnum",
                clust_key: "",
                description: "Number of HSP within the subject",
                is_string: false,
                is_array: false,
            },
            FieldId::NormalizedBitscore => OutputField {
                id: self,
                key: "normalized_bitscore",
                clust_key: "",
                description: "Bitscore normalized by maximum self alignment score",
                is_string: false,
                is_array: false,
            },
            FieldId::NormalizedNident => OutputField {
                id: self,
                key: "normalized_nident",
                clust_key: "normalized_nident",
                description: "Number of identical matches normalized by maximum length",
                is_string: false,
                is_array: false,
            },
            FieldId::ApproxPIdent => OutputField {
                id: self,
                key: "approx_pident",
                clust_key: "approx_pident",
                description: "Approximate percentage of identical matches",
                is_string: false,
                is_array: false,
            },
            FieldId::CorrectedBitScore => OutputField {
                id: self,
                key: "corrected_bitscore",
                clust_key: "corrected_bitscore",
                description: "Bit score corrected for edge effects",
                is_string: false,
                is_array: false,
            },
            FieldId::SLineages => OutputField {
                id: self,
                key: "slineages",
                clust_key: "",
                description: "Unique Subject Lineage(s), separated by a '<>'",
                is_string: false,
                is_array: false,
            },
            _ => return None,
        })
    }

    pub fn hsp_values(self) -> HspValues {
        match self {
            FieldId::QStart => HspValues::QUERY_START,
            FieldId::QEnd => HspValues::QUERY_END,
            FieldId::SStart => HspValues::TARGET_START,
            FieldId::SEnd => HspValues::TARGET_END,
            FieldId::QSeq | FieldId::QQual | FieldId::QCovHsp => HspValues::QUERY_COORDS,
            FieldId::Length => HspValues::LENGTH,
            FieldId::PIdent | FieldId::NormalizedNident => HspValues::IDENT | HspValues::LENGTH,
            FieldId::NIdent => HspValues::IDENT,
            FieldId::Mismatch => HspValues::MISMATCHES,
            FieldId::Positive
            | FieldId::PPos
            | FieldId::SSeq
            | FieldId::BTop
            | FieldId::QSeqGapped
            | FieldId::SSeqGapped
            | FieldId::Cigar
            | FieldId::QSeqTranslated => HspValues::TRANSCRIPT,
            FieldId::GapOpen => HspValues::GAP_OPENINGS,
            FieldId::Gaps => HspValues::GAPS,
            FieldId::SCovHsp => HspValues::TARGET_COORDS,
            FieldId::ApproxPIdent => HspValues::COORDS,
            _ => HspValues::NONE,
        }
    }

    pub fn output_flags(self) -> OutputFlags {
        if self.taxonomy_rank().is_some() {
            return OutputFlags::IS_ARRAY | OutputFlags::NO_REALIGN;
        }
        match self {
            FieldId::QSeqId | FieldId::QTitle => OutputFlags::IS_STRING,
            FieldId::QSeq
            | FieldId::SSeq
            | FieldId::BTop
            | FieldId::FullSSeq
            | FieldId::QQual
            | FieldId::FullQQual
            | FieldId::FullQSeq
            | FieldId::QSeqGapped
            | FieldId::SSeqGapped
            | FieldId::QStrand
            | FieldId::Cigar
            | FieldId::FullQSeqMate
            | FieldId::QSeqTranslated => OutputFlags::IS_STRING | OutputFlags::NO_REALIGN,
            FieldId::SSeqId => OutputFlags::IS_STRING | OutputFlags::SSEQID,
            FieldId::SAllSeqId => {
                OutputFlags::ALL_SEQIDS | OutputFlags::IS_ARRAY | OutputFlags::SSEQID
            }
            FieldId::STaxIds
            | FieldId::SSciNames
            | FieldId::SSKingdoms
            | FieldId::SKingdoms
            | FieldId::SPhylums => OutputFlags::IS_ARRAY | OutputFlags::NO_REALIGN,
            FieldId::STitle => {
                OutputFlags::FULL_TITLES | OutputFlags::IS_STRING | OutputFlags::SSEQID
            }
            FieldId::SAllTitles => {
                OutputFlags::ALL_SEQIDS
                    | OutputFlags::FULL_TITLES
                    | OutputFlags::IS_ARRAY
                    | OutputFlags::SSEQID
            }
            FieldId::NormalizedBitscore => OutputFlags::SELF_ALN_SCORES | OutputFlags::NO_REALIGN,
            FieldId::SLineages | FieldId::Reserved1 | FieldId::Reserved2 => OutputFlags::NO_REALIGN,
            FieldId::QFrame => OutputFlags::NO_REALIGN,
            _ => OutputFlags::NONE,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Header {
    None,
    Simple,
    Verbose,
}

impl Header {
    pub fn parse(s: &str) -> Option<Self> {
        Self::parse_bytes(s.as_bytes())
    }
    pub fn parse_bytes(s: &[u8]) -> Option<Self> {
        match s {
            b"0" => Some(Self::None),
            b"simple" => Some(Self::Simple),
            b"verbose" => Some(Self::Verbose),
            _ => None,
        }
    }
}

/// Default BLAST tabular fields: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
pub const DEFAULT_TABULAR_FIELDS: &[FieldId] = &[
    FieldId::QSeqId,
    FieldId::SSeqId,
    FieldId::PIdent,
    FieldId::Length,
    FieldId::Mismatch,
    FieldId::GapOpen,
    FieldId::QStart,
    FieldId::QEnd,
    FieldId::SStart,
    FieldId::SEnd,
    FieldId::EValue,
    FieldId::BitScore,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Workflow {
    BlastP,
    Cluster,
    DeepClust,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TabularFormat {
    pub code: FormatCode,
    pub query_separator: char,
    pub fields: Vec<FieldId>,
    pub is_json: bool,
    pub hsp_values: HspValues,
    pub flags: OutputFlags,
    pub needs_taxon_id_lists: bool,
    pub needs_taxon_nodes: bool,
    pub needs_taxon_scientific_names: bool,
    pub needs_taxon_ranks: bool,
    pub needs_paired_end_info: bool,
    pub store_query_quality: bool,
}

impl TabularFormat {
    pub fn new(
        output_format: &[&str],
        json: bool,
        frame_shift: i32,
        query_translated: bool,
        score_matrix_name: &str,
    ) -> Result<Self, String> {
        let fields = output_format
            .iter()
            .map(|value| value.as_bytes())
            .collect::<Vec<_>>();
        Self::new_bytes(
            &fields,
            json,
            frame_shift,
            query_translated,
            score_matrix_name.as_bytes(),
        )
        .map_err(|error| error.to_string())
    }

    pub fn new_bytes(
        output_format: &[&[u8]],
        json: bool,
        frame_shift: i32,
        query_translated: bool,
        score_matrix_name: &[u8],
    ) -> std::io::Result<Self> {
        let mut format = Self {
            code: if json {
                FormatCode::JsonFlat
            } else {
                FormatCode::Tabular
            },
            query_separator: if json { ',' } else { '\0' },
            fields: Vec::new(),
            is_json: json,
            hsp_values: HspValues::NONE,
            flags: OutputFlags::NONE,
            needs_taxon_id_lists: false,
            needs_taxon_nodes: false,
            needs_taxon_scientific_names: false,
            needs_taxon_ranks: false,
            needs_paired_end_info: false,
            store_query_quality: false,
        };
        if output_format.len() <= 1 {
            format.fields = DEFAULT_TABULAR_FIELDS.to_vec();
            format.hsp_values = if frame_shift == 0 {
                HspValues::QUERY_COORDS
                    | HspValues::TARGET_COORDS
                    | HspValues::LENGTH
                    | HspValues::IDENT
                    | HspValues::MISMATCHES
                    | HspValues::GAP_OPENINGS
            } else {
                HspValues::TRANSCRIPT
            };
            format.flags |= OutputFlags::SSEQID;
            return Ok(format);
        }
        for field in &output_format[1..] {
            let id = FieldId::from_name_bytes(field)
                .ok_or_else(|| raw_output_error(b"Invalid output field: ", field, b""))?;
            if id.taxonomy_rank().is_some() {
                format.needs_taxon_id_lists = true;
                format.needs_taxon_nodes = true;
                format.needs_taxon_ranks = true;
                format.needs_taxon_scientific_names = true;
            }
            if id == FieldId::STaxIds {
                format.needs_taxon_id_lists = true;
            }
            if matches!(
                id,
                FieldId::SSciNames
                    | FieldId::SSKingdoms
                    | FieldId::SKingdoms
                    | FieldId::SPhylums
                    | FieldId::SLineages
            ) {
                format.needs_taxon_scientific_names = true;
                format.needs_taxon_id_lists = true;
            }
            if matches!(
                id,
                FieldId::SSKingdoms | FieldId::SKingdoms | FieldId::SPhylums
            ) {
                format.needs_taxon_nodes = true;
                format.needs_taxon_ranks = true;
            }
            if id == FieldId::SLineages {
                format.needs_taxon_nodes = true;
            }
            if id == FieldId::FullSSeq || id == FieldId::ApproxPIdent {
                format.flags |= OutputFlags::TARGET_SEQS;
            }
            if id == FieldId::QQual || id == FieldId::FullQQual {
                format.store_query_quality = true;
            }
            if id == FieldId::FullQSeqMate {
                format.needs_paired_end_info = true;
            }
            if id == FieldId::ApproxPIdent && score_matrix_name != b"BLOSUM62" {
                return Err(std::io::Error::other(
                    "Approximate identity is only supported for the BLOSUM62 scoring matrix.",
                ));
            }
            if matches!(id, FieldId::FullQSeqMate | FieldId::QSeqTranslated) && !query_translated {
                return Err(std::io::Error::other(
                    "Output field only supported for translated search.",
                ));
            }
            format.hsp_values = format.hsp_values | id.hsp_values();
            format.flags |= id.output_flags();
            format.fields.push(id);
        }
        Ok(format)
    }

    pub fn header_format(
        workflow: Workflow,
        output_header: Option<&[&str]>,
    ) -> Result<Header, String> {
        let bytes = output_header.map(|values| {
            values
                .iter()
                .map(|value| value.as_bytes())
                .collect::<Vec<_>>()
        });
        Self::header_format_bytes(workflow, bytes.as_deref()).map_err(|error| error.to_string())
    }
    pub fn header_format_bytes(
        workflow: Workflow,
        output_header: Option<&[&[u8]]>,
    ) -> std::io::Result<Header> {
        let cluster = matches!(workflow, Workflow::Cluster | Workflow::DeepClust);
        if workflow != Workflow::BlastP && !cluster {
            return Err(std::io::Error::other("header_format"));
        }
        let Some(output_header) = output_header else {
            return Ok(Header::None);
        };
        if output_header.is_empty() {
            return Ok(if cluster {
                Header::Simple
            } else {
                Header::Verbose
            });
        }
        if output_header.len() > 1 {
            let mut message = b"Invalid header format: ".to_vec();
            for (i, field) in output_header.iter().enumerate() {
                if i != 0 {
                    message.push(b' ');
                }
                message.extend_from_slice(field);
            }
            return Err(crate::util::io::RawDiagnosticError(message).into_io());
        }
        let h = Header::parse_bytes(output_header[0]).ok_or_else(|| {
            let mut message = b"Invalid value for string field: ".to_vec();
            message.extend_from_slice(output_header[0]);
            message.extend_from_slice(b". Permitted values: 0, simple, verbose");
            crate::util::io::RawDiagnosticError(message).into_io()
        })?;
        if h == Header::Verbose && cluster {
            return Err(std::io::Error::other(
                "Verbose header format is not supported for cluster workflow.",
            ));
        }
        Ok(h)
    }

    pub fn report_unaligned(&self, report_unaligned: i32) -> bool {
        report_unaligned != 0
            && (report_unaligned != -1 || self.flags.any(OutputFlags::DEFAULT_REPORT_UNALIGNED))
    }
}

pub fn parse_tabular_fields(fields: &[&str]) -> Result<Vec<FieldId>, String> {
    if fields.len() <= 1 {
        return Ok(DEFAULT_TABULAR_FIELDS.to_vec());
    }
    let mut out = Vec::with_capacity(fields.len() - 1);
    for field in &fields[1..] {
        match FieldId::from_name(field) {
            Some(id) => out.push(id),
            None => return Err(format!("Invalid output field: {}", field)),
        }
    }
    Ok(out)
}

/// Matches C++ `TabularFormat::output_header()`.
pub fn output_header(fields: &[FieldId], cluster: bool) -> Result<String, String> {
    let mut out = String::new();
    for (i, field) in fields.iter().enumerate() {
        let def = field
            .output_field()
            .ok_or_else(|| format!("Invalid output field: {:?}", field))?;
        let key = if cluster { def.clust_key } else { def.key };
        if cluster && key.is_empty() {
            return Err(format!(
                "Output field not supported for clustering: {}",
                def.key
            ));
        }
        if i > 0 {
            out.push('\t');
        }
        out.push_str(key);
    }
    out.push('\n');
    Ok(out)
}

/// Matches C++ `TabularFormat::print_header()`.
pub fn print_tabular_header(
    fields: &[FieldId],
    header: Header,
    is_json: bool,
    version: &str,
    invocation: &str,
) -> Result<String, String> {
    String::from_utf8(print_tabular_header_bytes(
        fields,
        header,
        is_json,
        version,
        invocation.as_bytes(),
    )?)
    .map_err(|error| error.to_string())
}

pub fn print_tabular_header_bytes(
    fields: &[FieldId],
    header: Header,
    is_json: bool,
    version: &str,
    invocation: &[u8],
) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    // JSON (-f 104) has no comment syntax: upstream writes the header lines
    // before '[', which makes the document invalid (UPSTREAM_BUGS.md DIAMOND-B117). The
    // header is a tabular feature, so JSON output skips it.
    let header = if is_json { Header::None } else { header };
    match header {
        Header::Verbose => {
            out.extend_from_slice(b"# DIAMOND v");
            out.extend_from_slice(version.as_bytes());
            out.extend_from_slice(b". http://github.com/bbuchfink/diamond\n");
            out.extend_from_slice(b"# Invocation: ");
            out.extend_from_slice(invocation);
            out.push(b'\n');
            out.extend_from_slice(b"# Fields: ");
            for (i, field) in fields.iter().enumerate() {
                let def = field
                    .output_field()
                    .ok_or_else(|| format!("Invalid output field: {:?}", field))?;
                if i > 0 {
                    out.extend_from_slice(b", ");
                }
                out.extend_from_slice(def.description.as_bytes());
            }
            out.push(b'\n');
        }
        Header::Simple => out.extend_from_slice(output_header(fields, false)?.as_bytes()),
        Header::None => {}
    }
    if is_json {
        out.push(b'[');
    }
    Ok(out)
}

/// Ordered JSON (-f 104) record stream state. Upstream writes the record
/// separator only when `hit_num != 0` (plus a ',' between some join tasks),
/// so its output is not valid JSON (see UPSTREAM_BUGS.md DIAMOND-B065). Every JSON record
/// is rendered with a leading ',' instead, and the single ordered writer that
/// follows the '[' header drops the comma of the first record it emits.
#[derive(Debug, Clone, Copy, Default)]
pub struct JsonFirstRecord {
    pending: bool,
}

impl JsonFirstRecord {
    pub fn new(is_json: bool) -> Self {
        Self { pending: is_json }
    }

    pub fn arm(&mut self) {
        self.pending = true;
    }

    /// Returns `bytes` with the first record's leading comma removed.
    pub fn strip<'a>(&mut self, bytes: &'a [u8]) -> &'a [u8] {
        if !self.pending || bytes.is_empty() {
            return bytes;
        }
        self.pending = false;
        match bytes.first() {
            Some(b',') => &bytes[1..],
            _ => bytes,
        }
    }

    pub fn write<W: Write + ?Sized>(&mut self, out: &mut W, bytes: &[u8]) -> io::Result<()> {
        let bytes = self.strip(bytes);
        out.write_all(bytes)
    }
}

/// Matches C++ `TabularFormat::print_footer()`.
pub fn print_tabular_footer(is_json: bool) -> &'static str {
    if is_json {
        "\n]"
    } else {
        ""
    }
}

/// Matches C++ `OutputFormat::print_title(id, full_titles, all_titles, separator)`.
pub fn print_title(
    id: &str,
    full_titles: bool,
    all_titles: bool,
    separator: &str,
    json_array: bool,
) -> String {
    print_title_escaped(id, full_titles, all_titles, separator, None, json_array)
}

/// Full Rust mapping of C++ `OutputFormat::print_title`, including its optional
/// caller-provided escape table.
pub fn print_title_escaped(
    id: &str,
    full_titles: bool,
    all_titles: bool,
    separator: &str,
    escape_sequences: Option<&EscapeSequences>,
    json_array: bool,
) -> String {
    try_print_title_escaped(id,full_titles,all_titles,separator,escape_sequences,json_array)
        .expect("String title escape output is not UTF-8; use print_title_escaped_bytes or try_print_title_escaped")
}

pub fn try_print_title_escaped(
    id: &str,
    full_titles: bool,
    all_titles: bool,
    separator: &str,
    escape_sequences: Option<&EscapeSequences>,
    json_array: bool,
) -> Result<String, std::string::FromUtf8Error> {
    String::from_utf8(print_title_escaped_bytes(
        id.as_bytes(),
        full_titles,
        all_titles,
        separator.as_bytes(),
        escape_sequences,
        json_array,
    ))
}

pub fn c_string_bytes(bytes: &[u8]) -> &[u8] {
    &bytes[..bytes
        .iter()
        .position(|&byte| byte == 0)
        .unwrap_or(bytes.len())]
}

pub fn print_title_bytes(
    id: &[u8],
    full_titles: bool,
    all_titles: bool,
    separator: &[u8],
    json_array: bool,
) -> Vec<u8> {
    print_title_escaped_bytes(id, full_titles, all_titles, separator, None, json_array)
}

pub fn print_title_escaped_bytes(
    id: &[u8],
    full_titles: bool,
    all_titles: bool,
    separator: &[u8],
    escape_sequences: Option<&EscapeSequences>,
    json_array: bool,
) -> Vec<u8> {
    print_title_with(id, full_titles, all_titles, separator, json_array, |value, output| {
        if let Some(escape) = escape_sequences {
            escape.escape_bytes_into(value, output);
        } else {
            output.extend_from_slice(value);
        }
    })
}

/// `print_title` for the JSON (-f 104) branch: every title (or seqid) is
/// escaped as a JSON string body (`json_escape_bytes_into`). Upstream writes
/// the bytes raw (see UPSTREAM_BUGS.md DIAMOND-B066, "JSON output ... string values are not
/// escaped"); titles without `"`, `\`, control characters or invalid UTF-8
/// give upstream's bytes.
pub fn print_title_json_bytes(
    id: &[u8],
    full_titles: bool,
    all_titles: bool,
    separator: &[u8],
    json_array: bool,
) -> Vec<u8> {
    print_title_with(
        id,
        full_titles,
        all_titles,
        separator,
        json_array,
        json_escape_bytes_into,
    )
}

fn print_title_with(
    id: &[u8],
    full_titles: bool,
    all_titles: bool,
    separator: &[u8],
    json_array: bool,
    mut escape: impl FnMut(&[u8], &mut Vec<u8>),
) -> Vec<u8> {
    // Source accepts const char* here. Stop NUL at this consumer, never in
    // canonical title storage.
    let mut rest = c_string_bytes(id);
    let mut output = Vec::new();
    let mut n = 0;
    loop {
        let (split, delimiter) = if let Some(i) = rest.iter().position(|&byte| byte == 1) {
            (i, 1)
        } else if let Some(i) = rest.windows(2).position(|bytes| bytes == b" >") {
            (i, 2)
        } else {
            (rest.len(), 0)
        };
        if n > 0 {
            output.extend_from_slice(c_string_bytes(separator));
        }
        if json_array {
            output.push(b'"');
        }
        let title = &rest[..split];
        let value = if full_titles {
            title
        } else {
            &title[..title
                .iter()
                .position(|byte| matches!(*byte, b' ' | 1 | 7 | 8 | 9 | 10 | 11 | 12 | 13))
                .unwrap_or(title.len())]
        };
        escape(value, &mut output);
        if json_array {
            output.push(b'"');
        }
        n += 1;
        if !all_titles || split == rest.len() {
            break;
        }
        rest = &rest[split + delimiter..];
        if rest.is_empty() {
            break;
        }
    }
    output
}

pub fn print_title_xml_bytes(
    id: &[u8],
    full_titles: bool,
    all_titles: bool,
    separator: &[u8],
    json_array: bool,
) -> Vec<u8> {
    print_title_escaped_bytes(
        id,
        full_titles,
        all_titles,
        separator,
        Some(&XML),
        json_array,
    )
}

/// Matches C++ `OutputFormat::print_title(id, full_titles, all_titles, separator)`.
pub fn print_title_xml(
    id: &str,
    full_titles: bool,
    all_titles: bool,
    separator: &str,
    json_array: bool,
) -> String {
    print_title_escaped(
        id,
        full_titles,
        all_titles,
        separator,
        Some(&XML),
        json_array,
    )
}

/// `staxids`. Tabular output joins the ids with `;`. JSON (-f 104) joins
/// them with `,` so the value is a numeric array: upstream's
/// `out.print(taxids, json ? ',' : ';')` (blast_tab_format.cpp:139) intends
/// that, but `TextBuffer::print(vector, separator)` (util/text_buffer.h:274)
/// ignores its separator and always writes `;`, which is invalid JSON
/// (UPSTREAM_BUGS.md DIAMOND-B067).
pub fn print_staxids(taxids: &[TaxId], json: bool) -> String {
    taxids
        .iter()
        .map(|taxid| taxid.to_string())
        .collect::<Vec<_>>()
        .join(if json { "," } else { ";" })
}

/// RFC 8259 string body: `"` and `\` are backslash-escaped, control
/// characters (U+0000..U+001F) are written as `\u00XX`, valid UTF-8 is copied
/// unchanged. A byte that is not part of valid UTF-8 (titles are raw bytes) is
/// written as `\u00XX`, i.e. read as Latin-1, so the document stays valid
/// UTF-8 and no byte is lost. Bytes that need none of this are copied, so
/// plain values are byte-identical to upstream's unescaped output.
pub fn json_escape_bytes_into(bytes: &[u8], out: &mut Vec<u8>) {
    fn hex_escape(byte: u8, out: &mut Vec<u8>) {
        const HEX: &[u8; 16] = b"0123456789abcdef";
        out.extend_from_slice(b"\\u00");
        out.push(HEX[(byte >> 4) as usize]);
        out.push(HEX[(byte & 15) as usize]);
    }
    fn escape_valid(bytes: &[u8], out: &mut Vec<u8>) {
        for &byte in bytes {
            match byte {
                b'"' => out.extend_from_slice(b"\\\""),
                b'\\' => out.extend_from_slice(b"\\\\"),
                0..=0x1f => hex_escape(byte, out),
                _ => out.push(byte),
            }
        }
    }
    if bytes
        .iter()
        .all(|&byte| (0x20..0x80).contains(&byte) && byte != b'"' && byte != b'\\')
    {
        out.extend_from_slice(bytes);
        return;
    }
    let mut rest = bytes;
    loop {
        match std::str::from_utf8(rest) {
            Ok(_) => {
                escape_valid(rest, out);
                return;
            }
            Err(error) => {
                let (valid, after) = rest.split_at(error.valid_up_to());
                escape_valid(valid, out);
                let bad = error.error_len().unwrap_or(after.len());
                for &byte in &after[..bad] {
                    hex_escape(byte, out);
                }
                rest = &after[bad..];
            }
        }
    }
}

pub fn json_escape_bytes(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    json_escape_bytes_into(bytes, &mut out);
    out
}

/// Body of a JSON array of taxon names: `"A","B"`, names escaped, nothing for
/// an empty list (so the field reads `[]`, as upstream's own `slineages`
/// writes for an unmapped target). Upstream's `print_taxon_names` writes
/// `"A"",B"` and a bare `N/A` (invalid JSON, UPSTREAM_BUGS.md DIAMOND-B067).
pub fn print_taxon_names_json_bytes<I>(taxids: I, tree: &TaxonomyTree) -> Vec<u8>
where
    I: IntoIterator<Item = TaxId>,
{
    let mut out = Vec::new();
    for (i, taxid) in taxids.into_iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        out.push(b'"');
        json_escape_bytes_into(&tree.taxon_scientific_name_bytes(taxid), &mut out);
        out.push(b'"');
    }
    out
}

pub fn print_taxon_names<I>(taxids: I, tree: &TaxonomyTree, json: bool) -> String
where
    I: IntoIterator<Item = TaxId>,
{
    String::from_utf8(print_taxon_names_bytes(taxids, tree, json))
        .expect("Raw taxonomy name is not UTF-8; use print_taxon_names_bytes")
}
pub fn print_taxon_names_bytes<I>(taxids: I, tree: &TaxonomyTree, json: bool) -> Vec<u8>
where
    I: IntoIterator<Item = TaxId>,
{
    if json {
        return print_taxon_names_json_bytes(taxids, tree);
    }
    let taxids = taxids.into_iter().collect::<Vec<_>>();
    if taxids.is_empty() {
        return b"N/A".to_vec();
    }
    let mut out = Vec::new();
    for (i, taxid) in taxids.iter().enumerate() {
        if i > 0 {
            out.push(b';');
        }
        out.extend_from_slice(&tree.taxon_scientific_name_bytes(*taxid));
    }
    out
}

pub fn lineage(taxid: TaxId, tree: &TaxonomyTree) -> Vec<TaxId> {
    let mut out = Vec::new();
    let mut i = taxid;
    loop {
        if i <= 0 {
            return Vec::new();
        }
        if i == 1 {
            break;
        }
        out.push(i);
        i = tree.parent(i);
        if out.len() >= crate::data::sequence_file::MAX_LINEAGE {
            panic!("Lineage too long for taxid {}", taxid);
        }
    }
    out
}

pub fn print_lineage(taxids: &[TaxId], tree: &TaxonomyTree, json: bool) -> String {
    String::from_utf8(print_lineage_bytes(taxids, tree, json))
        .expect("Raw taxonomy name is not UTF-8; use print_lineage_bytes")
}

pub fn print_lineage_bytes(taxids: &[TaxId], tree: &TaxonomyTree, json: bool) -> Vec<u8> {
    if taxids.is_empty() {
        return if json {
            b" []".to_vec()
        } else {
            b"N/A".to_vec()
        };
    }
    let mut lineages = std::collections::BTreeSet::new();
    for &taxid in taxids {
        let lineage = lineage(taxid, tree);
        if !lineage.is_empty() {
            lineages.insert(lineage);
        }
    }
    if lineages.is_empty() {
        return if json {
            b" []".to_vec()
        } else {
            b"N/A".to_vec()
        };
    }
    let mut out = Vec::new();
    if json {
        out.extend_from_slice(b" [\n");
    }
    for (lineage_idx, lin) in lineages.iter().enumerate() {
        if lineage_idx > 0 {
            if json {
                out.extend_from_slice(b",\n");
            } else {
                out.extend_from_slice(b"<>");
            }
        }
        if json {
            out.extend_from_slice(b"\t\t[");
        }
        for (i, taxid) in lin.iter().rev().enumerate() {
            if i > 0 {
                out.extend_from_slice(if json {
                    b", ".as_slice()
                } else {
                    b"; ".as_slice()
                });
            }
            if json {
                out.push(b'"');
                json_escape_bytes_into(&tree.taxon_scientific_name_bytes(*taxid), &mut out);
                out.push(b'"');
            } else {
                out.extend_from_slice(&tree.taxon_scientific_name_bytes(*taxid));
            }
        }
        if json {
            out.push(b']');
        }
    }
    if json {
        out.extend_from_slice(b"\n\t]");
    }
    out
}

pub fn print_rank_taxon_names(
    taxids: &[TaxId],
    tree: &TaxonomyTree,
    rank: &str,
    json: bool,
) -> String {
    String::from_utf8(print_rank_taxon_names_bytes(taxids, tree, rank, json))
        .expect("Raw taxonomy name is not UTF-8; use print_rank_taxon_names_bytes")
}
pub fn print_rank_taxon_names_bytes(
    taxids: &[TaxId],
    tree: &TaxonomyTree,
    rank: &str,
    json: bool,
) -> Vec<u8> {
    print_taxon_names_bytes(tree.rank_taxids(taxids, rank), tree, json)
}
pub fn print_dynamic_rank_names(
    taxids: &[TaxId],
    tree: &TaxonomyTree,
    rank: crate::data::taxonomy_nodes::Rank,
) -> String {
    String::from_utf8(print_dynamic_rank_names_bytes(taxids, tree, rank))
        .expect("Raw taxonomy name is not UTF-8; use print_dynamic_rank_names_bytes")
}
pub fn print_dynamic_rank_names_bytes(
    taxids: &[TaxId],
    tree: &TaxonomyTree,
    rank: crate::data::taxonomy_nodes::Rank,
) -> Vec<u8> {
    let ids = tree
        .rank_taxids(taxids, rank.name())
        .into_iter()
        .filter(|&id| id > 1);
    print_taxon_names_bytes(ids, tree, false)
}

/// JSON (-f 104) body of a dynamic rank field (`s<rank>`), see
/// `print_taxon_names_json_bytes`.
pub fn print_dynamic_rank_names_json_bytes(
    taxids: &[TaxId],
    tree: &TaxonomyTree,
    rank: crate::data::taxonomy_nodes::Rank,
) -> Vec<u8> {
    let ids = tree
        .rank_taxids(taxids, rank.name())
        .into_iter()
        .filter(|&id| id > 1);
    print_taxon_names_json_bytes(ids, tree)
}

pub fn print_qqual(qual: &str, range: crate::util::interval::Interval) -> String {
    if qual.is_empty() {
        return "*".to_string();
    }
    // Source forms unchecked pointers into the quality string. Clamp both
    // bounds for incomplete FASTQ quality instead of reading outside it.
    let begin = (range.begin.max(0) as usize).min(qual.len());
    let end = range.end.max(range.begin).min(qual.len() as i32) as usize;
    qual[begin..end].to_string()
}

pub fn print_full_qqual(qual: &str) -> &str {
    if qual.is_empty() {
        "*"
    } else {
        qual
    }
}

pub fn print_qqual_bytes(qual: &[u8], range: crate::util::interval::Interval) -> Vec<u8> {
    if c_string_bytes(qual).is_empty() {
        return b"*".to_vec();
    }
    let begin = (range.begin.max(0) as usize).min(qual.len());
    let end = (range.end.max(range.begin).max(0) as usize).min(qual.len());
    c_string_bytes(&qual[begin..end]).to_vec()
}
pub fn print_full_qqual_bytes(qual: &[u8]) -> &[u8] {
    let qual = c_string_bytes(qual);
    if qual.is_empty() {
        b"*"
    } else {
        qual
    }
}

pub fn print_full_qseq_mate(mate_seq: Option<&[crate::basic::value::Letter]>) -> String {
    let Some(mate_seq) = mate_seq else {
        return "*".to_string();
    };
    let mut out = String::new();
    for &letter in mate_seq {
        out.push(NUCLEOTIDE_ALPHABET[(letter & LETTER_MASK) as usize] as char);
    }
    out
}

pub fn write_tabular_context_row_bytes<W: Write, T: AsRef<[u8]>>(
    writer: &mut W,
    r: &HspContext<T>,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
) -> io::Result<()> {
    for (field_idx, field) in fields.iter().enumerate() {
        if field_idx > 0 {
            write!(writer, "\t")?;
        }
        if r.seed_only() {
            match field {
                FieldId::QSeqId
                | FieldId::QLen
                | FieldId::SSeqId
                | FieldId::SAllSeqId
                | FieldId::SLen
                | FieldId::QStart
                | FieldId::QEnd
                | FieldId::SStart
                | FieldId::SEnd
                | FieldId::Score
                | FieldId::QFrame
                | FieldId::STaxIds
                | FieldId::SSciNames
                | FieldId::SSKingdoms
                | FieldId::STitle
                | FieldId::SAllTitles
                | FieldId::QTitle
                | FieldId::FullSSeq
                | FieldId::QNum
                | FieldId::SNum
                | FieldId::FullQQual
                | FieldId::FullQSeq
                | FieldId::QStrand
                | FieldId::SKingdoms
                | FieldId::SPhylums
                | FieldId::FullQSeqMate
                | FieldId::HspNum => {}
                FieldId::SLineages => {}
                _ => continue,
            }
        }
        match field {
            FieldId::QSeqId | FieldId::QAcc | FieldId::QAccVer => writer.write_all(
                &print_title_bytes(r.query_title.as_ref(), false, false, b"", false),
            )?,
            FieldId::QLen => write!(writer, "{}", r.query_len)?,
            FieldId::SSeqId | FieldId::SAcc | FieldId::SAccVer => writer.write_all(
                &print_title_bytes(r.target_title.as_ref(), false, false, b"", false),
            )?,
            FieldId::SAllSeqId | FieldId::SAllacc => writer.write_all(&print_title_bytes(
                r.target_title.as_ref(),
                false,
                true,
                b";",
                false,
            ))?,
            FieldId::SLen => write!(writer, "{}", r.subject_len)?,
            FieldId::QStart => write!(writer, "{}", r.oriented_query_range().begin + 1)?,
            FieldId::QEnd => write!(writer, "{}", r.oriented_query_range().end + 1)?,
            FieldId::SStart => write!(writer, "{}", r.subject_source_range().begin + 1)?,
            FieldId::SEnd => write!(writer, "{}", r.subject_source_range().end)?,
            FieldId::QSeq => {
                let range = r.query_source_range();
                let q = if query_translated {
                    r.query_source.as_deref().ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "Original query source is required for translated sequence output",
                        )
                    })?
                } else {
                    r.query_source
                        .as_deref()
                        .unwrap_or_else(|| r.query_index(r.hsp.frame))
                };
                let begin = range.begin.max(0) as usize;
                let end = range.end.max(range.begin).min(q.len() as i32) as usize;
                let letters = q.get(begin..end).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "query range out of bounds")
                })?;
                for &letter in letters {
                    write!(
                        writer,
                        "{}",
                        (if query_translated {
                            &crate::basic::value::NUCLEOTIDE_ALPHABET[..]
                        } else {
                            r.alphabet()
                        })[(letter & LETTER_MASK) as usize] as char
                    )?;
                }
            }
            FieldId::SSeq => {
                let mut it = r.begin();
                while it.good() {
                    // Frameshift ops consume no subject letter. Upstream also
                    // printed one there (the query letter at that position, or
                    // the byte past the frame), see UPSTREAM_BUGS.md DIAMOND-B081.
                    if !matches!(
                        it.op(),
                        EditOperation::Insertion
                            | EditOperation::FrameshiftForward
                            | EditOperation::FrameshiftReverse
                    ) {
                        write!(
                            writer,
                            "{}",
                            r.alphabet()[(it.try_subject()? & LETTER_MASK) as usize] as char
                        )?;
                    }
                    it.advance();
                }
            }
            FieldId::EValue => write!(writer, "{}", format_evalue(r.evalue()))?,
            FieldId::BitScore => write!(writer, "{}", format_double(r.bit_score()))?,
            FieldId::Score => write!(writer, "{}", r.score())?,
            FieldId::Length => write!(writer, "{}", r.length())?,
            FieldId::PIdent => write!(writer, "{}", format_double(r.id_percent()))?,
            FieldId::NIdent => write!(writer, "{}", r.identities())?,
            FieldId::Mismatch => write!(writer, "{}", r.mismatches())?,
            FieldId::Positive => write!(writer, "{}", r.positives())?,
            FieldId::GapOpen => write!(writer, "{}", r.gap_openings())?,
            FieldId::Gaps => write!(writer, "{}", r.gaps())?,
            FieldId::PPos => write!(
                writer,
                "{}",
                format_double(r.positives() as f64 * 100.0 / r.length() as f64)
            )?,
            FieldId::QFrame | FieldId::QFrameField => {
                write!(writer, "{}", r.blast_query_frame(query_translated))?
            }
            FieldId::BTop => {
                let mut n_matches = 0u32;
                let mut it = r.begin();
                while it.good() {
                    match it.op() {
                        EditOperation::Match => n_matches += 1,
                        EditOperation::Substitution
                        | EditOperation::FrameshiftForward
                        | EditOperation::FrameshiftReverse => {
                            if n_matches > 0 {
                                write!(writer, "{}", n_matches)?;
                                n_matches = 0;
                            }
                            write!(writer, "{}{}", it.try_query_char()?, it.try_subject_char()?)?;
                        }
                        EditOperation::Insertion => {
                            if n_matches > 0 {
                                write!(writer, "{}", n_matches)?;
                                n_matches = 0;
                            }
                            write!(writer, "{}-", it.try_query_char()?)?;
                        }
                        EditOperation::Deletion => {
                            if n_matches > 0 {
                                write!(writer, "{}", n_matches)?;
                                n_matches = 0;
                            }
                            write!(writer, "-{}", it.try_subject_char()?)?;
                        }
                    }
                    it.advance();
                }
                if n_matches > 0 {
                    write!(writer, "{}", n_matches)?;
                }
            }
            FieldId::STitle | FieldId::Stitle0 => writer.write_all(&print_title_bytes(
                r.target_title.as_ref(),
                true,
                false,
                b"<>",
                false,
            ))?,
            FieldId::SAllTitles => writer.write_all(&print_title_bytes(
                r.target_title.as_ref(),
                true,
                true,
                b"<>",
                false,
            ))?,
            FieldId::QCovHsp | FieldId::QCovS => write!(writer, "{}", format_double(r.qcovhsp()))?,
            FieldId::QTitle => writer.write_all(c_string_bytes(r.query_title.as_ref()))?,
            FieldId::FullSSeq => {
                for &letter in &r.subject_seq {
                    write!(
                        writer,
                        "{}",
                        r.alphabet()[(letter & LETTER_MASK) as usize] as char
                    )?;
                }
            }
            // `OId` is uint64_t upstream while the configured offsets are
            // int64_t. C++ therefore converts the offset to uint64_t and the
            // addition is modulo 2^64, including for negative offsets.
            FieldId::QNum => write!(writer, "{}", r.query_oid.wrapping_add(qnum_offset))?,
            FieldId::SNum => write!(writer, "{}", r.subject_oid.wrapping_add(snum_offset))?,
            FieldId::SCovHsp => write!(writer, "{}", format_double(r.scovhsp()))?,
            FieldId::FullQSeq => {
                let source = if query_translated {
                    r.query_source.as_deref().ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "Original query source is required for translated sequence output",
                        )
                    })?
                } else {
                    r.query_source
                        .as_deref()
                        .unwrap_or_else(|| r.query_index(r.hsp.frame))
                };
                for &letter in source {
                    write!(
                        writer,
                        "{}",
                        (if query_translated {
                            &crate::basic::value::NUCLEOTIDE_ALPHABET[..]
                        } else {
                            r.alphabet()
                        })[(letter & LETTER_MASK) as usize] as char
                    )?;
                }
            }
            FieldId::QSeqGapped => {
                let mut it = r.begin();
                while it.good() {
                    write!(writer, "{}", it.try_query_char()?)?;
                    it.advance();
                }
            }
            FieldId::SSeqGapped => {
                let mut it = r.begin();
                while it.good() {
                    write!(writer, "{}", it.try_subject_char()?)?;
                    it.advance();
                }
            }
            FieldId::QStrand => {
                if query_translated {
                    write!(
                        writer,
                        "{}",
                        if r.blast_query_frame(true) > 0 {
                            '+'
                        } else {
                            '-'
                        }
                    )?;
                } else {
                    write!(writer, "+")?;
                }
            }
            FieldId::Cigar => write!(writer, "{}", crate::output::sam::print_cigar(r))?,
            FieldId::QSeqTranslated => {
                // Upstream decides from `config.frame_shift`, which `view`
                // never sets (`-F` is refused there), so a frameshift DAA
                // printed the single-frame range (wrong letters, read past
                // the frame). Walk the transcript whenever it holds a
                // frameshift op; without one, the walk equals the range.
                // See UPSTREAM_BUGS.md DIAMOND-B128.
                let has_frameshift = frame_shift || {
                    let mut it = r.begin();
                    let mut found = false;
                    while it.good() {
                        if matches!(
                            it.op(),
                            EditOperation::FrameshiftForward | EditOperation::FrameshiftReverse
                        ) {
                            found = true;
                            break;
                        }
                        it.advance();
                    }
                    found
                };
                if has_frameshift {
                    let mut it = r.begin();
                    while it.good() {
                        if it.op() != EditOperation::Deletion
                            && it.op() != EditOperation::FrameshiftForward
                            && it.op() != EditOperation::FrameshiftReverse
                        {
                            write!(
                                writer,
                                "{}",
                                r.alphabet()[(it.try_query()? & LETTER_MASK) as usize] as char
                            )?;
                        }
                        it.advance();
                    }
                } else {
                    let range = r.query_range();
                    let q = r.query_index(r.hsp.frame);
                    let valid = usize::try_from(range.begin).ok()
                        .zip(usize::try_from(range.end).ok())
                        .and_then(|(begin,end)| q.get(begin..end))
                        .ok_or_else(|| io::Error::other("Source query-character output dereferences an empty or out-of-range translated sequence context."))?;
                    for &letter in valid {
                        write!(
                            writer,
                            "{}",
                            r.alphabet()[(letter & LETTER_MASK) as usize] as char
                        )?;
                    }
                }
            }
            FieldId::ApproxPIdent => write!(writer, "{}", format_double(r.approx_id()))?,
            // C++ `info.out << r.corrected_bit_score()` (`blast_tab_format.cpp:599`)
            // routes the double through `format_double` (1-decimal under 100,
            // floor at/above 100). Writing the raw f64 diverges for any value ≥ 100.
            FieldId::CorrectedBitScore => {
                write!(writer, "{}", format_double(r.corrected_bit_score()))?
            }
            FieldId::HspNum => write!(writer, "{}", r.hsp_num)?,
            // C++ `info.out.print_d(...)` (`blast_tab_format.cpp:614,618`) uses
            // `snprintf("%lf", x)` — 6-decimal fixed. Rust's default `{}`
            // produces shortest-round-trip and diverges.
            FieldId::NormalizedBitscore => {
                // std::max keeps its first operand when the comparison is
                // false, including NaNs and signed-zero ties.
                let maximum = if r.query_self_aln_score < r.target_self_aln_score {
                    r.target_self_aln_score
                } else {
                    r.query_self_aln_score
                };
                write!(writer, "{}", format_fixed_float(r.bit_score() / maximum))?;
            }
            FieldId::NormalizedNident => write!(
                writer,
                "{}",
                format_fixed_float(
                    r.identities() as f64
                        / (r.query_index(r.hsp.frame).len() as i32).max(r.subject_len) as f64
                )
            )?,
            FieldId::STaxIds
            | FieldId::SSciNames
            | FieldId::SSKingdoms
            | FieldId::SKingdoms
            | FieldId::SPhylums
            | FieldId::SLineages
            | FieldId::QGi
            | FieldId::SGi
            | FieldId::SStrand
            | FieldId::QQual
            | FieldId::FullQQual
            | FieldId::FullQSeqMate
            | FieldId::NegEValue
            | FieldId::Reserved1
            | FieldId::Reserved2
            | FieldId::Count
            | FieldId::SCellularRoot
            | FieldId::SAcellularRoot
            | FieldId::SDomain
            | FieldId::SRealm
            | FieldId::SKingdom
            | FieldId::SSubkingdom
            | FieldId::SSuperphylum
            | FieldId::SPhylum
            | FieldId::SSubphylum
            | FieldId::SSuperclass
            | FieldId::SClassRank
            | FieldId::SSubclass
            | FieldId::SInfraclass
            | FieldId::SCohort
            | FieldId::SSubcohort
            | FieldId::SSuperorder
            | FieldId::SOrder
            | FieldId::SSuborder
            | FieldId::SInfraorder
            | FieldId::SParvorder
            | FieldId::SSuperfamily
            | FieldId::SFamily
            | FieldId::SSubfamily
            | FieldId::STribe
            | FieldId::SSubtribe
            | FieldId::SGenus
            | FieldId::SSubgenus
            | FieldId::SSection
            | FieldId::SSubsection
            | FieldId::SSeries
            | FieldId::SSpeciesGroup
            | FieldId::SSpeciesSubgroup
            | FieldId::SSpecies
            | FieldId::SSubspecies
            | FieldId::SVarietas
            | FieldId::SForma
            | FieldId::SStrain
            | FieldId::SBiotype
            | FieldId::SClade
            | FieldId::SFormaSpecialis
            | FieldId::SGenotype
            | FieldId::SIsolate
            | FieldId::SMorph
            | FieldId::SPathogroup
            | FieldId::SSerogroup
            | FieldId::SSerotype
            | FieldId::SSubvariety => write!(writer, "N/A")?,
        }
    }
    writeln!(writer)?;
    Ok(())
}

pub fn write_tabular_context_row_json_bytes<W: Write, T: AsRef<[u8]>>(
    writer: &mut W,
    r: &HspContext<T>,
    leading_comma: bool,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    subject_taxids: &[TaxId],
    tree: Option<&TaxonomyTree>,
    query_qual: &[u8],
    mate_seq: Option<&[crate::basic::value::Letter]>,
) -> io::Result<()> {
    if leading_comma {
        write!(writer, ",")?;
    }
    writeln!(writer, "\n\t{{")?;
    for (field_idx, field) in fields.iter().enumerate() {
        let output_field = field
            .output_field()
            .expect("tabular output field definition");
        let is_string = output_field.is_string;
        let is_array = output_field.is_array;
        write!(writer, "\t\"{}\":", output_field.key)?;
        if is_string {
            write!(writer, "\"")?;
        }
        if is_array {
            write!(writer, "[")?;
        }

        let seed_only_available = matches!(
            field,
            FieldId::QSeqId
                | FieldId::QLen
                | FieldId::SSeqId
                | FieldId::SAllSeqId
                | FieldId::SLen
                | FieldId::QStart
                | FieldId::QEnd
                | FieldId::SStart
                | FieldId::SEnd
                | FieldId::Score
                | FieldId::QFrame
                | FieldId::STaxIds
                | FieldId::SSciNames
                | FieldId::SSKingdoms
                | FieldId::STitle
                | FieldId::SAllTitles
                | FieldId::QTitle
                | FieldId::FullSSeq
                | FieldId::QNum
                | FieldId::SNum
                | FieldId::FullQQual
                | FieldId::FullQSeq
                | FieldId::QStrand
                | FieldId::SKingdoms
                | FieldId::SPhylums
                | FieldId::FullQSeqMate
                | FieldId::HspNum
                | FieldId::SLineages
        );
        // String values are rendered into `cell` and JSON-escaped when the
        // closing quote is written; array and lineage bodies escape their
        // own elements.
        let mut cell = Vec::new();
        if r.seed_only() && !seed_only_available {
            if !is_string && !is_array {
                // Not an upstream path (no seed-only records there); `null`
                // keeps the record valid JSON where tabular prints N/A.
                write!(writer, "null")?;
            }
        } else {
            match field {
                field if field.taxonomy_rank().is_some() => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_dynamic_rank_names_json_bytes(
                            subject_taxids,
                            tree,
                            field.taxonomy_rank().unwrap(),
                        ))?;
                    }
                }
                FieldId::SAllSeqId | FieldId::SAllacc => writer.write_all(&print_title_json_bytes(
                    r.target_title.as_ref(),
                    false,
                    true,
                    b",",
                    true,
                ))?,
                FieldId::STitle | FieldId::Stitle0 => cell = print_title_bytes(
                    r.target_title.as_ref(),
                    true,
                    false,
                    b",",
                    false,
                ),
                FieldId::SAllTitles => writer.write_all(&print_title_json_bytes(
                    r.target_title.as_ref(),
                    true,
                    true,
                    b",",
                    true,
                ))?,
                FieldId::STaxIds => write!(writer, "{}", print_staxids(subject_taxids, true))?,
                FieldId::SSciNames => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_taxon_names_json_bytes(
                            subject_taxids.iter().copied(),
                            tree,
                        ))?;
                    }
                }
                FieldId::SSKingdoms => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_rank_taxon_names_bytes(
                            subject_taxids,
                            tree,
                            "superkingdom",
                            true,
                        ))?;
                    }
                }
                FieldId::SKingdoms => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_rank_taxon_names_bytes(
                            subject_taxids,
                            tree,
                            "kingdom",
                            true,
                        ))?;
                    }
                }
                FieldId::SPhylums => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_rank_taxon_names_bytes(
                            subject_taxids,
                            tree,
                            "phylum",
                            true,
                        ))?;
                    }
                }
                FieldId::SLineages => {
                    if let Some(tree) = tree {
                        writer.write_all(&print_lineage_bytes(subject_taxids, tree, true))?;
                    }
                }
                FieldId::QQual => cell = print_qqual_bytes(query_qual, *r.query_source_range()),
                FieldId::FullQQual => cell = print_full_qqual_bytes(query_qual).to_vec(),
                FieldId::FullQSeqMate => cell = print_full_qseq_mate(mate_seq).into_bytes(),
                _ => {
                    write_tabular_context_row_bytes(
                        &mut cell,
                        r,
                        std::slice::from_ref(field),
                        query_translated,
                        frame_shift,
                        qnum_offset,
                        snum_offset,
                    )?;

                    if cell.last() == Some(&b'\n') {
                        cell.pop();
                    }
                }
            }
        }

        if is_string {
            writer.write_all(&json_escape_bytes(&cell))?;
            write!(writer, "\"")?;
        } else if matches!(cell.as_slice(), b"inf" | b"-inf" | b"nan" | b"-nan") {
            // JSON has no non-finite numbers; upstream writes the raw `inf`
            // (e.g. normalized_bitscore of every DAA record, which stores no
            // self scores). Tabular output keeps `inf`.
            writer.write_all(b"null")?;
        } else {
            writer.write_all(&cell)?;
        }
        if is_array {
            write!(writer, "]")?;
        }
        if field_idx < fields.len() - 1 {
            writeln!(writer, ",")?;
        } else {
            writeln!(writer)?;
        }
    }
    write!(writer, "\t}}")?;
    Ok(())
}

pub fn write_tabular_context_row_with_taxonomy_bytes<W: Write, T: AsRef<[u8]>>(
    writer: &mut W,
    r: &HspContext<T>,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    subject_taxids: &[TaxId],
    tree: &TaxonomyTree,
    json: bool,
) -> io::Result<()> {
    for (field_idx, field) in fields.iter().enumerate() {
        if field_idx > 0 {
            write!(writer, "\t")?;
        }
        match field {
            field if field.taxonomy_rank().is_some() => {
                writer.write_all(&print_dynamic_rank_names_bytes(
                    subject_taxids,
                    tree,
                    field.taxonomy_rank().unwrap(),
                ))?
            }
            FieldId::STaxIds => write!(writer, "{}", print_staxids(subject_taxids, json))?,
            FieldId::SSciNames => writer.write_all(&print_taxon_names_bytes(
                subject_taxids.iter().copied(),
                tree,
                json,
            ))?,
            FieldId::SSKingdoms => writer.write_all(&print_rank_taxon_names_bytes(
                subject_taxids,
                tree,
                "superkingdom",
                json,
            ))?,
            FieldId::SKingdoms => writer.write_all(&print_rank_taxon_names_bytes(
                subject_taxids,
                tree,
                "kingdom",
                false,
            ))?,
            FieldId::SPhylums => writer.write_all(&print_rank_taxon_names_bytes(
                subject_taxids,
                tree,
                "phylum",
                false,
            ))?,
            FieldId::SLineages => {
                writer.write_all(&print_lineage_bytes(subject_taxids, tree, json))?
            }
            _ => {
                let mut cell = Vec::new();
                write_tabular_context_row_bytes(
                    &mut cell,
                    r,
                    std::slice::from_ref(field),
                    query_translated,
                    frame_shift,
                    qnum_offset,
                    snum_offset,
                )?;

                if cell.last() == Some(&b'\n') {
                    cell.pop();
                }
                writer.write_all(&cell)?;
            }
        }
    }
    writeln!(writer)?;
    Ok(())
}

pub fn write_tabular_context_row_with_query_info_bytes<W: Write, T: AsRef<[u8]>>(
    writer: &mut W,
    r: &HspContext<T>,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    query_qual: &[u8],
    mate_seq: Option<&[crate::basic::value::Letter]>,
) -> io::Result<()> {
    for (field_idx, field) in fields.iter().enumerate() {
        if field_idx > 0 {
            write!(writer, "\t")?;
        }
        match field {
            FieldId::QQual => {
                writer.write_all(&print_qqual_bytes(query_qual, *r.query_source_range()))?
            }
            FieldId::FullQQual => writer.write_all(&print_full_qqual_bytes(query_qual))?,
            FieldId::FullQSeqMate => write!(writer, "{}", print_full_qseq_mate(mate_seq))?,
            _ => {
                let mut cell = Vec::new();
                write_tabular_context_row_bytes(
                    &mut cell,
                    r,
                    std::slice::from_ref(field),
                    query_translated,
                    frame_shift,
                    qnum_offset,
                    snum_offset,
                )?;

                if cell.last() == Some(&b'\n') {
                    cell.pop();
                }
                writer.write_all(&cell)?;
            }
        }
    }
    writeln!(writer)?;
    Ok(())
}

pub fn write_tabular_query_intro_bytes<W: Write>(
    writer: &mut W,
    query_title: &[u8],
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    fields: &[FieldId],
    report_unaligned: bool,
) -> io::Result<()> {
    write_tabular_query_intro_for_type_bytes(
        writer,
        query_title,
        query_len,
        query_seq,
        fields,
        report_unaligned,
        false,
    )
}

pub fn write_tabular_query_intro_for_type_bytes<W: Write>(
    writer: &mut W,
    query_title: &[u8],
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    fields: &[FieldId],
    report_unaligned: bool,
    query_translated: bool,
) -> io::Result<()> {
    if !report_unaligned {
        return Ok(());
    }
    for (field_idx, field) in fields.iter().enumerate() {
        if field_idx > 0 {
            write!(writer, "\t")?;
        }
        match field {
            field if field.taxonomy_rank().is_some() => write!(writer, "*")?,
            // Upstream gives these four fields no `query_intro` callback, so
            // its unaligned record throws "Invalid output field" (an
            // upstream bug, UPSTREAM_BUGS.md DIAMOND-B140, R19-RV-1); print the `-1` of the
            // other numeric fields instead.
            FieldId::HspNum
            | FieldId::NormalizedBitscore
            | FieldId::NormalizedNident
            | FieldId::CorrectedBitScore => write!(writer, "-1")?,
            FieldId::Reserved1 | FieldId::Reserved2 => {
                let key = field
                    .output_field()
                    .map_or("reserved", |definition| definition.key);
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("Invalid output field: {key}"),
                ));
            }
            FieldId::QSeqId | FieldId::QAcc | FieldId::QAccVer => {
                writer.write_all(&print_title_bytes(query_title, false, false, b"", false))?
            }
            FieldId::QLen => write!(writer, "{}", query_len)?,
            FieldId::QFrame | FieldId::QFrameField => write!(writer, "0")?,
            FieldId::QTitle => writer.write_all(c_string_bytes(query_title))?,
            FieldId::FullQSeq => {
                for &letter in query_seq {
                    write!(
                        writer,
                        "{}",
                        (if query_translated {
                            &crate::basic::value::NUCLEOTIDE_ALPHABET[..]
                        } else {
                            &AMINO_ACID_ALPHABET[..]
                        })[(letter & LETTER_MASK) as usize] as char
                    )?;
                }
            }
            FieldId::SSeqId
            | FieldId::SAllSeqId
            | FieldId::QSeq
            | FieldId::SSeq
            | FieldId::BTop
            | FieldId::STaxIds
            | FieldId::SSciNames
            | FieldId::SSKingdoms
            | FieldId::STitle
            | FieldId::SAllTitles
            | FieldId::FullSSeq
            | FieldId::QQual
            | FieldId::FullQQual
            | FieldId::QSeqGapped
            | FieldId::SSeqGapped
            | FieldId::QStrand
            | FieldId::Cigar
            | FieldId::SKingdoms
            | FieldId::SPhylums
            | FieldId::FullQSeqMate
            | FieldId::QSeqTranslated
            | FieldId::SLineages => write!(writer, "*")?,
            _ => write!(writer, "-1")?,
        }
    }
    writeln!(writer)?;
    Ok(())
}

pub fn write_tabular_query_intro_with_quality_bytes<W: Write>(
    writer: &mut W,
    query_title: &[u8],
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    query_qual: &[u8],
    fields: &[FieldId],
    report_unaligned: bool,
) -> io::Result<()> {
    write_tabular_query_intro_with_quality_for_type_bytes(
        writer,
        query_title,
        query_len,
        query_seq,
        query_qual,
        fields,
        report_unaligned,
        false,
    )
}

pub fn write_tabular_query_intro_with_quality_for_type_bytes<W: Write>(
    writer: &mut W,
    query_title: &[u8],
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    query_qual: &[u8],
    fields: &[FieldId],
    report_unaligned: bool,
    query_translated: bool,
) -> io::Result<()> {
    if !report_unaligned {
        return Ok(());
    }
    for (field_idx, field) in fields.iter().enumerate() {
        if field_idx > 0 {
            write!(writer, "\t")?;
        }
        match field {
            FieldId::FullQQual => writer.write_all(&print_full_qqual_bytes(query_qual))?,
            _ => {
                let mut cell = Vec::new();
                write_tabular_query_intro_for_type_bytes(
                    &mut cell,
                    query_title,
                    query_len,
                    query_seq,
                    std::slice::from_ref(field),
                    true,
                    query_translated,
                )?;

                if cell.last() == Some(&b'\n') {
                    cell.pop();
                }
                writer.write_all(&cell)?;
            }
        }
    }
    writeln!(writer)?;
    Ok(())
}

/// High-Scoring Pair (HSP) — a single alignment result.
#[derive(Debug, Clone)]
pub struct Hsp {
    pub score: i32,
    pub evalue: f64,
    pub bit_score: f64,
    pub query_range: (i32, i32),
    pub subject_range: (i32, i32),
    pub query_source_range: (i32, i32),
    pub subject_source_range: (i32, i32),
    pub frame: i32,
    pub length: i32,
    pub identities: i32,
    pub mismatches: i32,
    pub positives: i32,
    pub gap_openings: i32,
    pub gaps: i32,
}

impl Hsp {
    /// Percent identity.
    pub fn pident(&self) -> f64 {
        if self.length == 0 {
            0.0
        } else {
            100.0 * self.identities as f64 / self.length as f64
        }
    }

    /// Percent positive.
    pub fn ppos(&self) -> f64 {
        if self.length == 0 {
            0.0
        } else {
            100.0 * self.positives as f64 / self.length as f64
        }
    }
}

/// Write a tab-separated row for a BLAST-6 output format.
pub fn write_tabular_row<W: Write>(
    writer: &mut W,
    query_id: &str,
    subject_id: &str,
    hsp: &Hsp,
    fields: &[FieldId],
    query_len: i32,
    subject_len: i32,
) -> std::io::Result<()> {
    write_tabular_row_with_query_info(
        writer,
        query_id,
        subject_id,
        hsp,
        fields,
        query_len,
        subject_len,
        None,
        &[],
        None,
    )
}

/// Write the compact native search row with source-query information that is
/// not part of the HSP. Translated paired-end search uses this for the mate
/// sequence, just as upstream obtains it from the adjacent source sequence in
/// `Block::seq_info`.
#[allow(clippy::too_many_arguments)]
pub fn write_tabular_row_with_query_info<W: Write>(
    writer: &mut W,
    query_id: &str,
    subject_id: &str,
    hsp: &Hsp,
    fields: &[FieldId],
    query_len: i32,
    subject_len: i32,
    mate_sequence: Option<&[crate::basic::value::Letter]>,
    subject_taxids: &[TaxId],
    taxonomy: Option<&TaxonomyTree>,
) -> std::io::Result<()> {
    for (i, field) in fields.iter().enumerate() {
        if i > 0 {
            write!(writer, "\t")?;
        }
        match field {
            FieldId::QSeqId | FieldId::QAcc | FieldId::QAccVer => {
                write!(writer, "{}", print_title(query_id, false, false, "", false))?
            }
            FieldId::SSeqId | FieldId::SAcc | FieldId::SAccVer => write!(
                writer,
                "{}",
                print_title(subject_id, false, false, "", false)
            )?,
            FieldId::PIdent => write!(writer, "{}", format_double(hsp.pident()))?,
            FieldId::Length => write!(writer, "{}", hsp.length)?,
            FieldId::Mismatch => write!(writer, "{}", hsp.mismatches)?,
            FieldId::GapOpen => write!(writer, "{}", hsp.gap_openings)?,
            FieldId::QStart => write!(writer, "{}", hsp.query_source_range.0 + 1)?,
            FieldId::QEnd => write!(writer, "{}", hsp.query_source_range.1)?,
            FieldId::SStart => write!(writer, "{}", hsp.subject_source_range.0 + 1)?,
            FieldId::SEnd => write!(writer, "{}", hsp.subject_source_range.1)?,
            FieldId::EValue => write!(writer, "{}", format_evalue(hsp.evalue))?,
            FieldId::BitScore => write!(writer, "{}", format_double(hsp.bit_score))?,
            FieldId::Score => write!(writer, "{}", hsp.score)?,
            FieldId::NIdent => write!(writer, "{}", hsp.identities)?,
            FieldId::Positive => write!(writer, "{}", hsp.positives)?,
            FieldId::Gaps => write!(writer, "{}", hsp.gaps)?,
            FieldId::PPos => write!(writer, "{}", format_double(hsp.ppos()))?,
            FieldId::QLen => write!(writer, "{}", query_len)?,
            FieldId::SLen => write!(writer, "{}", subject_len)?,
            FieldId::QFrame => write!(writer, "{}", hsp.frame)?,
            FieldId::QCovHsp => {
                let cov = if query_len > 0 {
                    100.0 * (hsp.query_range.1 - hsp.query_range.0) as f64 / query_len as f64
                } else {
                    0.0
                };
                write!(writer, "{}", format_double(cov))?;
            }
            FieldId::SCovHsp => {
                let cov = if subject_len > 0 {
                    100.0 * (hsp.subject_range.1 - hsp.subject_range.0) as f64 / subject_len as f64
                } else {
                    0.0
                };
                write!(writer, "{}", format_double(cov))?;
            }
            FieldId::FullQSeqMate => write!(writer, "{}", print_full_qseq_mate(mate_sequence))?,
            FieldId::STaxIds => write!(writer, "{}", print_staxids(subject_taxids, false))?,
            FieldId::SSciNames => {
                if let Some(tree) = taxonomy {
                    writer.write_all(&print_taxon_names_bytes(
                        subject_taxids.iter().copied(),
                        tree,
                        false,
                    ))?;
                } else {
                    write!(writer, "N/A")?;
                }
            }
            FieldId::SSKingdoms => {
                if let Some(tree) = taxonomy {
                    writer.write_all(&print_rank_taxon_names_bytes(
                        subject_taxids,
                        tree,
                        "superkingdom",
                        false,
                    ))?;
                } else {
                    write!(writer, "N/A")?;
                }
            }
            FieldId::SKingdoms => {
                if let Some(tree) = taxonomy {
                    writer.write_all(&print_rank_taxon_names_bytes(
                        subject_taxids,
                        tree,
                        "kingdom",
                        false,
                    ))?;
                } else {
                    write!(writer, "N/A")?;
                }
            }
            FieldId::SPhylums => {
                if let Some(tree) = taxonomy {
                    writer.write_all(&print_rank_taxon_names_bytes(
                        subject_taxids,
                        tree,
                        "phylum",
                        false,
                    ))?;
                } else {
                    write!(writer, "N/A")?;
                }
            }
            FieldId::SLineages => {
                if let Some(tree) = taxonomy {
                    writer.write_all(&print_lineage_bytes(subject_taxids, tree, false))?;
                } else {
                    write!(writer, "N/A")?;
                }
            }
            _ => write!(writer, "N/A")?,
        }
    }
    writeln!(writer)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn raw_output_selector_preserves_invalid_format_bytes() {
        let error = super::get_output_format_bytes(
            &[b"bad_\xff"],
            std::path::Path::new(""),
            super::OutputCommand::BlastP,
            false,
            0,
            false,
            b"BLOSUM62",
        )
        .unwrap_err();
        assert_eq!(crate::util::io::RawDiagnosticError::find(&error),Some(b"Invalid output format: bad_\xff\nAllowed values: 0,5,xml,6,tab,100,daa,101,sam,102,103,104,paf".as_slice()));
    }

    #[test]
    fn taxonomy_rows_preserve_opaque_scientific_name_bytes() {
        let mut tree = crate::data::taxonomy::TaxonomyTree::new();
        tree.add_node_bytes(crate::data::taxonomy::TaxonomyNode {
            taxid: 1,
            parent: 1,
            rank: "no rank".into(),
            name: b"root".to_vec(),
        });
        tree.add_node_bytes(crate::data::taxonomy::TaxonomyNode {
            taxid: 2,
            parent: 1,
            rank: "superkingdom".into(),
            name: b"Name\xff\0tail".to_vec(),
        });
        assert!(tree.try_taxon_scientific_name(2).is_err());
        assert_eq!(
            super::print_taxon_names_bytes([2], &tree, false),
            b"Name\xff\0tail"
        );
        assert_eq!(
            super::print_lineage_bytes(&[2], &tree, false),
            b"Name\xff\0tail"
        );
        let context = crate::align::hsp::ByteHspContext::default();
        let mut out = Vec::new();
        super::write_tabular_context_row_with_taxonomy_bytes(
            &mut out,
            &context,
            &[
                super::FieldId::SSciNames,
                super::FieldId::SSKingdoms,
                super::FieldId::SLineages,
            ],
            false,
            false,
            0,
            0,
            &[2],
            &tree,
            false,
        )
        .unwrap();
        assert_eq!(out, b"Name\xff\0tail\tName\xff\0tail\tName\xff\0tail\n");
        out.clear();
        crate::output::taxon::TaxonFormat {
            taxid: 2,
            evalue: 0.0,
            include_lineage: true,
            ..crate::output::taxon::TaxonFormat::new(true)
        }
        .print_query_epilog_bytes(&mut out, b"q", &tree)
        .unwrap();
        assert!(out.ends_with(b"\tName\xff\0tail\n"));
    }

    use super::*;
    use crate::align::hsp::{Hsp as AlignHsp, HspContext};
    use crate::basic::packed_transcript::EditOperation;
    use crate::data::taxonomy::{TaxonomyNode, TaxonomyTree};
    use crate::util::interval::Interval;

    #[test]
    fn test_format_double() {
        // >= 100: floor to integer
        assert_eq!(format_double(679.1), "679");
        assert_eq!(format_double(100.0), "100");
        assert_eq!(format_double(100.9), "100");
        // < 100: one decimal
        assert_eq!(format_double(71.7), "71.7");
        assert_eq!(format_double(99.9), "99.9");
        assert_eq!(format_double(0.0), "0.0");
        assert_eq!(format_double(50.55), "50.6"); // rounds
    }

    #[test]
    fn test_format_evalue() {
        assert_eq!(format_evalue(0.0), "0.0");
        assert_eq!(format_evalue(2.23e-247), "2.23e-247");
        // C printf %.2e pads exponent to >=2 digits, so e-5 -> e-05.
        assert_eq!(format_evalue(1.5e-5), "1.50e-05");
        assert_eq!(format_evalue(8.35e-9), "8.35e-09");
        assert_eq!(format_evalue(1.0), "1.00e+00");
    }

    #[test]
    fn compact_translated_row_prints_paired_mate_sequence() {
        let hsp = Hsp {
            score: 10,
            evalue: 1.0,
            bit_score: 5.0,
            query_range: (0, 3),
            subject_range: (0, 1),
            query_source_range: (0, 3),
            subject_source_range: (0, 1),
            frame: 1,
            length: 1,
            identities: 1,
            mismatches: 0,
            positives: 1,
            gap_openings: 0,
            gaps: 0,
        };
        let mut output = Vec::new();
        write_tabular_row_with_query_info(
            &mut output,
            "read/1",
            "subject",
            &hsp,
            &[FieldId::QSeqId, FieldId::FullQSeqMate],
            3,
            1,
            Some(&[0, 1, 2, 3]),
            &[],
            None,
        )
        .unwrap();
        assert_eq!(String::from_utf8(output).unwrap(), "read/1\tACGT\n");
    }

    #[test]
    fn test_format_code_parse() {
        assert_eq!(FormatCode::parse("0"), Some(FormatCode::Pairwise));
        assert_eq!(FormatCode::parse("6"), Some(FormatCode::Tabular));
        assert_eq!(FormatCode::parse("tab"), Some(FormatCode::Tabular));
        assert_eq!(FormatCode::parse("xml"), Some(FormatCode::Xml));
        assert_eq!(FormatCode::parse("daa"), Some(FormatCode::Daa));
        assert_eq!(FormatCode::parse("paf"), Some(FormatCode::Paf));
        assert_eq!(FormatCode::parse("invalid"), None);
    }

    #[test]
    fn test_field_id_parse() {
        assert_eq!(FieldId::from_name("qseqid"), Some(FieldId::QSeqId));
        assert_eq!(FieldId::from_name("sseqid"), Some(FieldId::SSeqId));
        assert_eq!(FieldId::from_name("evalue"), Some(FieldId::EValue));
        assert_eq!(FieldId::from_name("bitscore"), Some(FieldId::BitScore));
        for unsupported_upstream_name in [
            "qgi",
            "qacc",
            "qaccver",
            "sgi",
            "sacc",
            "saccver",
            "sallacc",
            "sstrand",
            "qcovs",
            "nident_normalized",
            "reserved1",
            "reserved2",
        ] {
            assert_eq!(FieldId::from_name(unsupported_upstream_name), None);
        }
        assert_eq!(FieldId::from_name("unknown"), None);
        assert_eq!(FieldId::Count as u32, 77);
        assert_eq!(FieldId::Count.output_field().unwrap().key, "ssuperkingdom");
    }

    #[test]
    fn test_output_format_specs() {
        let null = OutputFormatSpec::null_format();
        assert_eq!(null.code, OutputFormatKind::Null);
        assert_eq!(null.hsp_values, HspValues::TRANSCRIPT);
        assert_eq!(null.flags, OutputFlags::NONE);

        let daa = OutputFormatSpec::daa_format(false, false);
        assert_eq!(daa.code, OutputFormatKind::Daa);
        assert!(daa.flags.any(OutputFlags::SSEQID));
        assert!(!daa.flags.any(OutputFlags::ALL_SEQIDS));
        let daa_all = OutputFormatSpec::daa_format(false, true);
        assert!(daa_all.flags.any(OutputFlags::ALL_SEQIDS));
        assert!(!daa_all.flags.any(OutputFlags::FULL_TITLES));
        let daa_titles = OutputFormatSpec::daa_format(true, false);
        assert!(daa_titles.flags.any(OutputFlags::ALL_SEQIDS));
        assert!(daa_titles.flags.any(OutputFlags::FULL_TITLES));

        let paf = OutputFormatSpec::paf_format();
        assert_eq!(paf.code, OutputFormatKind::Paf);
        assert_eq!(paf.hsp_values, HspValues::TRANSCRIPT);
        assert!(paf.flags.any(OutputFlags::SSEQID));
        assert!(paf.report_unaligned(-1));
        assert!(!paf.report_unaligned(0));
        assert!(paf.report_unaligned(1));

        let sam = OutputFormatSpec::sam_format();
        assert_eq!(sam.code, OutputFormatKind::Sam);
        assert_eq!(sam.flags, paf.flags);

        let xml = OutputFormatSpec::xml_format();
        assert_eq!(xml.code, OutputFormatKind::BlastXml);
        assert!(xml.flags.any(OutputFlags::FULL_TITLES));
        assert!(xml.flags.any(OutputFlags::ALL_SEQIDS));

        let pairwise = OutputFormatSpec::pairwise_format();
        assert_eq!(pairwise.code, OutputFormatKind::BlastPairwise);
        assert_eq!(pairwise.flags, xml.flags);

        let taxon = OutputFormatSpec::taxon_format(true);
        assert_eq!(taxon.code, OutputFormatKind::Taxon);
        assert_eq!(taxon.hsp_values, HspValues::NONE);
        assert!(taxon.needs_taxon_id_lists);
        assert!(taxon.needs_taxon_nodes);
        assert!(taxon.needs_taxon_scientific_names);

        let edge = OutputFormatSpec::edge_format();
        assert_eq!(edge.code, OutputFormatKind::Edge);
        assert_eq!(edge.hsp_values, HspValues::COORDS);
        assert!(edge.flags.any(OutputFlags::SSEQID));
    }

    #[test]
    fn test_get_output_format_selection() {
        assert!(matches!(
            get_output_format(&[], "", OutputCommand::BlastP, false, 0, true, "BLOSUM62").unwrap(),
            ResolvedOutputFormat::Tabular(_)
        ));
        assert!(matches!(
            get_output_format(
                &[],
                "out.daa",
                OutputCommand::BlastP,
                false,
                0,
                true,
                "BLOSUM62"
            )
            .unwrap(),
            ResolvedOutputFormat::Spec(OutputFormatSpec {
                code: OutputFormatKind::Daa,
                ..
            })
        ));
        assert!(matches!(
            get_output_format(
                &["json-flat", "qseqid"],
                "",
                OutputCommand::BlastP,
                false,
                0,
                true,
                "BLOSUM62"
            )
            .unwrap(),
            ResolvedOutputFormat::Tabular(TabularFormat { is_json: true, .. })
        ));
        assert!(matches!(
            get_output_format(
                &["edge"],
                "",
                OutputCommand::BlastP,
                false,
                0,
                true,
                "BLOSUM62"
            )
            .unwrap(),
            ResolvedOutputFormat::Spec(OutputFormatSpec {
                code: OutputFormatKind::Edge,
                ..
            })
        ));
        assert!(get_output_format(
            &["bad"],
            "",
            OutputCommand::BlastP,
            false,
            0,
            true,
            "BLOSUM62"
        )
        .is_err());
    }

    #[test]
    fn test_init_output_target_limits_and_toppercent() {
        let base = OutputInitConfig {
            output_format: &["tab"],
            daa_file: "",
            command: OutputCommand::BlastP,
            include_lineage: false,
            frame_shift: 0,
            query_translated: false,
            score_matrix_name: "BLOSUM62",
            ext: "",
            multiprocessing: false,
            global_ranking_targets: 0,
            toppercent: None,
            max_target_seqs: None,
            min_bit_score: 0.0,
            query_range_culling: false,
        };

        let init = init_output(&base).unwrap();
        assert_eq!(init.max_target_seqs, DEFAULT_MAX_TARGET_SEQS);
        assert_eq!(init.toppercent, None);
        assert_eq!(
            init.message,
            "#Target sequences to report alignments for: 25\n"
        );

        let mut cfg = base;
        cfg.max_target_seqs = Some(0);
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.max_target_seqs, i64::MAX);
        assert_eq!(
            init.message,
            "#Target sequences to report alignments for: unlimited\n"
        );

        cfg.toppercent = Some(10.0);
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.toppercent, Some(10.0));
        assert_eq!(init.max_target_seqs, 0);
        assert_eq!(
            init.message,
            "Percentage range of top alignment score to report hits: 10\n"
        );

        cfg.toppercent = Some(100.0);
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.toppercent, None);
        assert_eq!(init.max_target_seqs, i64::MAX);

        cfg.toppercent = Some(100.1);
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "Allowed value range for --top is between 0.0 and 100.0"
        );

        // The source's comparisons accepted NaN; it is rejected here.
        cfg.toppercent = Some(f64::NAN);
        assert!(init_output(&cfg).is_err());
    }

    #[test]
    fn test_init_output_validation_and_dp_fields() {
        let base = OutputInitConfig {
            output_format: &["daa"],
            daa_file: "",
            command: OutputCommand::BlastP,
            include_lineage: false,
            frame_shift: 0,
            query_translated: false,
            score_matrix_name: "BLOSUM62",
            ext: "",
            multiprocessing: false,
            global_ranking_targets: 0,
            toppercent: None,
            max_target_seqs: None,
            min_bit_score: 0.0,
            query_range_culling: false,
        };

        let mut cfg = base;
        cfg.ext = "none";
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "--ext none is not supported for DAA output."
        );

        cfg = base;
        cfg.multiprocessing = true;
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "The DAA format is not supported in multiprocessing mode."
        );

        cfg = base;
        cfg.global_ranking_targets = 1;
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "The DAA format is not supported in global ranking mode."
        );

        cfg = base;
        cfg.output_format = &["102"];
        cfg.command = OutputCommand::View;
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "Taxonomy features are not supported for the DAA format."
        );

        cfg.command = OutputCommand::BlastP;
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.toppercent, Some(10.0));

        cfg.min_bit_score = 1.0;
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.toppercent, None);

        cfg.output_format = &["tab"];
        cfg.frame_shift = 15;
        cfg.ext = "none";
        assert_eq!(
            init_output(&cfg).unwrap_err(),
            "Frameshift alignment does not support --ext none."
        );

        cfg.ext = "";
        let init = init_output(&cfg).unwrap();
        assert_eq!(init.dp_fields, HspValues::TRANSCRIPT);
    }

    #[test]
    fn test_default_fields() {
        assert_eq!(DEFAULT_TABULAR_FIELDS.len(), 12);
    }

    #[test]
    fn test_tabular_field_metadata_and_parse() {
        let fields = parse_tabular_fields(&["tab", "qseqid", "sseqid", "bitscore"]).unwrap();
        assert_eq!(
            fields,
            vec![FieldId::QSeqId, FieldId::SSeqId, FieldId::BitScore]
        );
        assert_eq!(
            parse_tabular_fields(&["tab"]).unwrap(),
            DEFAULT_TABULAR_FIELDS
        );
        assert_eq!(
            parse_tabular_fields(&["tab", "bad"]).unwrap_err(),
            "Invalid output field: bad"
        );
        let def = FieldId::SAllSeqId.output_field().unwrap();
        assert_eq!(def.key, "sallseqid");
        assert!(def.is_array);
        assert!(!def.is_string);
        assert_eq!(
            FieldId::PIdent.hsp_values(),
            HspValues::IDENT | HspValues::LENGTH
        );
        assert!(FieldId::SAllSeqId
            .output_flags()
            .any(OutputFlags::ALL_SEQIDS));
        assert!(FieldId::SAllSeqId.output_flags().any(OutputFlags::SSEQID));
    }

    #[test]
    fn test_tabular_format_constructor_default_and_custom() {
        let default = TabularFormat::new(&["tab"], false, 0, false, "BLOSUM62").unwrap();
        assert_eq!(default.fields, DEFAULT_TABULAR_FIELDS);
        assert_eq!(
            default.hsp_values,
            HspValues::QUERY_COORDS
                | HspValues::TARGET_COORDS
                | HspValues::LENGTH
                | HspValues::IDENT
                | HspValues::MISMATCHES
                | HspValues::GAP_OPENINGS
        );
        assert!(default.flags.any(OutputFlags::SSEQID));
        assert!(!default.report_unaligned(-1));

        let fs = TabularFormat::new(&["tab"], false, 15, false, "BLOSUM62").unwrap();
        assert_eq!(fs.hsp_values, HspValues::TRANSCRIPT);

        let custom = TabularFormat::new(
            &[
                "tab",
                "sallseqid",
                "sscinames",
                "slineages",
                "full_sseq",
                "qqual",
            ],
            false,
            0,
            false,
            "BLOSUM62",
        )
        .unwrap();
        assert_eq!(
            custom.fields,
            vec![
                FieldId::SAllSeqId,
                FieldId::SSciNames,
                FieldId::SLineages,
                FieldId::FullSSeq,
                FieldId::QQual,
            ]
        );
        assert!(custom.needs_taxon_id_lists);
        assert!(custom.needs_taxon_scientific_names);
        assert!(custom.needs_taxon_nodes);
        assert!(custom.flags.any(OutputFlags::ALL_SEQIDS));
        assert!(custom.flags.any(OutputFlags::TARGET_SEQS));
        assert!(custom.store_query_quality);

        let json =
            TabularFormat::new(&["json-flat", "qseqid"], true, 0, false, "BLOSUM62").unwrap();
        assert_eq!(json.code, FormatCode::JsonFlat);
        assert_eq!(json.query_separator, ',');
        assert!(json.is_json);
    }

    #[test]
    fn test_tabular_format_constructor_validation_and_header_format() {
        assert_eq!(
            TabularFormat::new(&["tab", "bad"], false, 0, false, "BLOSUM62").unwrap_err(),
            "Invalid output field: bad"
        );
        assert_eq!(
            TabularFormat::new(&["tab", "approx_pident"], false, 0, false, "PAM30").unwrap_err(),
            "Approximate identity is only supported for the BLOSUM62 scoring matrix."
        );
        assert_eq!(
            TabularFormat::new(&["tab", "qseq_translated"], false, 0, false, "BLOSUM62")
                .unwrap_err(),
            "Output field only supported for translated search."
        );
        let translated =
            TabularFormat::new(&["tab", "qseq_translated"], false, 0, true, "BLOSUM62").unwrap();
        assert_eq!(translated.hsp_values, HspValues::TRANSCRIPT);

        assert_eq!(
            TabularFormat::header_format(Workflow::BlastP, None).unwrap(),
            Header::None
        );
        assert_eq!(
            TabularFormat::header_format(Workflow::BlastP, Some(&[])).unwrap(),
            Header::Verbose
        );
        assert_eq!(
            TabularFormat::header_format(Workflow::Cluster, Some(&[])).unwrap(),
            Header::Simple
        );
        assert_eq!(
            TabularFormat::header_format(Workflow::Cluster, Some(&["verbose"])).unwrap_err(),
            "Verbose header format is not supported for cluster workflow."
        );
        assert_eq!(
            TabularFormat::header_format(Workflow::BlastP, Some(&["simple", "verbose"]))
                .unwrap_err(),
            "Invalid header format: simple verbose"
        );
    }

    #[test]
    fn test_tabular_headers_and_footer() {
        let fields = [FieldId::QSeqId, FieldId::SSeqId, FieldId::BitScore];
        assert_eq!(
            output_header(&fields, false).unwrap(),
            "qseqid\tsseqid\tbitscore\n"
        );
        assert_eq!(
            output_header(&fields, true).unwrap(),
            "cseqid\tmseqid\tBitscore\n"
        );
        assert_eq!(
            output_header(&[FieldId::BTop], true).unwrap_err(),
            "Output field not supported for clustering: btop"
        );
        assert_eq!(Header::parse("simple"), Some(Header::Simple));
        assert_eq!(Header::parse("verbose"), Some(Header::Verbose));
        assert_eq!(Header::parse("0"), Some(Header::None));
        assert_eq!(print_tabular_footer(false), "");
        assert_eq!(print_tabular_footer(true), "\n]");
    }

    #[test]
    fn test_print_tabular_header() {
        let fields = [FieldId::QSeqId, FieldId::BitScore];
        assert_eq!(
            print_tabular_header(&fields, Header::Simple, false, "2.x", "diamond blastp").unwrap(),
            "qseqid\tbitscore\n"
        );
        assert_eq!(
            print_tabular_header(&fields, Header::None, true, "2.x", "diamond blastp").unwrap(),
            "["
        );
        let verbose =
            print_tabular_header(&fields, Header::Verbose, false, "2.x", "diamond blastp").unwrap();
        assert!(verbose.starts_with("# DIAMOND v2.x. http://github.com/bbuchfink/diamond\n"));
        assert!(verbose.contains("# Invocation: diamond blastp\n"));
        assert!(verbose.ends_with("# Fields: Query Seq - id, Bit score\n"));
        // JSON output skips the header lines (they would make it invalid).
        for header in [Header::Verbose, Header::Simple] {
            assert_eq!(
                print_tabular_header(&fields, header, true, "2.x", "diamond blastp").unwrap(),
                "["
            );
        }
    }

    #[test]
    fn test_hsp_pident() {
        let hsp = Hsp {
            score: 100,
            evalue: 1e-10,
            bit_score: 50.0,
            query_range: (0, 100),
            subject_range: (0, 100),
            query_source_range: (0, 100),
            subject_source_range: (0, 100),
            frame: 0,
            length: 100,
            identities: 80,
            mismatches: 20,
            positives: 90,
            gap_openings: 0,
            gaps: 0,
        };
        assert!((hsp.pident() - 80.0).abs() < 0.001);
        assert!((hsp.ppos() - 90.0).abs() < 0.001);
    }

    #[test]
    fn test_write_tabular() {
        let hsp = Hsp {
            score: 50,
            evalue: 1.5e-5,
            bit_score: 30.4,
            query_range: (0, 50),
            subject_range: (10, 60),
            query_source_range: (0, 50),
            subject_source_range: (10, 60),
            frame: 0,
            length: 50,
            identities: 40,
            mismatches: 10,
            positives: 45,
            gap_openings: 0,
            gaps: 0,
        };
        let mut buf = Vec::new();
        write_tabular_row(
            &mut buf,
            "query1",
            "subject1",
            &hsp,
            DEFAULT_TABULAR_FIELDS,
            100,
            200,
        )
        .unwrap();
        let output = String::from_utf8(buf).unwrap();
        assert!(output.starts_with("query1\tsubject1\t80.0"));
        assert!(output.contains("1.50e-5") || output.contains("1.50e-05"));
    }

    #[test]
    fn test_print_title_matches_diamond_token_rules() {
        assert_eq!(
            print_title("sp|A desc\x01tr|B other", false, false, "", false),
            "sp|A"
        );
        assert_eq!(
            print_title("sp|A desc\x01tr|B other", false, true, ";", false),
            "sp|A;tr|B"
        );
        assert_eq!(
            print_title("sp|A desc\x01tr|B other", true, true, "<>", false),
            "sp|A desc<>tr|B other"
        );
        assert_eq!(
            print_title("sp|A desc\x01tr|B other", false, true, ",", true),
            "\"sp|A\",\"tr|B\""
        );
        assert_eq!(
            print_title("sp|A desc >tr|B other", false, true, ";", false),
            "sp|A;tr|B"
        );
        assert_eq!(
            print_title("sp|A desc >tr|B other", true, true, "<>", false),
            "sp|A desc<>tr|B other"
        );
        assert_eq!(
            print_title_xml("sp|A <desc> >tr|B & other", true, true, " &gt;", false),
            "sp|A &lt;desc&gt; &gt;tr|B &amp; other"
        );
        assert_eq!(print_title("sp|A\x01", false, true, ";", false), "sp|A");
        assert_eq!(print_title("sp|A\x01", false, true, ",", true), "\"sp|A\"");
        assert_eq!(
            print_title_escaped(
                "sp|A <desc>\x01tr|B & other",
                true,
                true,
                " | ",
                Some(&XML),
                false,
            ),
            "sp|A &lt;desc&gt; | tr|B &amp; other"
        );
    }

    fn tabular_taxonomy_tree() -> TaxonomyTree {
        let mut tree = TaxonomyTree::new();
        tree.add_node(TaxonomyNode {
            taxid: 1,
            parent: 1,
            rank: "root".into(),
            name: "root".into(),
        });
        tree.add_node(TaxonomyNode {
            taxid: 2,
            parent: 1,
            rank: "superkingdom".into(),
            name: "Bacteria".into(),
        });
        tree.add_node(TaxonomyNode {
            taxid: 3,
            parent: 1,
            rank: "superkingdom".into(),
            name: "Archaea".into(),
        });
        tree.add_node(TaxonomyNode {
            taxid: 10,
            parent: 2,
            rank: "kingdom".into(),
            name: "Pseudomonadati".into(),
        });
        tree.add_node(TaxonomyNode {
            taxid: 20,
            parent: 10,
            rank: "phylum".into(),
            name: "Proteobacteria".into(),
        });
        tree.add_node(TaxonomyNode {
            taxid: 30,
            parent: 3,
            rank: "phylum".into(),
            name: "Euryarchaeota".into(),
        });
        tree
    }

    #[test]
    fn json_escape_follows_rfc8259() {
        assert_eq!(json_escape_bytes(b"plain title 1.2|x"), b"plain title 1.2|x");
        assert_eq!(
            json_escape_bytes(b"a\"b\\c\td\x01e\x7f"),
            b"a\\\"b\\\\c\\u0009d\\u0001e\x7f".to_vec()
        );
        // Valid UTF-8 is kept; stray bytes are read as Latin-1.
        assert_eq!(
            json_escape_bytes("caf\u{e9} ".as_bytes()),
            "caf\u{e9} ".as_bytes()
        );
        assert_eq!(json_escape_bytes(b"x\xff\xc3"), b"x\\u00ff\\u00c3".to_vec());
        assert_eq!(
            print_title_json_bytes(b"A1 \"q\"\x01A\\2 t", false, true, b",", true),
            b"\"A1\",\"A\\\\2\"".to_vec()
        );
    }

    #[test]
    fn test_tabular_taxonomy_print_helpers() {
        let tree = tabular_taxonomy_tree();
        assert_eq!(print_staxids(&[20, 30], false), "20;30");
        // Upstream's `TextBuffer::print` writes `;` even for JSON (invalid);
        // the port writes a numeric JSON array.
        assert_eq!(print_staxids(&[20, 30], true), "20,30");
        assert_eq!(
            print_taxon_names([20, 30], &tree, false),
            "Proteobacteria;Euryarchaeota"
        );
        assert_eq!(
            print_taxon_names([20, 30], &tree, true),
            "\"Proteobacteria\",\"Euryarchaeota\""
        );
        assert_eq!(print_taxon_names([], &tree, true), "");
        assert_eq!(print_taxon_names([], &tree, false), "N/A");
        assert_eq!(lineage(20, &tree), vec![20, 10, 2]);
        assert_eq!(
            print_lineage(&[20, 30], &tree, false),
            "Bacteria; Pseudomonadati; Proteobacteria<>Archaea; Euryarchaeota"
        );
        assert_eq!(print_lineage(&[], &tree, false), "N/A");
        assert_eq!(print_lineage(&[], &tree, true), " []");
        assert_eq!(
            print_rank_taxon_names(&[20, 30], &tree, "superkingdom", false),
            "Bacteria;Archaea"
        );
        assert_eq!(
            print_rank_taxon_names(&[20, 30], &tree, "phylum", false),
            "Proteobacteria;Euryarchaeota"
        );
        assert_eq!(
            print_rank_taxon_names(&[20, 30], &tree, "species", false),
            "0"
        );
    }

    #[test]
    fn test_tabular_query_quality_and_mate_helpers() {
        assert_eq!(print_qqual("", Interval::new(1, 3)), "*");
        assert_eq!(print_qqual("abcdef", Interval::new(1, 4)), "bcd");
        assert_eq!(print_qqual("abcdef", Interval::new(-2, 99)), "abcdef");
        // The source pointer access is undefined for these short qualities.
        // Native output deterministically clips to the available bytes.
        assert_eq!(print_qqual("abc", Interval::new(0, 78)), "abc");
        assert_eq!(print_qqual("abc", Interval::new(308, 379)), "");
        assert_eq!(print_full_qqual(""), "*");
        assert_eq!(print_full_qqual("abcdef"), "abcdef");
        assert_eq!(print_full_qseq_mate(None), "*");
        assert_eq!(print_full_qseq_mate(Some(&[0, 1, 2, 3])), "ACGT");
    }

    #[test]
    fn test_write_tabular_context_row_from_transcript() {
        let mut hsp = AlignHsp::new();
        hsp.score = 42;
        hsp.evalue = 2.0e-5;
        hsp.bit_score = 21.5;
        hsp.corrected_bit_score = 20.25;
        hsp.approx_id = 55.5;
        hsp.frame = 0;
        hsp.length = 5;
        hsp.identities = 2;
        hsp.mismatches = 1;
        hsp.positives = 2;
        hsp.gap_openings = 2;
        hsp.gaps = 2;
        hsp.query_range = Interval::new(0, 4);
        hsp.query_source_range = Interval::new(0, 4);
        hsp.subject_range = Interval::new(0, 4);
        hsp.subject_source_range = Interval::new(0, 4);
        hsp.transcript.push_with_count(EditOperation::Match, 1);
        hsp.transcript
            .push_with_letter(EditOperation::Substitution, 1);
        hsp.transcript.push_with_count(EditOperation::Insertion, 1);
        hsp.transcript.push_with_letter(EditOperation::Deletion, 6);
        hsp.transcript.push_with_count(EditOperation::Match, 1);

        let ctx = HspContext::new(
            hsp,
            0,
            10,
            vec![vec![0, 4, 3, 6, 13]],
            5,
            "query one",
            20,
            6,
            "subj one\x01subj two",
            0,
            3,
            vec![0, 1, 6, 6, 13, 14],
            100.0,
            80.0,
        );
        let fields = [
            FieldId::QSeqId,
            FieldId::SSeqId,
            FieldId::SAllSeqId,
            FieldId::QStart,
            FieldId::QEnd,
            FieldId::SStart,
            FieldId::SEnd,
            FieldId::SSeq,
            FieldId::BTop,
            FieldId::QSeqGapped,
            FieldId::SSeqGapped,
            FieldId::Cigar,
            FieldId::QCovHsp,
            FieldId::SCovHsp,
            FieldId::QStrand,
            FieldId::QSeqTranslated,
            FieldId::HspNum,
            FieldId::NormalizedBitscore,
            FieldId::NormalizedNident,
            FieldId::CorrectedBitScore,
        ];
        let mut buf = Vec::new();
        write_tabular_context_row(&mut buf, &ctx, &fields, false, false, 1000, 2000).unwrap();
        // Match C++ field formatting:
        //   NormalizedBitscore  → `print_d` = `snprintf("%lf", x)` = 6-decimal fixed (0.215 → "0.215000")
        //   NormalizedNident    → `print_d` = "%lf" = 6-decimal fixed (1/3 → "0.333333")
        //   CorrectedBitScore   → routed through `format_double` (1-decimal under 100,
        //                          floor at/above 100). 20.25 rounds to 20.3 (half-away-from-zero).
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "query\tsubj\tsubj;subj\t1\t4\t1\t4\tAREE\t1CRD--E1\tACD-E\tAR-EE\t2M1I1D1M\t80.0\t66.7\t+\tACDE\t3\t0.215000\t0.333333\t20.3\n"
        );
    }

    #[test]
    fn test_write_tabular_context_row_with_taxonomy() {
        let tree = tabular_taxonomy_tree();
        let mut hsp = AlignHsp::new();
        hsp.score = 7;
        hsp.evalue = 1.0;
        hsp.query_source_range = Interval::new(0, 3);
        hsp.subject_source_range = Interval::new(0, 3);
        hsp.subject_range = Interval::new(0, 3);
        let ctx = HspContext::new(
            hsp,
            0,
            10,
            vec![vec![0, 1, 2]],
            3,
            "query one",
            20,
            3,
            "subj one",
            0,
            0,
            vec![0, 1, 2],
            0.0,
            0.0,
        );
        let fields = [
            FieldId::QSeqId,
            FieldId::STaxIds,
            FieldId::SSciNames,
            FieldId::SSKingdoms,
            FieldId::SKingdoms,
            FieldId::SPhylums,
            FieldId::SLineages,
        ];
        let mut buf = Vec::new();
        write_tabular_context_row_with_taxonomy(
            &mut buf,
            &ctx,
            &fields,
            false,
            false,
            0,
            0,
            &[20, 30],
            &tree,
            false,
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "query\t20;30\tProteobacteria;Euryarchaeota\tBacteria;Archaea\t0;Pseudomonadati\tProteobacteria;Euryarchaeota\tBacteria; Pseudomonadati; Proteobacteria<>Archaea; Euryarchaeota\n"
        );
    }

    #[test]
    fn test_write_tabular_context_row_with_query_info() {
        let mut hsp = AlignHsp::new();
        hsp.score = 9;
        hsp.query_source_range = Interval::new(1, 4);
        hsp.subject_range = Interval::new(0, 3);
        hsp.subject_source_range = Interval::new(0, 3);
        let ctx = HspContext::new(
            hsp,
            0,
            10,
            vec![vec![0, 1, 2, 3, 4]],
            5,
            "query one",
            20,
            3,
            "subj one",
            0,
            0,
            vec![0, 1, 2],
            0.0,
            0.0,
        );
        let fields = [
            FieldId::QSeqId,
            FieldId::QQual,
            FieldId::FullQQual,
            FieldId::FullQSeqMate,
            FieldId::Score,
        ];
        let mut buf = Vec::new();
        write_tabular_context_row_with_query_info(
            &mut buf,
            &ctx,
            &fields,
            false,
            false,
            0,
            0,
            "abcdef",
            Some(&[0, 1, 2]),
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "query\tbcd\tabcdef\tACG\t9\n"
        );

        let mut empty = Vec::new();
        write_tabular_context_row_with_query_info(
            &mut empty,
            &ctx,
            &[FieldId::QQual, FieldId::FullQQual, FieldId::FullQSeqMate],
            false,
            false,
            0,
            0,
            "",
            None,
        )
        .unwrap();
        assert_eq!(String::from_utf8(empty).unwrap(), "*\t*\t*\n");
    }

    #[test]
    fn test_write_tabular_context_row_json() {
        let tree = tabular_taxonomy_tree();
        let mut hsp = AlignHsp::new();
        hsp.score = 9;
        hsp.query_source_range = Interval::new(1, 4);
        hsp.subject_range = Interval::new(0, 3);
        hsp.subject_source_range = Interval::new(0, 3);
        let ctx = HspContext::new(
            hsp,
            0,
            10,
            vec![vec![0, 1, 2, 3, 4]],
            5,
            "query one",
            20,
            3,
            "subj one\x01subj two",
            0,
            0,
            vec![0, 1, 2],
            0.0,
            0.0,
        );
        let fields = [
            FieldId::QSeqId,
            FieldId::SAllSeqId,
            FieldId::STaxIds,
            FieldId::SSciNames,
            FieldId::STitle,
            FieldId::QQual,
            FieldId::Score,
        ];
        let mut buf = Vec::new();
        write_tabular_context_row_json(
            &mut buf,
            &ctx,
            false,
            &fields,
            false,
            false,
            0,
            0,
            &[20],
            Some(&tree),
            "abcdef",
            None,
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "\n\t{\n\t\"qseqid\":\"query\",\n\t\"sallseqid\":[\"subj\",\"subj\"],\n\t\"staxids\":[20],\n\t\"sscinames\":[\"Proteobacteria\"],\n\t\"stitle\":\"subj one\",\n\t\"qqual\":\"bcd\",\n\t\"score\":9\n\t}"
        );
    }

    #[test]
    fn test_write_tabular_context_row_json_seed_only_blank() {
        let mut hsp = AlignHsp::new();
        hsp.seed_only = true;
        hsp.score = 9;
        hsp.query_source_range = Interval::new(0, 3);
        hsp.subject_source_range = Interval::new(0, 3);
        let ctx = HspContext::new(
            hsp,
            0,
            10,
            vec![vec![0, 1, 2]],
            3,
            "query one",
            20,
            3,
            "subj one",
            1,
            0,
            vec![0, 1, 2],
            0.0,
            0.0,
        );
        let fields = [FieldId::QSeqId, FieldId::PIdent, FieldId::QSeq];
        let mut buf = Vec::new();
        write_tabular_context_row_json(
            &mut buf,
            &ctx,
            true,
            &fields,
            false,
            false,
            0,
            0,
            &[],
            None,
            "",
            None,
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            ",\n\t{\n\t\"qseqid\":\"query\",\n\t\"pident\":null,\n\t\"qseq\":\"\"\n\t}"
        );
    }

    #[test]
    fn test_write_tabular_query_intro() {
        let fields = [
            FieldId::QSeqId,
            FieldId::QLen,
            FieldId::SSeqId,
            FieldId::QFrame,
            FieldId::FullQSeq,
            FieldId::EValue,
        ];
        let mut buf = Vec::new();
        write_tabular_query_intro(&mut buf, "query one", 4, &[0, 1, 2, 3], &fields, true).unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "query\t4\t*\t0\tARND\t-1\n"
        );
    }

    #[test]
    fn test_write_tabular_query_intro_match_only_fields_print_minus_one() {
        // R19-RV-1: upstream has no unaligned value for these and throws.
        let fields = [
            FieldId::QSeqId,
            FieldId::HspNum,
            FieldId::CorrectedBitScore,
            FieldId::NormalizedBitscore,
            FieldId::NormalizedNident,
        ];
        let mut buf = Vec::new();
        write_tabular_query_intro(&mut buf, "q", 1, &[0], &fields, true).unwrap();
        assert_eq!(String::from_utf8(buf).unwrap(), "q\t-1\t-1\t-1\t-1\n");
    }

    #[test]
    fn test_write_tabular_query_intro_with_quality() {
        let fields = [
            FieldId::QSeqId,
            FieldId::FullQQual,
            FieldId::FullQSeq,
            FieldId::EValue,
        ];
        let mut buf = Vec::new();
        write_tabular_query_intro_with_quality(
            &mut buf,
            "query one",
            4,
            &[0, 1, 2, 3],
            "abcd",
            &fields,
            true,
        )
        .unwrap();
        assert_eq!(String::from_utf8(buf).unwrap(), "query\tabcd\tARND\t-1\n");
    }
}

// Checked String-facing compatibility entry points. All writer rendering
// below shares the canonical byte implementation.
pub fn write_tabular_context_row<W: Write>(
    writer: &mut W,
    r: &HspContext,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
) -> io::Result<()> {
    write_tabular_context_row_bytes(
        writer,
        r,
        fields,
        query_translated,
        frame_shift,
        qnum_offset,
        snum_offset,
    )
}

pub fn write_tabular_context_row_json<W: Write>(
    writer: &mut W,
    r: &HspContext,
    leading_comma: bool,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    subject_taxids: &[TaxId],
    tree: Option<&TaxonomyTree>,
    query_qual: &str,
    mate_seq: Option<&[crate::basic::value::Letter]>,
) -> io::Result<()> {
    write_tabular_context_row_json_bytes(
        writer,
        r,
        leading_comma,
        fields,
        query_translated,
        frame_shift,
        qnum_offset,
        snum_offset,
        subject_taxids,
        tree,
        query_qual.as_bytes(),
        mate_seq,
    )
}

pub fn write_tabular_context_row_with_taxonomy<W: Write>(
    writer: &mut W,
    r: &HspContext,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    subject_taxids: &[TaxId],
    tree: &TaxonomyTree,
    json: bool,
) -> io::Result<()> {
    write_tabular_context_row_with_taxonomy_bytes(
        writer,
        r,
        fields,
        query_translated,
        frame_shift,
        qnum_offset,
        snum_offset,
        subject_taxids,
        tree,
        json,
    )
}

pub fn write_tabular_context_row_with_query_info<W: Write>(
    writer: &mut W,
    r: &HspContext,
    fields: &[FieldId],
    query_translated: bool,
    frame_shift: bool,
    qnum_offset: u64,
    snum_offset: u64,
    query_qual: &str,
    mate_seq: Option<&[crate::basic::value::Letter]>,
) -> io::Result<()> {
    write_tabular_context_row_with_query_info_bytes(
        writer,
        r,
        fields,
        query_translated,
        frame_shift,
        qnum_offset,
        snum_offset,
        query_qual.as_bytes(),
        mate_seq,
    )
}

pub fn write_tabular_query_intro<W: Write>(
    writer: &mut W,
    query_title: &str,
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    fields: &[FieldId],
    report_unaligned: bool,
) -> io::Result<()> {
    write_tabular_query_intro_bytes(
        writer,
        query_title.as_bytes(),
        query_len,
        query_seq,
        fields,
        report_unaligned,
    )
}

pub fn write_tabular_query_intro_for_type<W: Write>(
    writer: &mut W,
    query_title: &str,
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    fields: &[FieldId],
    report_unaligned: bool,
    query_translated: bool,
) -> io::Result<()> {
    write_tabular_query_intro_for_type_bytes(
        writer,
        query_title.as_bytes(),
        query_len,
        query_seq,
        fields,
        report_unaligned,
        query_translated,
    )
}

pub fn write_tabular_query_intro_with_quality<W: Write>(
    writer: &mut W,
    query_title: &str,
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    query_qual: &str,
    fields: &[FieldId],
    report_unaligned: bool,
) -> io::Result<()> {
    write_tabular_query_intro_with_quality_bytes(
        writer,
        query_title.as_bytes(),
        query_len,
        query_seq,
        query_qual.as_bytes(),
        fields,
        report_unaligned,
    )
}

pub fn write_tabular_query_intro_with_quality_for_type<W: Write>(
    writer: &mut W,
    query_title: &str,
    query_len: i32,
    query_seq: &[crate::basic::value::Letter],
    query_qual: &str,
    fields: &[FieldId],
    report_unaligned: bool,
    query_translated: bool,
) -> io::Result<()> {
    write_tabular_query_intro_with_quality_for_type_bytes(
        writer,
        query_title.as_bytes(),
        query_len,
        query_seq,
        query_qual.as_bytes(),
        fields,
        report_unaligned,
        query_translated,
    )
}
