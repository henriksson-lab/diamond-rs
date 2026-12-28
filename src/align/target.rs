pub use super::alt_hsp::recompute_alt_hsps;
pub use super::culling::{
    append_hits_targets, apply_filters, culling_targets, inner_hsp_culling, match_inner_culling,
    match_max_hsp_culling, max_hsp_culling, output_range_targets, HspFilterConfig,
};
pub use super::full_db::full_db_align;
pub use super::gapped_final::{
    add_final_dp_targets, align_targets_final, filter_hspvalues, first_round_filter_all,
};
use super::hsp::Match;
use crate::align::gapped_filter::{
    gapped_filter_seed_hits, load_hits, seed_only_matches, SeedHit, SeedHitList,
};
use crate::align::global_ranking;
use crate::align::hsp::Hsp;
use crate::align::ungapped::{ungapped_stage_seed_hits, UngappedStageConfig};
use crate::basic::consts::MAX_CONTEXT;
use crate::basic::statistics::{StatValue, Statistics};
use crate::basic::value::{BlockId, Letter, TRUE_AA};
use crate::config::Sensitivity;
use crate::data::block::Block;
use crate::dp::anchored::{anchored_swipe, AnchoredSwipeConfig};
use crate::dp::swipe::{
    bin as swipe_bin, have_coords, swipe, targets as make_dp_targets, Anchor as DpAnchor,
    CarryOver, DpTarget, Flags, HspValues, Params, Targets,
};
use crate::masking::{mask_sequence, MaskingAlgo};
use crate::search::hit::Hit;
use crate::search::sensitivity::ExtensionMode;
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::data_structures::FlatArray;
use crate::util::hsp::{Anchor, ApproxHsp};
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone)]
pub struct Target {
    pub block_id: BlockId,
    /// Immutable target sequence shared with work and DP targets.
    pub seq: Arc<[Letter]>,
    pub filter_score: i32,
    pub filter_evalue: f64,
    pub best_context: i32,
    pub ungapped_score: i32,
    pub hsp: [Vec<Hsp>; MAX_CONTEXT as usize],
    pub matrix: Option<Arc<TargetMatrix>>,
    pub done: bool,
}

impl Target {
    /// Matches C++ `Extension::Target::Target`.
    pub fn new(
        block_id: BlockId,
        seq: &[Letter],
        ungapped_score: i32,
        matrix: Option<Arc<TargetMatrix>>,
    ) -> Self {
        Self {
            block_id,
            seq: Arc::from(seq),
            filter_score: 0,
            filter_evalue: f64::MAX,
            best_context: 0,
            ungapped_score,
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix,
            done: false,
        }
    }

    fn from_shared(
        block_id: BlockId,
        seq: Arc<[Letter]>,
        ungapped_score: i32,
        matrix: Option<Arc<TargetMatrix>>,
    ) -> Self {
        Self {
            block_id,
            seq,
            filter_score: 0,
            filter_evalue: f64::MAX,
            best_context: 0,
            ungapped_score,
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix,
            done: false,
        }
    }

    /// Matches C++ `Target::add_hit(Hsp&&)`.
    pub fn add_hit(&mut self, hsp: Hsp) {
        if hsp.evalue < self.filter_evalue {
            self.filter_evalue = hsp.evalue;
            self.filter_score = hsp.score;
            self.best_context = hsp.frame;
        }
        self.hsp[hsp.frame as usize].push(hsp);
    }

    /// Matches C++ `Target::add_hit(list<Hsp>&, iterator)`.
    pub fn add_hit_from_vec(&mut self, hsps: &mut Vec<Hsp>, index: usize) {
        let hsp = hsps.remove(index);
        let frame = hsp.frame as usize;
        self.hsp[frame].push(hsp);
        let last = self.hsp[frame].last().unwrap();
        if last.score > self.filter_score {
            self.filter_evalue = last.evalue;
            self.filter_score = last.score;
            self.best_context = last.frame;
        }
    }

    /// Matches C++ `Target::add_hit(const ApproxHsp&, Loc)`.
    pub fn add_approx_hit(&mut self, h: &ApproxHsp, qlen: i32, score_matrix: &ScoreMatrix) {
        let hsp = Hsp::from_approx_hsp(h, qlen, self.seq.len() as i32, score_matrix);
        let frame = h.frame as usize;
        if h.evalue < self.filter_evalue {
            self.filter_evalue = h.evalue;
            self.filter_score = h.score;
        }
        self.hsp[frame].push(hsp);
        self.done = true;
    }

    pub fn comp_evalue(t: &Target, u: &Target) -> bool {
        t.filter_evalue < u.filter_evalue
            || (t.filter_evalue == u.filter_evalue && Self::comp_score(t, u))
    }

    pub fn comp_score(t: &Target, u: &Target) -> bool {
        t.filter_score > u.filter_score
            || (t.filter_score == u.filter_score && t.block_id < u.block_id)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GappedScoreConfig {
    pub padding: i32,
    pub band_bin: i32,
    pub col_bin: i32,
    pub narrow_band_cov: f64,
    pub narrow_band_factor: f64,
    pub min_band_overlap: f64,
    pub anchored_swipe: bool,
    pub query_contexts: usize,
    pub cutoff_score_8bit: i32,
    pub max_swipe_dp: i64,
    pub swipe_task_size: i64,
    /// Concrete query drivers share their configured execution pool. Standalone
    /// library configurations keep Source's null-pool dispatch.
    pub rayon_task_pool: bool,
    pub threads_align: u32,
    pub target_parallel_verbosity: u32,
    pub log_query: bool,
    pub swipe_error: Option<crate::dp::swipe::SwipeError>,
    pub transcript_len_estimate: f64,
    pub tantan_min_mask_prob: f64,
    pub cbs_window: i32,
    /// Shared command-level masking kernel, matching Source's global Masking.
    pub tantan_masker: Option<Arc<crate::masking::tantan::TantanMasker>>,
    pub approx_backtrace: bool,
    pub max_hsps: u32,
    pub inner_culling_overlap: f64,
    pub comp_based_stats_hauser: bool,
    pub comp_based_stats_matrix_adjust: bool,
    pub sensitivity: Sensitivity,
    pub max_evalue: f64,
    pub query_cover: f64,
    pub subject_cover: f64,
    pub query_or_target_cover: f64,
    pub approx_min_id: f64,
    pub cbs_matrix_scale: i32,
    pub matrix_adjust_tolerance: f64,
    pub matrix_adjust_max_iterations: i32,
    pub min_id: f64,
    pub no_self_hits: bool,
    pub max_target_seqs: i64,
    pub toppercent: Option<f64>,
    pub no_ranking: bool,
    pub global_ranking_targets: i64,
    pub ext_chunk_size: i64,
    pub mapany: bool,
    pub target_hard_cap: Option<i64>,
    pub ranking_score_drop_factor: f64,
    pub ranking_cutoff_bitscore: f64,
    pub cluster_threshold_present: bool,
    pub clustering_filter: Option<Arc<crate::mcl::clustering_format::ClusteringFilter>>,
    pub clustering_query_self_score: Option<f64>,
    pub clustering_target_self_scores: Option<Arc<[f64]>>,
    pub add_self_aln: bool,
    pub self_: bool,
    pub current_ref_block: BlockId,
    pub current_query_block: BlockId,
    pub lazy_masking: bool,
    pub target_masking: MaskingAlgo,
    pub gapped_filter_evalue: f64,
    pub query_translated: bool,
    pub swipe_all: bool,
    pub lin_stage1_query: bool,
    pub min_bit_score: f64,
    pub max_alignments: i64,
    pub ungapped_window: usize,
}

impl GappedScoreConfig {
    pub fn check_swipe_error(&self) -> std::io::Result<()> {
        if let Some(error) = self
            .swipe_error
            .as_ref()
            .and_then(crate::dp::swipe::SwipeError::take)
        {
            return Err(std::io::Error::other(error));
        }
        Ok(())
    }
}

impl Default for GappedScoreConfig {
    fn default() -> Self {
        Self {
            padding: 0,
            band_bin: 24,
            col_bin: 400,
            narrow_band_cov: 0.0,
            narrow_band_factor: 0.0,
            min_band_overlap: 0.0,
            anchored_swipe: false,
            query_contexts: 1,
            // C++ default is 240 (`diamond/src/basic/config.cpp:552`).
            // The earlier `i8::MAX` (127) caused 16-bit dispatch to kick in
            // for any ungapped score >= 128, leaving the faster 8-bit kernel
            // unused. Bit-exact, since the 16-bit kernel computes the same
            // score; speed-only.
            cutoff_score_8bit: 240,
            max_swipe_dp: 1_000_000,
            swipe_task_size: 100_000_000,
            rayon_task_pool: false,
            threads_align: 0,
            target_parallel_verbosity: u32::MAX,
            log_query: false,
            swipe_error: None,
            transcript_len_estimate: 1.0,
            tantan_min_mask_prob: 0.9,
            cbs_window: 40,
            tantan_masker: None,
            approx_backtrace: false,
            max_hsps: 1,
            inner_culling_overlap: 50.0,
            comp_based_stats_hauser: false,
            comp_based_stats_matrix_adjust: false,
            sensitivity: Sensitivity::Default,
            max_evalue: f64::MAX,
            query_cover: 0.0,
            subject_cover: 0.0,
            query_or_target_cover: 0.0,
            approx_min_id: 0.0,
            cbs_matrix_scale: 1,
            matrix_adjust_tolerance: 1e-8,
            matrix_adjust_max_iterations: 2000,
            min_id: 0.0,
            no_self_hits: false,
            max_target_seqs: 25,
            toppercent: None,
            no_ranking: false,
            global_ranking_targets: 0,
            ext_chunk_size: 0,
            mapany: false,
            target_hard_cap: None,
            // C++ defaults (`diamond/src/basic/config.cpp:579,581`): the
            // chunked-ranking termination guards. Rust used 0.9 / 0.0 which
            // both terminate chunking later than C++, producing extra
            // (later-evicted) work but identical results — fixed for parity
            // with C++ chunk counts.
            ranking_score_drop_factor: 0.95,
            ranking_cutoff_bitscore: 25.0,
            cluster_threshold_present: false,
            clustering_filter: None,
            clustering_query_self_score: None,
            clustering_target_self_scores: None,
            add_self_aln: false,
            self_: false,
            current_ref_block: 0,
            current_query_block: 0,
            lazy_masking: false,
            target_masking: MaskingAlgo::None,
            gapped_filter_evalue: 0.0,
            query_translated: false,
            swipe_all: false,
            lin_stage1_query: false,
            min_bit_score: 0.0,
            max_alignments: i64::MAX,
            ungapped_window: 48,
        }
    }
}

/// Matches C++ `ranking_chunk_size`.
pub fn ranking_chunk_size(
    target_count: i64,
    ref_letters: i64,
    max_target_seqs: i64,
    cfg: &GappedScoreConfig,
) -> i64 {
    const MAX_CHUNK_SIZE: i64 = 400;
    const MIN_CHUNK_SIZE: i64 = 128;
    const MAPANY_CHUNK_SIZE: i64 = 16;

    if cfg.no_ranking || cfg.global_ranking_targets > 0 {
        return target_count;
    }
    if cfg.ext_chunk_size > 0 {
        return cfg.ext_chunk_size;
    }
    if cfg.mapany {
        return MAPANY_CHUNK_SIZE;
    }
    let default_letters = if cfg.sensitivity >= Sensitivity::VerySensitive {
        800.0 * 1.0e6
    } else {
        2.0 * 1.0e9
    };
    let block_mult = ((ref_letters as f64 / default_letters).round() as i64).max(1);
    if cfg.toppercent.is_some() {
        return MIN_CHUNK_SIZE * block_mult;
    }
    let multiple = crate::util::misc::make_multiple(max_target_seqs, 32);
    let size = MIN_CHUNK_SIZE.max(multiple.min(MAX_CHUNK_SIZE)) * block_mult;
    cfg.target_hard_cap.map_or(size, |cap| size.min(cap))
}

/// Matches C++ `have_filters`.
pub fn have_filters(cfg: &GappedScoreConfig) -> bool {
    cfg.min_id > 0.0
        || cfg.approx_min_id > 0.0
        || cfg.query_cover > 0.0
        || cfg.subject_cover > 0.0
        || cfg.query_or_target_cover > 0.0
}

/// Matches C++ `first_round_hspv`.
pub fn first_round_hspv(cfg: &GappedScoreConfig, output_hsp_values: HspValues) -> HspValues {
    let mut first_round = HspValues::NONE;
    if cfg.min_id > 0.0 {
        first_round = first_round | HspValues::IDENT | HspValues::LENGTH;
    }
    if cfg.query_cover > 0.0 {
        first_round = first_round | HspValues::QUERY_COORDS;
    }
    if cfg.subject_cover > 0.0 {
        first_round = first_round | HspValues::TARGET_COORDS;
    }
    if cfg.cluster_threshold_present {
        first_round = first_round | output_hsp_values;
    }
    first_round
}

/// Matches C++ `ranking_terminate`.
pub fn ranking_terminate(
    new_hits: bool,
    last_tail_score: i32,
    tail_score: i32,
    targets_processed: i64,
    targets_aligned: i64,
    cfg: &GappedScoreConfig,
    score_matrix: &ScoreMatrix,
) -> bool {
    if cfg
        .target_hard_cap
        .is_some_and(|cap| targets_processed >= cap)
    {
        return true;
    }
    if cfg.mapany && cfg.toppercent.is_none() && targets_aligned > 0 {
        return true;
    }
    !new_hits
        && (last_tail_score == 0
            || tail_score as f64 / last_tail_score as f64 <= cfg.ranking_score_drop_factor
            || score_matrix.bitscore(tail_score as f64) < cfg.ranking_cutoff_bitscore)
}

/// Matches C++ `add_self_aln`.
pub fn add_self_aln(cfg: &GappedScoreConfig) -> bool {
    cfg.add_self_aln
        && ((cfg.self_ && cfg.current_ref_block == 0)
            || (!cfg.self_ && cfg.current_query_block == cfg.current_ref_block))
}

/// Matches C++ `lazy_masking`.
pub fn lazy_masking(target_block_ids: &[BlockId], targets: &mut Block, algo: MaskingAlgo) -> usize {
    if algo == MaskingAlgo::None {
        return 0;
    }
    let mut seq = Vec::new();
    let mut n = 0usize;
    for &block_id in target_block_ids {
        if targets.fetch_seq_if_unmasked(block_id as usize, &mut seq) {
            mask_sequence(&mut seq, algo);
            targets.write_masked_seq(block_id as usize, &seq);
            n += 1;
        }
    }
    n
}

/// Matches C++ `extend_chunk_bytes`.
pub fn extend_chunk_bytes<F1, F2>(
    query_seq: &[&[Letter]],
    query_id: Option<&[u8]>,
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    seed_hits: &FlatArray<SeedHit>,
    target_block_ids: &[BlockId],
    target_block: &Block,
    stat: &mut Statistics,
    flags: Flags,
    hsp_values: HspValues,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
) -> Vec<Target>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
{
    let mut diagnostic_timer =
        crate::util::log_stream::TaskTimer::new(if flags.any(Flags::PARALLEL) {
            cfg.target_parallel_verbosity
        } else {
            u32::MAX
        });
    const GAPPED_FILTER_MIN_QLEN: i32 = 85;
    let n = seed_hits.data_size() as i64;
    stat.inc(StatValue::TargetHits2, n);

    let gf_seed_hits;
    let gf_target_block_ids;
    let (seed_hits, target_block_ids) = if cfg.gapped_filter_evalue > 0.0
        && cfg.global_ranking_targets == 0
        && (!cfg.query_translated
            || query_seq
                .first()
                .is_some_and(|query| query.len() as i32 >= GAPPED_FILTER_MIN_QLEN))
    {
        let query_cbs_refs: Vec<&[i8]> = query_cbs.iter().map(Vec::as_slice).collect();
        let query_cbs_arg = if query_cbs_refs.is_empty() {
            None
        } else {
            Some(query_cbs_refs.as_slice())
        };
        diagnostic_timer.go(Some("Computing gapped filter"));
        let (filtered_hits, filtered_ids) = gapped_filter_seed_hits(
            query_seq,
            query_cbs_arg,
            seed_hits,
            target_block_ids,
            target_block.seqs(),
            stat,
            flags,
            cutoff_gapped1_new,
            cutoff_gapped2_new,
            gap_open,
            gap_extend,
            gapped_filter_diag_score,
            cfg.query_translated,
            gapped_filter_window,
            score_matrix,
        );
        gf_seed_hits = filtered_hits;
        gf_target_block_ids = filtered_ids;
        (&gf_seed_hits, gf_target_block_ids.as_slice())
    } else {
        (seed_hits, target_block_ids)
    };

    stat.inc(StatValue::TargetHits3, seed_hits.data_size() as i64);

    diagnostic_timer.go(Some("Computing chaining"));
    let mut targets = ungapped_stage_seed_hits(
        query_seq,
        query_cbs,
        query_comp,
        seed_hits,
        target_block_ids,
        stat,
        target_block,
        mode,
        ungapped_cfg,
        score_matrix,
    );
    diagnostic_timer.finish();
    let aligned = align_work_targets_bytes(
        &mut targets,
        query_seq,
        query_id,
        query_cbs,
        source_query_len,
        flags,
        hsp_values,
        mode,
        stat,
        cfg,
        score_matrix,
    );
    aligned
}

enum TargetBlockAccess<'a> {
    Shared(&'a Block),
    Mutable(&'a mut Block),
}

impl TargetBlockAccess<'_> {
    fn block(&self) -> &Block {
        match self {
            TargetBlockAccess::Shared(block) => block,
            TargetBlockAccess::Mutable(block) => block,
        }
    }

    fn lazy_masking(
        &mut self,
        target_block_ids: &[BlockId],
        algo: MaskingAlgo,
        matrix: &ScoreMatrix,
        probability: f64,
        supplied_tantan: Option<&crate::masking::tantan::TantanMasker>,
    ) -> usize {
        let Self::Mutable(block) = self else {
            panic!("lazy target masking requires a mutable target block");
        };
        if algo == MaskingAlgo::None {
            return 0;
        }
        let fallback_tantan =
            (algo == MaskingAlgo::Tantan && supplied_tantan.is_none()).then(|| {
                crate::masking::tantan::TantanMasker::from_score_matrix(matrix, probability as f32)
            });
        let tantan = if algo == MaskingAlgo::Tantan {
            supplied_tantan.or(fallback_tantan.as_ref())
        } else {
            None
        };
        let mut sequence = Vec::new();
        let mut masked = 0;
        for &id in target_block_ids {
            if block.fetch_seq_if_unmasked(id as usize, &mut sequence) {
                crate::masking::remove_bit_mask(&mut sequence);
                if let Some(masker) = &tantan {
                    masker.mask_hard(&mut sequence);
                } else {
                    mask_sequence(&mut sequence, algo);
                }
                block.write_masked_seq(id as usize, &sequence);
                masked += 1;
            }
        }
        masked
    }

    fn mask_all_for_swipe(
        &mut self,
        algo: MaskingAlgo,
        matrix: &ScoreMatrix,
        probability: f64,
        supplied_tantan: Option<&crate::masking::tantan::TantanMasker>,
    ) -> usize {
        if algo == MaskingAlgo::None {
            return 0;
        }
        let Self::Mutable(block) = self else {
            panic!("lazy target masking requires a mutable target block");
        };
        let fallback_tantan =
            (algo == MaskingAlgo::Tantan && supplied_tantan.is_none()).then(|| {
                crate::masking::tantan::TantanMasker::from_score_matrix(matrix, probability as f32)
            });
        let tantan = if algo == MaskingAlgo::Tantan {
            supplied_tantan.or(fallback_tantan.as_ref())
        } else {
            None
        };
        let mut sequence = Vec::new();
        let mut masked = 0;
        // There are no seed-hit target IDs in exhaustive mode. Every loaded
        // reference must be prepared before the first full-matrix pass.
        for id in 0..block.seqs().len() {
            if block.fetch_seq_if_unmasked(id, &mut sequence) {
                crate::masking::remove_bit_mask(&mut sequence);
                if let Some(masker) = tantan.as_ref() {
                    masker.mask_hard(&mut sequence);
                } else {
                    mask_sequence(&mut sequence, algo);
                }
                block.write_masked_seq(id, &sequence);
                masked += 1;
            }
        }
        masked
    }
}

/// Exhaustive extension for an already prepared query and reference block.
///
/// This is the source `full_db_align` score pass followed by its ordinary
/// filter-aware culling and final full-matrix alignment. It needs no synthetic
/// seed hit and visits every configured query context against every target.
/// Callers prepare hard masking/CBS as for ordinary extension; mutable
/// `extend_mut` also supports lazy target preparation for exhaustive mode.
#[allow(clippy::too_many_arguments)]
pub fn extend_full_db(
    query_id: BlockId,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    target_block: &Block,
    stat: &mut Statistics,
    flags: Flags,
    cfg: &GappedScoreConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
) -> Vec<Match> {
    let first_round_culling = !have_filters(cfg) || cfg.toppercent.is_some();
    let flags = flags | Flags::FULL_MATRIX;
    let mut aligned_targets = full_db_align(
        query_seq,
        query_cbs,
        flags,
        HspValues::NONE,
        stat,
        target_block,
        cfg,
        score_matrix,
    );
    // With identity/coverage filters, retain the score-sorted candidate list:
    // a high-scoring rejected target must not hide a lower-scoring valid hit.
    culling_targets(
        &mut aligned_targets,
        !first_round_culling,
        cfg.max_target_seqs,
        cfg.toppercent,
        |score| score_matrix.bitscore(score as f64),
    );
    stat.inc(StatValue::TargetHits5, aligned_targets.len() as i64);
    let mut matches = super::gapped_final::align_targets_final_with_block(
        &mut aligned_targets,
        0,
        query_seq,
        query_title,
        query_cbs,
        source_query_len,
        0.0,
        flags,
        // Source declares COORDS independently of the actual NONE-valued
        // exhaustive pass. gapped_final intentionally copies those initialized
        // DummyRowCounter HSPs for this coordinate-only fast path. The SWIPE
        // seed list is empty, so max_target_seqs >= seed-list size is true.
        if cfg.anchored_swipe
            || (cfg.sensitivity <= Sensitivity::Shapes30x10
                && output_hsp_values.only(HspValues::COORDS)
                && cfg.toppercent.is_none())
        {
            HspValues::COORDS
        } else {
            HspValues::NONE
        },
        first_round_culling,
        ExtensionMode::Full,
        stat,
        cfg,
        score_matrix,
        output_hsp_values,
        Some(target_block),
    );
    if add_self_aln(cfg) && !matches.iter().any(|m| m.target_block_id == query_id) {
        matches.push(Match::self_match(query_id, query_seq[0]));
    }
    culling_matches(&mut matches, cfg.max_target_seqs, cfg.toppercent, |score| {
        score_matrix.bitscore(score as f64)
    });
    matches
}

fn extend_seed_hit_list_with_block<F1, F2>(
    query_id: BlockId,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    mut target_block: TargetBlockAccess<'_>,
    stat: &mut Statistics,
    flags: Flags,
    seed_hit_list: &mut SeedHitList,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
{
    if cfg.log_query || (flags.any(Flags::PARALLEL) && !cfg.swipe_all) {
        if let Ok(mut stream) = crate::util::log_stream::log_stream().lock() {
            let _ = stream.write_bytes(b"Query=");
            let _ = stream.write_bytes(query_title.as_ref());
            let _ = stream.write(format!(" Hits={}\n", seed_hit_list.seed_hits.data_size()));
        }
    }
    const UNIFIED_TARGET_LEN: u32 = 50;
    let query_len = if cfg.query_translated {
        query_seq.iter().map(|query| query.len()).max().unwrap_or(0) as u32
    } else {
        query_seq.first().map_or(0, |query| query.len()) as u32
    };
    let target_count = seed_hit_list.target_block_ids.len();

    if mode == ExtensionMode::None {
        seed_hit_list.target_scores.sort();
        let mut matches = seed_only_matches(
            seed_hit_list,
            source_query_len as u32,
            Some(target_block.block().seqs()),
            None,
            cfg.max_hsps,
            cfg.max_target_seqs,
            cfg.toppercent,
            |score| score_matrix.bitscore(score as f64),
        );
        if !cfg.query_translated {
            // Hsp::set_begin/end encode translated source positions. Source's
            // seed-only helper obtains align_mode globally; this adapter has
            // the explicit mode and must retain protein residue coordinates.
            for target in &mut matches {
                for hsp in &mut target.hsps {
                    hsp.query_source_range = hsp.query_range;
                }
            }
        }
        return matches;
    }

    if cfg.swipe_all {
        if cfg.lazy_masking {
            let masked = target_block.mask_all_for_swipe(
                cfg.target_masking,
                score_matrix,
                cfg.tantan_min_mask_prob,
                cfg.tantan_masker.as_deref(),
            );
            stat.inc(StatValue::MaskedLazy, masked as i64);
        }
        return extend_full_db(
            query_id,
            query_seq,
            query_title,
            source_query_len,
            query_cbs,
            target_block.block(),
            stat,
            flags,
            cfg,
            score_matrix,
            output_hsp_values,
        );
    }

    if target_count == 0 {
        let mut matches = Vec::new();
        if add_self_aln(cfg) {
            matches.push(Match::self_match(query_id, query_seq[0]));
        }
        return matches;
    }

    let self_aln_score = if target_block.block().has_self_aln() {
        target_block.block().self_aln_score(query_id as i64)
    } else {
        0.0
    };

    let chunk_size = ranking_chunk_size(
        target_count as i64,
        target_block.block().seqs().letters() as i64,
        cfg.max_target_seqs,
        cfg,
    )
    .max(1) as usize;

    let mut i0 = 0usize;
    let mut i1 = chunk_size.min(seed_hit_list.target_scores.len());
    if cfg.toppercent.is_none()
        && cfg.min_bit_score == 0.0
        && (i1 - i0) < cfg.max_target_seqs as usize
        && (cfg.ext_chunk_size == 0 || cfg.lin_stage1_query)
    {
        while i1 < seed_hit_list.target_scores.len()
            && score_matrix.evalue(
                seed_hit_list.target_scores[i1].score as i32,
                query_len,
                UNIFIED_TARGET_LEN,
            ) <= cfg.max_evalue
        {
            i1 += 16.min(seed_hit_list.target_scores.len() - i1);
        }
    }

    let first_round = if cfg.anchored_swipe
        || (cfg.sensitivity <= Sensitivity::Shapes30x10
            && output_hsp_values.only(HspValues::COORDS)
            && cfg.toppercent.is_none()
            && cfg.max_target_seqs as usize >= seed_hit_list.target_scores.len())
    {
        HspValues::COORDS
    } else {
        HspValues::NONE
    };
    let first_round_culling = !have_filters(cfg) || cfg.toppercent.is_some();
    let mut tail_score = 0i32;
    let mut seed_hits_chunk = FlatArray::new();
    let mut target_block_ids_chunk = Vec::new();
    let mut matches = Vec::new();
    while i0 < seed_hit_list.target_scores.len() {
        let mut aligned_targets = Vec::new();
        let mut new_hits;
        let mut round_new_hits: bool;

        loop {
            let current_chunk_size = i1 - i0;
            let multi_chunk = current_chunk_size < seed_hit_list.target_scores.len();
            if multi_chunk {
                target_block_ids_chunk.clear();
                seed_hits_chunk.clear();
                let data_size: u64 = seed_hit_list.target_scores[i0..i1]
                    .iter()
                    .map(|s| seed_hit_list.seed_hits.count(s.target as u64))
                    .sum();
                seed_hits_chunk.reserve(current_chunk_size as u64, data_size);
                target_block_ids_chunk.reserve(current_chunk_size);
                for target_score in &seed_hit_list.target_scores[i0..i1] {
                    target_block_ids_chunk
                        .push(seed_hit_list.target_block_ids[target_score.target as usize]);
                    seed_hits_chunk
                        .push_back(seed_hit_list.seed_hits.range(target_score.target as u64));
                }
            }

            let current_target_block_ids = if multi_chunk {
                &target_block_ids_chunk
            } else {
                &seed_hit_list.target_block_ids
            };
            if cfg.lazy_masking && cfg.global_ranking_targets == 0 {
                let masked = target_block.lazy_masking(
                    current_target_block_ids,
                    cfg.target_masking,
                    score_matrix,
                    cfg.tantan_min_mask_prob,
                    cfg.tantan_masker.as_deref(),
                );
                stat.inc(StatValue::MaskedLazy, masked as i64);
            }

            let v = extend_chunk_bytes(
                query_seq,
                Some(query_title.as_ref()),
                source_query_len,
                query_cbs,
                query_comp,
                if multi_chunk {
                    &seed_hits_chunk
                } else {
                    &seed_hit_list.seed_hits
                },
                current_target_block_ids,
                target_block.block(),
                stat,
                flags,
                first_round,
                mode,
                cfg,
                ungapped_cfg,
                score_matrix,
                cutoff_gapped1_new,
                cutoff_gapped2_new,
                gap_open,
                gap_extend,
                gapped_filter_diag_score,
                gapped_filter_window,
            );

            stat.inc(StatValue::TargetHits4, v.len() as i64);
            new_hits = !v.is_empty();
            round_new_hits = new_hits;
            if multi_chunk {
                new_hits = append_hits_targets(
                    &mut aligned_targets,
                    v,
                    first_round_culling,
                    cfg.max_target_seqs,
                    cfg.toppercent,
                    |score| score_matrix.bitscore(score as f64),
                );
            } else {
                aligned_targets = v;
            }
            i0 = i1;
            i1 += chunk_size.min(seed_hit_list.target_scores.len() - i1);
            let previous_tail_score = tail_score;
            if new_hits && i1 > 0 {
                tail_score = seed_hit_list.target_scores[i1 - 1].score as i32;
            }
            if i0 >= seed_hit_list.target_scores.len()
                || ranking_terminate(
                    new_hits,
                    previous_tail_score,
                    seed_hit_list.target_scores[i1.saturating_sub(1)].score as i32,
                    i1 as i64,
                    aligned_targets.len() as i64,
                    cfg,
                    score_matrix,
                )
            {
                break;
            }
        }

        culling_targets(
            &mut aligned_targets,
            !first_round_culling,
            cfg.max_target_seqs,
            cfg.toppercent,
            |score| score_matrix.bitscore(score as f64),
        );
        stat.inc(StatValue::TargetHits5, aligned_targets.len() as i64);

        let mut round_matches = super::gapped_final::align_targets_final_with_block(
            &mut aligned_targets,
            matches.len() as i64,
            query_seq,
            query_title,
            query_cbs,
            source_query_len,
            self_aln_score,
            flags,
            first_round,
            first_round_culling,
            mode,
            stat,
            cfg,
            score_matrix,
            output_hsp_values,
            Some(target_block.block()),
        );
        matches.append(&mut round_matches);

        if cfg.toppercent.is_some()
            || matches.len() as i64 >= cfg.max_target_seqs
            || i0 >= seed_hit_list.target_scores.len()
            || !round_new_hits
            || (cfg.mapany && !matches.is_empty())
        {
            break;
        }
    }

    if add_self_aln(cfg) && !matches.iter().any(|m| m.target_block_id == query_id) {
        matches.push(Match::self_match(query_id, &query_seq[0]));
    }
    culling_matches(&mut matches, cfg.max_target_seqs, cfg.toppercent, |score| {
        score_matrix.bitscore(score as f64)
    });
    matches
}

/// Matches C++ `extend(BlockId, const Search::Config&, Statistics&, DP::Flags, SeedHitList&)`.
pub fn extend_seed_hit_list<F1, F2>(
    query_id: BlockId,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    target_block: &Block,
    stat: &mut Statistics,
    flags: Flags,
    seed_hit_list: &mut SeedHitList,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
{
    extend_seed_hit_list_with_block(
        query_id,
        query_seq,
        query_title,
        source_query_len,
        query_cbs,
        query_comp,
        TargetBlockAccess::Shared(target_block),
        stat,
        flags,
        seed_hit_list,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        output_hsp_values,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
    )
}

/// Matches C++ `extend(BlockId, const Search::Config&, Statistics&, DP::Flags, SeedHitList&)`.
pub fn extend_seed_hit_list_mut<F1, F2>(
    query_id: BlockId,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    target_block: &mut Block,
    stat: &mut Statistics,
    flags: Flags,
    seed_hit_list: &mut SeedHitList,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
{
    extend_seed_hit_list_with_block(
        query_id,
        query_seq,
        query_title,
        source_query_len,
        query_cbs,
        query_comp,
        TargetBlockAccess::Mutable(target_block),
        stat,
        flags,
        seed_hit_list,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        output_hsp_values,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
    )
}

/// Matches C++ `extend(BlockId, Search::Hit*, Search::Hit*, ...)`.
/// Hit arrays above this many entries are freed once `load_hits` has copied
/// them into the seed hit list.
const RELEASE_LOADED_HITS: usize = 1 << 16;

fn extend_with_block<F1, F2, G>(
    query_id: BlockId,
    hits: &mut Vec<Hit>,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    target_block: TargetBlockAccess<'_>,
    stat: &mut Statistics,
    flags: Flags,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
    global_ranking_cb: Option<G>,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
    G: FnOnce(BlockId, &SeedHitList) -> Vec<Match>,
{
    let mut diagnostic_timer = crate::util::log_stream::TaskTimer::with_msg(
        "Loading seed hits",
        if flags.any(Flags::PARALLEL) {
            cfg.target_parallel_verbosity
        } else {
            u32::MAX
        },
    );
    let mut list = load_hits(hits, target_block.block().seqs(), cfg.query_contexts as u32);
    // The hits are not read after loading. Release a large array so it is not
    // resident next to the seed hit list for the rest of the extension; a
    // small one keeps its capacity for the caller's reuse.
    if hits.capacity() > RELEASE_LOADED_HITS {
        *hits = Vec::new();
    } else {
        hits.clear();
    }
    diagnostic_timer.finish();
    stat.inc(StatValue::TargetHits0, list.target_block_ids.len() as i64);

    let target_count = list.target_block_ids.len() as i64;
    if target_count == 0 && !cfg.swipe_all {
        if mode == ExtensionMode::None {
            return Vec::new();
        }
        if add_self_aln(cfg) {
            return vec![Match::self_match(query_id, &query_seq[0])];
        }
        return Vec::new();
    }

    let chunk_size = ranking_chunk_size(
        target_count,
        target_block.block().seqs().letters() as i64,
        cfg.max_target_seqs,
        cfg,
    );
    if chunk_size < target_count || cfg.global_ranking_targets > 0 {
        list.target_scores.sort();
        if cfg.global_ranking_targets > 0 {
            if let Some(global_ranking_cb) = global_ranking_cb {
                return global_ranking_cb(query_id, &list);
            }
            return global_ranking::ranking_list(
                query_id,
                &mut list.target_scores,
                &list.target_block_ids,
                &list.seed_hits,
                query_seq.first().copied(),
                Some(target_block.block()),
                cfg.global_ranking_targets,
                cfg.ungapped_window,
                score_matrix,
            );
        }
    }

    extend_seed_hit_list_with_block(
        query_id,
        query_seq,
        query_title,
        source_query_len,
        query_cbs,
        query_comp,
        target_block,
        stat,
        flags,
        &mut list,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        output_hsp_values,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
    )
}

/// Matches C++ `extend(BlockId, Search::Hit*, Search::Hit*, ...)`.
pub fn extend<F1, F2, G>(
    query_id: BlockId,
    hits: &mut Vec<Hit>,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    target_block: &Block,
    stat: &mut Statistics,
    flags: Flags,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
    global_ranking_cb: Option<G>,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
    G: FnOnce(BlockId, &SeedHitList) -> Vec<Match>,
{
    extend_with_block(
        query_id,
        hits,
        query_seq,
        query_title,
        source_query_len,
        query_cbs,
        query_comp,
        TargetBlockAccess::Shared(target_block),
        stat,
        flags,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        output_hsp_values,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
        global_ranking_cb,
    )
}

/// Matches C++ `extend(BlockId, Search::Hit*, Search::Hit*, ...)`.
pub fn extend_mut<F1, F2, G>(
    query_id: BlockId,
    hits: &mut Vec<Hit>,
    query_seq: &[&[Letter]],
    query_title: &(impl AsRef<[u8]> + ?Sized),
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    target_block: &mut Block,
    stat: &mut Statistics,
    flags: Flags,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    output_hsp_values: HspValues,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
    global_ranking_cb: Option<G>,
) -> Vec<Match>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
    G: FnOnce(BlockId, &SeedHitList) -> Vec<Match>,
{
    extend_with_block(
        query_id,
        hits,
        query_seq,
        query_title,
        source_query_len,
        query_cbs,
        query_comp,
        TargetBlockAccess::Mutable(target_block),
        stat,
        flags,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        output_hsp_values,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
        global_ranking_cb,
    )
}

/// Matches C++ `Extension::band`.
pub fn band(len: i32, mode: ExtensionMode, padding: i32) -> i32 {
    if padding > 0 {
        return padding;
    }
    if mode == ExtensionMode::BandedFast {
        if len < 50 {
            12
        } else if len < 100 {
            16
        } else if len < 250 {
            30
        } else if len < 350 {
            40
        } else {
            64
        }
    } else if len < 50 {
        15
    } else if len < 100 {
        20
    } else if len < 150 {
        30
    } else if len < 200 {
        50
    } else if len < 250 {
        60
    } else if len < 350 {
        100
    } else if len < 500 {
        120
    } else {
        150
    }
}

/// Matches C++ `hsp_band`.
pub fn hsp_band(
    base_band: i32,
    qlen: i32,
    tlen: i32,
    hsp: &ApproxHsp,
    narrow_band_cov: f64,
    narrow_band_factor: f64,
) -> i32 {
    if narrow_band_cov == 0.0 {
        return base_band;
    }
    if hsp.query_range.length() as f64 / qlen as f64 >= narrow_band_cov
        || hsp.subject_range.length() as f64 / tlen as f64 >= narrow_band_cov
    {
        ((hsp.d_max - hsp.d_min) as f64 * narrow_band_factor) as i32
    } else {
        base_band
    }
}

/// Matches C++ `add_dp_targets`.
pub fn add_dp_targets(
    target: &crate::align::ungapped::WorkTarget,
    target_idx: BlockId,
    matrix: Option<Arc<TargetMatrix>>,
    query_seq: &[&[Letter]],
    dp_targets: &mut [Targets; MAX_CONTEXT as usize],
    hsp_values: HspValues,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
) {
    let slen = target.seq.len() as i32;
    let score_width = matrix
        .as_deref()
        .map(TargetMatrix::score_width)
        .unwrap_or(0);
    // Upstream computes the base band once, from the frame-0 query length
    // (`Extension::band(query_seq->length(), mode)`, gapped_score.cpp:127),
    // and uses it for every frame; only `hsp_band` sees the per-frame length.
    let base_band = band(query_seq[0].len() as i32, mode, cfg.padding);
    for frame in 0..cfg.query_contexts {
        let qlen = query_seq[frame].len() as i32;
        if mode == ExtensionMode::Full {
            if target.ungapped_score[frame] == 0 {
                continue;
            }
            let b = swipe_bin(
                hsp_values,
                qlen,
                0,
                target.ungapped_score[frame],
                qlen as i64 * slen as i64,
                score_width,
                0,
                cfg.cutoff_score_8bit,
                cfg.max_swipe_dp,
                cfg.approx_backtrace,
            );
            let mut dp = DpTarget::new(
                target.seq.clone(),
                slen,
                0,
                0,
                target_idx as i64,
                qlen,
                CarryOver::default(),
                DpAnchor::default(),
            );
            if let Some(matrix) = matrix.clone() {
                dp = dp.with_matrix(matrix, cfg.cbs_matrix_scale);
            }
            dp_targets[frame][b].push_back(dp);
            continue;
        }
        if target.hsp[frame].is_empty() {
            continue;
        }

        let mut d0 = i32::MAX;
        let mut d1 = i32::MIN;
        let mut score = 0;
        let mut anchor = Anchor::default();

        for hsp in &target.hsp[frame] {
            let b = hsp_band(
                base_band,
                qlen,
                slen,
                hsp,
                cfg.narrow_band_cov,
                cfg.narrow_band_factor,
            );
            let b0 = (hsp.d_min - b).max(-(slen - 1));
            let b1 = (hsp.d_max + 1 + b).min(qlen);
            let overlap = crate::util::interval::Interval::new(d0, d1)
                .intersect(&crate::util::interval::Interval::new(b0, b1))
                .length() as f64;
            if d0 != i32::MAX
                && ((overlap / (d1 - d0) as f64 > cfg.min_band_overlap)
                    || (overlap / (b1 - b0) as f64 > cfg.min_band_overlap))
                && !cfg.anchored_swipe
            {
                d0 = d0.min(b0);
                d1 = d1.max(b1);
                score = score.max(hsp.score);
                if hsp.max_diag.segment.score > anchor.segment.score {
                    anchor = hsp.max_diag.clone();
                }
            } else {
                if d0 != i32::MAX {
                    let dp_size =
                        DpTarget::banded_cols(qlen, slen, d0, d1) as i64 * (d1 - d0) as i64;
                    let bin = swipe_bin(
                        hsp_values,
                        d1 - d0,
                        0,
                        score,
                        dp_size,
                        score_width,
                        0,
                        cfg.cutoff_score_8bit,
                        cfg.max_swipe_dp,
                        cfg.approx_backtrace,
                    );
                    let mut dp = DpTarget::new(
                        target.seq.clone(),
                        slen,
                        d0,
                        d1,
                        target_idx as i64,
                        qlen,
                        CarryOver::default(),
                        DpAnchor {
                            query_begin: anchor.segment.i,
                            query_end: anchor.segment.query_end(),
                            subject_begin: anchor.segment.j,
                            subject_end: anchor.segment.subject_end(),
                            d_min_left: anchor.d_min_left,
                            d_max_left: anchor.d_max_left,
                            d_min_right: anchor.d_min_right,
                            d_max_right: anchor.d_max_right,
                            prefix_score: anchor.prefix_score,
                            score: anchor.segment.score,
                        },
                    );
                    if let Some(matrix) = matrix.clone() {
                        dp = dp.with_matrix(matrix, cfg.cbs_matrix_scale);
                    }
                    dp_targets[frame][bin].push_back(dp);
                }
                d0 = b0;
                d1 = b1;
                score = hsp.score;
                anchor = hsp.max_diag.clone();
            }
        }
        let dp_size = DpTarget::banded_cols(qlen, slen, d0, d1) as i64 * (d1 - d0) as i64;
        let bin = swipe_bin(
            hsp_values,
            d1 - d0,
            0,
            score,
            dp_size,
            score_width,
            0,
            cfg.cutoff_score_8bit,
            cfg.max_swipe_dp,
            cfg.approx_backtrace,
        );
        let mut dp = DpTarget::new(
            target.seq.clone(),
            slen,
            d0,
            d1,
            target_idx as i64,
            qlen,
            CarryOver::default(),
            DpAnchor {
                query_begin: anchor.segment.i,
                query_end: anchor.segment.query_end(),
                subject_begin: anchor.segment.j,
                subject_end: anchor.segment.subject_end(),
                d_min_left: anchor.d_min_left,
                d_max_left: anchor.d_max_left,
                d_min_right: anchor.d_min_right,
                d_max_right: anchor.d_max_right,
                prefix_score: anchor.prefix_score,
                score: anchor.segment.score,
            },
        );
        if let Some(matrix) = matrix.clone() {
            dp = dp.with_matrix(matrix, cfg.cbs_matrix_scale);
        }
        dp_targets[frame][bin].push_back(dp);
    }
}

/// Matches C++ `align(vector<WorkTarget>&, const Sequence*, ...)` in `gapped_score.cpp`.
pub fn align_work_targets_bytes(
    targets: &mut Vec<crate::align::ungapped::WorkTarget>,
    query_seq: &[&[Letter]],
    query_id: Option<&[u8]>,
    query_cbs: &[Vec<i8>],
    source_query_len: i32,
    mut flags: Flags,
    hsp_values: HspValues,
    mode: ExtensionMode,
    stat: &mut Statistics,
    cfg: &GappedScoreConfig,
    score_matrix: &ScoreMatrix,
) -> Vec<Target> {
    let mut dp_targets: [Targets; MAX_CONTEXT as usize] =
        std::array::from_fn(|_| make_dp_targets());
    let mut r = Vec::new();
    if targets.is_empty() {
        return r;
    }
    let swipe_statistics = Arc::new(Mutex::new(Statistics::new()));
    r.reserve(targets.len());
    let mut cbs_targets = 0;

    for i in 0..targets.len() {
        let matrix = targets[i].matrix.clone();
        if targets[i].done {
            let mut target = Target::from_shared(
                targets[i].block_id,
                std::mem::take(&mut targets[i].seq),
                targets[i].ungapped_score[0],
                matrix,
            );
            debug_assert_eq!(targets[i].hsp[0].len(), 1);
            debug_assert_eq!(cfg.query_contexts, 1);
            let frame = targets[i].hsp[0][0].frame as usize;
            target.add_approx_hit(
                &targets[i].hsp[0][0],
                query_seq[frame].len() as i32,
                score_matrix,
            );
            r.push(target);
        } else {
            add_dp_targets(
                &targets[i],
                i as BlockId,
                matrix.clone(),
                query_seq,
                &mut dp_targets,
                hsp_values,
                mode,
                cfg,
            );
            r.push(Target::from_shared(
                targets[i].block_id,
                std::mem::take(&mut targets[i].seq),
                targets[i].ungapped_score[0],
                matrix,
            ));
        }
        if targets[i].matrix.is_some() {
            cbs_targets += 1;
        }
    }
    stat.inc(StatValue::TargetHits3Cbs, cbs_targets);

    if mode == ExtensionMode::Full {
        flags = flags | Flags::FULL_MATRIX;
    }
    if mode == ExtensionMode::Global {
        flags = flags | Flags::SEMI_GLOBAL;
    }

    for frame in 0..cfg.query_contexts {
        let n: i64 = dp_targets[frame].iter().map(|v| v.size()).sum();
        if n == 0 {
            continue;
        }
        let cbs = if cfg.comp_based_stats_hauser {
            query_cbs.get(frame).map(Vec::as_slice)
        } else {
            None
        };
        let hsps = if cfg.anchored_swipe {
            let mut acfg = AnchoredSwipeConfig::new(&query_seq[frame], score_matrix);
            acfg.cbs_matrix_scale = cfg.cbs_matrix_scale;
            acfg.matrix_adjust_tolerance = cfg.matrix_adjust_tolerance;
            acfg.matrix_adjust_max_iterations = cfg.matrix_adjust_max_iterations;
            acfg.band_bin = cfg.band_bin;
            acfg.col_bin = cfg.col_bin;
            acfg.query_cbs = cbs;
            acfg.swipe_task_size = cfg.swipe_task_size;
            acfg.rayon_task_pool = cfg.rayon_task_pool;
            acfg.transcript_len_estimate = cfg.transcript_len_estimate;
            acfg.recompute_adjusted = cfg.comp_based_stats_matrix_adjust;
            acfg.sensitivity = cfg.sensitivity;
            acfg.query_cover = cfg.query_cover;
            acfg.subject_cover = cfg.subject_cover;
            acfg.query_or_target_cover = cfg.query_or_target_cover;
            acfg.max_evalue = cfg.max_evalue;
            acfg.statistics = Some(swipe_statistics.clone());
            anchored_swipe(&mut dp_targets[frame], &acfg)
        } else {
            let mut params = Params::new(&query_seq[frame], score_matrix);
            params.query_id_bytes = query_id;
            params.frame = frame as i32;
            params.query_source_len = source_query_len;
            params.query_translated = cfg.query_translated;
            params.composition_bias = cbs;
            params.band_bin = cfg.band_bin;
            params.col_bin = cfg.col_bin;
            params.flags = flags;
            params.v = hsp_values;
            params.cutoff_score_8bit = cfg.cutoff_score_8bit;
            params.max_swipe_dp = cfg.max_swipe_dp;
            params.swipe_task_size = cfg.swipe_task_size;
            params.rayon_task_pool = cfg.rayon_task_pool;
            params.threads_align = cfg.threads_align;
            params.target_parallel_verbosity = cfg.target_parallel_verbosity;
            params.error_sink = cfg.swipe_error.clone();
            params.transcript_len_estimate = cfg.transcript_len_estimate;
            params.approx_backtrace = cfg.approx_backtrace;
            params.max_evalue = cfg.max_evalue;
            params.min_bit_score = cfg.min_bit_score;
            params.query_cover = cfg.query_cover;
            params.subject_cover = cfg.subject_cover;
            params.query_or_target_cover = cfg.query_or_target_cover;
            params.approx_min_id = cfg.approx_min_id;
            params.cbs_matrix_scale = cfg.cbs_matrix_scale;
            params.statistics = Some(swipe_statistics.clone());
            swipe(&dp_targets[frame], &mut params)
        };
        for hsp in hsps {
            let idx = hsp.swipe_target as usize;
            let frame = hsp.frame as usize;
            let score = hsp.score;
            let evalue = hsp.evalue;
            let hsp_frame = hsp.frame;
            let target = &mut r[idx];
            target.hsp[frame].push(hsp);
            if score > target.filter_score {
                target.filter_evalue = evalue;
                target.filter_score = score;
                target.best_context = hsp_frame;
            }
        }
    }
    *stat += &swipe_statistics.lock().unwrap();

    let mut r2 = Vec::with_capacity(r.len());
    for mut target in r {
        if target.filter_evalue != f64::MAX {
            if cfg.max_hsps == 1 || have_coords(hsp_values) {
                target.inner_culling(cfg.max_hsps, cfg.inner_culling_overlap, cfg.query_contexts);
            }
            r2.push(target);
        }
    }
    r2
}

/// Target culling — remove redundant targets based on overlap.
///
/// When multiple targets align to the same query region, this module
/// decides which targets to keep based on score and coverage overlap.
pub struct TargetCulling {
    /// Overlap fraction threshold for considering targets redundant.
    pub overlap_threshold: f64,
}

impl TargetCulling {
    pub fn new(overlap_threshold: f64) -> Self {
        TargetCulling { overlap_threshold }
    }

    /// Apply culling to a list of matches, keeping only non-redundant ones.
    /// Matches should be pre-sorted by score (best first).
    pub fn cull(&self, matches: &mut Vec<Match>) {
        if matches.is_empty() {
            return;
        }

        // Keep track of which matches to retain
        let mut keep = vec![true; matches.len()];

        for i in 0..matches.len() {
            if !keep[i] {
                continue;
            }
            for j in (i + 1)..matches.len() {
                if !keep[j] {
                    continue;
                }
                // Check if match j is dominated by match i
                if self.is_dominated(&matches[i], &matches[j]) {
                    keep[j] = false;
                }
            }
        }

        let mut write_idx = 0;
        for (read_idx, &should_keep) in keep.iter().enumerate() {
            if should_keep {
                if write_idx != read_idx {
                    matches.swap(write_idx, read_idx);
                }
                write_idx += 1;
            }
        }
        matches.truncate(write_idx);
    }

    /// Check if target b is dominated by target a (a has higher score and overlapping HSPs).
    fn is_dominated(&self, a: &Match, b: &Match) -> bool {
        if a.top_score() <= b.top_score() {
            return false;
        }

        for hsp_b in &b.hsps {
            let mut is_covered = false;
            for hsp_a in &a.hsps {
                let overlap = hsp_a.subject_range.overlap_factor(&hsp_b.subject_range);
                if overlap >= self.overlap_threshold {
                    is_covered = true;
                    break;
                }
            }
            if !is_covered {
                return false;
            }
        }
        true
    }
}

/// Apply max-target-seqs filtering.
pub fn apply_max_target_seqs(matches: &mut Vec<Match>, max_targets: usize) {
    if matches.len() > max_targets {
        matches.truncate(max_targets);
    }
}

/// Apply top-percent filtering: keep matches within `top_percent` of the best score.
pub fn apply_top_percent(matches: &mut Vec<Match>, top_percent: f64) {
    if matches.is_empty() {
        return;
    }
    let top_score = matches[0].top_score() as f64;
    let cutoff = top_score * (1.0 - top_percent / 100.0);
    matches.retain(|m| m.top_score() as f64 >= cutoff);
}

/// Matches C++ `output_range()` for `Match` ranges.
pub fn output_range_matches<F>(
    matches: &[Match],
    max_target_seqs: i64,
    toppercent: Option<f64>,
    bitscore: F,
) -> usize
where
    F: FnMut(i32) -> f64,
{
    super::culling::output_range_matches(matches, max_target_seqs, toppercent, bitscore)
}

/// Matches C++ `culling(std::vector<Match>&, const Search::Config&)`.
pub fn culling_matches<F>(
    matches: &mut Vec<Match>,
    max_target_seqs: i64,
    toppercent: Option<f64>,
    bitscore: F,
) where
    F: FnMut(i32) -> f64,
{
    super::culling::culling_matches(matches, max_target_seqs, toppercent, bitscore);
}

/// Matches C++ `culling(std::vector<Match>&, ..., sort_only)`.
pub fn culling_matches_with_sort_only<F>(
    matches: &mut Vec<Match>,
    sort_only: bool,
    max_target_seqs: i64,
    toppercent: Option<f64>,
    bitscore: F,
) where
    F: FnMut(i32) -> f64,
{
    super::culling::culling_matches_with_sort_only(
        matches,
        sort_only,
        max_target_seqs,
        toppercent,
        bitscore,
    );
}

/// Matches C++ `append_hits(vector<Match>&, begin, end, bool, const Search::Config&)`.
pub fn append_hits_matches<F>(
    targets: &mut Vec<Match>,
    hits: Vec<Match>,
    with_culling: bool,
    max_target_seqs: i64,
    toppercent: Option<f64>,
    bitscore: F,
) -> bool
where
    F: FnMut(i32) -> f64,
{
    super::culling::append_hits_matches(
        targets,
        hits,
        with_culling,
        max_target_seqs,
        toppercent,
        bitscore,
    )
}

/// Matches C++ `filter_hsp(...)` without optional MCL cluster-threshold evaluation.
pub fn filter_hsp(
    hsp: &Hsp,
    source_query_len: u32,
    query_title: &str,
    subject_len: u32,
    subject_title: Option<&str>,
    query_seq: &[Letter],
    subject_seq: &[Letter],
    min_id: f64,
    approx_min_id: f64,
    query_cover: f64,
    subject_cover: f64,
    query_or_target_cover: f64,
    no_self_hits: bool,
) -> bool {
    super::culling::filter_hsp(
        hsp,
        source_query_len,
        query_title,
        subject_len,
        subject_title,
        query_seq,
        subject_seq,
        min_id,
        approx_min_id,
        query_cover,
        subject_cover,
        query_or_target_cover,
        no_self_hits,
    )
}

/// Matches C++ `Match::apply_filters(...)` for an already materialized target sequence.
pub fn match_apply_filters(
    m: &mut Match,
    source_query_len: u32,
    query_title: &str,
    query_seq: &[Letter],
    subject_len: u32,
    subject_title: Option<&str>,
    subject_seq: &[Letter],
    min_id: f64,
    approx_min_id: f64,
    query_cover: f64,
    subject_cover: f64,
    query_or_target_cover: f64,
    no_self_hits: bool,
) {
    super::culling::match_apply_filters(
        m,
        source_query_len,
        query_title,
        query_seq,
        subject_len,
        subject_title,
        subject_seq,
        min_id,
        approx_min_id,
        query_cover,
        subject_cover,
        query_or_target_cover,
        no_self_hits,
    );
}

/// Matches C++ `apply_filters(vector<Match>::iterator, vector<Match>::iterator, ...)`.
pub fn apply_filters_matches(
    matches: &mut [Match],
    source_query_len: u32,
    query_title: &str,
    query_seq: &[Letter],
    subject_len: u32,
    subject_title: Option<&str>,
    subject_seq: &[Letter],
    min_id: f64,
    approx_min_id: f64,
    query_cover: f64,
    subject_cover: f64,
    query_or_target_cover: f64,
    no_self_hits: bool,
) {
    super::culling::apply_filters_matches(
        matches,
        source_query_len,
        query_title,
        query_seq,
        subject_len,
        subject_title,
        subject_seq,
        min_id,
        approx_min_id,
        query_cover,
        subject_cover,
        query_or_target_cover,
        no_self_hits,
    );
}

pub fn extend_chunk<F1, F2>(
    query_seq: &[&[Letter]],
    query_id: Option<&str>,
    source_query_len: i32,
    query_cbs: &[Vec<i8>],
    query_comp: &[f64; TRUE_AA as usize],
    seed_hits: &FlatArray<SeedHit>,
    target_block_ids: &[BlockId],
    target_block: &Block,
    stat: &mut Statistics,
    flags: Flags,
    hsp_values: HspValues,
    mode: ExtensionMode,
    cfg: &GappedScoreConfig,
    ungapped_cfg: &UngappedStageConfig,
    score_matrix: &ScoreMatrix,
    cutoff_gapped1_new: F1,
    cutoff_gapped2_new: F2,
    gap_open: i32,
    gap_extend: i32,
    gapped_filter_diag_score: i32,
    gapped_filter_window: i32,
) -> Vec<Target>
where
    F1: Fn(i32, i32) -> i32 + Copy,
    F2: Fn(i32, i32) -> i32 + Copy,
{
    extend_chunk_bytes(
        query_seq,
        query_id.map(str::as_bytes),
        source_query_len,
        query_cbs,
        query_comp,
        seed_hits,
        target_block_ids,
        target_block,
        stat,
        flags,
        hsp_values,
        mode,
        cfg,
        ungapped_cfg,
        score_matrix,
        cutoff_gapped1_new,
        cutoff_gapped2_new,
        gap_open,
        gap_extend,
        gapped_filter_diag_score,
        gapped_filter_window,
    )
}

pub fn align_work_targets(
    targets: &mut Vec<crate::align::ungapped::WorkTarget>,
    query_seq: &[&[Letter]],
    query_id: Option<&str>,
    query_cbs: &[Vec<i8>],
    source_query_len: i32,
    flags: Flags,
    hsp_values: HspValues,
    mode: ExtensionMode,
    stat: &mut Statistics,
    cfg: &GappedScoreConfig,
    score_matrix: &ScoreMatrix,
) -> Vec<Target> {
    align_work_targets_bytes(
        targets,
        query_seq,
        query_id.map(str::as_bytes),
        query_cbs,
        source_query_len,
        flags,
        hsp_values,
        mode,
        stat,
        cfg,
        score_matrix,
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::hsp::Hsp;
    use crate::basic::value::{Score, SequenceType};
    use crate::dp::ungapped::DiagonalSegment;
    use crate::stats::score_matrix::ScoreMatrix;
    use crate::util::hsp::Anchor;
    use crate::util::interval::Interval;

    fn make_match(block_id: u32, score: Score, subject_range: (i32, i32)) -> Match {
        let mut m = Match::new(block_id, block_id as u64);
        let mut hsp = Hsp::new();
        hsp.score = score;
        hsp.evalue = 1.0 / score as f64;
        hsp.length = 100;
        hsp.identities = score.min(100);
        hsp.query_source_range = Interval::new(subject_range.0, subject_range.1);
        hsp.subject_range = Interval::new(subject_range.0, subject_range.1);
        m.hsps.push(hsp);
        // Mirror what `match_inner_culling` does in production: cache the
        // best HSP's (score, evalue) into `filter_score`/`filter_evalue`,
        // since downstream culling now reads those fields directly.
        if let Some(best) = m.hsps.first() {
            m.filter_score = best.score;
            m.filter_evalue = best.evalue;
        }
        m
    }

    fn make_target(block_id: BlockId, score: Score, evalue: f64) -> Target {
        let mut t = Target::new(block_id, &[0, 1, 2, 3, 4, 5], score, None);
        let mut hsp = Hsp::new();
        hsp.score = score;
        hsp.evalue = evalue;
        hsp.frame = 0;
        hsp.length = 10;
        hsp.identities = 10;
        hsp.query_source_range = Interval::new(0, 10);
        hsp.query_range = Interval::new(0, 10);
        hsp.subject_range = Interval::new(0, 10);
        t.add_hit(hsp);
        t
    }

    #[test]
    fn test_max_target_seqs() {
        let mut matches = vec![
            make_match(0, 100, (0, 50)),
            make_match(1, 90, (0, 50)),
            make_match(2, 80, (0, 50)),
        ];
        apply_max_target_seqs(&mut matches, 2);
        assert_eq!(matches.len(), 2);
    }

    #[test]
    fn test_top_percent() {
        let mut matches = vec![
            make_match(0, 100, (0, 50)),
            make_match(1, 95, (0, 50)),
            make_match(2, 50, (0, 50)),
        ];
        apply_top_percent(&mut matches, 10.0);
        assert_eq!(matches.len(), 2);
    }

    #[test]
    fn test_inner_hsp_culling() {
        let mut a = Hsp::new();
        a.score = 100;
        a.query_source_range = Interval::new(0, 100);
        a.subject_range = Interval::new(0, 100);
        let mut b = Hsp::new();
        b.score = 90;
        b.query_source_range = Interval::new(10, 90);
        b.subject_range = Interval::new(10, 90);
        let mut c = Hsp::new();
        c.score = 80;
        c.query_source_range = Interval::new(200, 260);
        c.subject_range = Interval::new(200, 260);
        let mut hsps = vec![c, b, a];
        inner_hsp_culling(&mut hsps, 0, 70.0);
        assert_eq!(hsps.len(), 2);
        assert_eq!(hsps[0].score, 100);
        assert_eq!(hsps[1].score, 80);
    }

    #[test]
    fn test_culling_matches_evalue_and_toppercent() {
        let mut a = make_match(0, 100, (0, 50));
        a.hsps[0].evalue = 1.0e-20;
        let mut b = make_match(1, 95, (0, 50));
        b.hsps[0].evalue = 1.0e-10;
        let mut c = make_match(2, 50, (0, 50));
        c.hsps[0].evalue = 1.0e-5;
        let mut matches = vec![c.clone(), b.clone(), a.clone()];
        culling_matches(&mut matches, 2, None, |score| score as f64);
        assert_eq!(matches.len(), 2);
        assert_eq!(matches[0].target_block_id, 0);
        assert_eq!(matches[1].target_block_id, 1);

        let mut matches = vec![c, b, a];
        culling_matches(&mut matches, 10, Some(10.0), |score| score as f64);
        assert_eq!(matches.len(), 2);
        assert_eq!(matches[0].target_block_id, 0);
        assert_eq!(matches[1].target_block_id, 1);
    }

    #[test]
    fn test_append_hits_matches() {
        let mut a = make_match(0, 100, (0, 50));
        a.hsps[0].evalue = 1.0e-20;
        let mut b = make_match(1, 90, (0, 50));
        b.hsps[0].evalue = 1.0e-10;
        let mut targets = vec![a, b];
        let mut c = make_match(2, 80, (0, 50));
        c.hsps[0].evalue = 1.0e-5;
        assert!(!append_hits_matches(
            &mut targets,
            vec![c],
            true,
            2,
            None,
            |score| score as f64,
        ));
        assert_eq!(targets.len(), 2);

        let mut d = make_match(3, 110, (0, 50));
        d.hsps[0].evalue = 1.0e-30;
        assert!(append_hits_matches(
            &mut targets,
            vec![d],
            true,
            2,
            None,
            |score| score as f64,
        ));
        assert_eq!(targets.len(), 3);
    }

    #[test]
    fn test_filter_hsp_thresholds_and_self_hit() {
        let mut hsp = Hsp::new();
        hsp.score = 80;
        hsp.length = 100;
        hsp.identities = 80;
        hsp.approx_id = 75.0;
        hsp.query_source_range = Interval::new(0, 50);
        hsp.subject_range = Interval::new(0, 60);

        assert!(!filter_hsp(
            &hsp,
            100,
            "q",
            100,
            Some("s"),
            &[1, 2, 3],
            &[1, 2, 4],
            70.0,
            70.0,
            40.0,
            50.0,
            40.0,
            false,
        ));
        assert!(filter_hsp(
            &hsp,
            100,
            "q",
            100,
            Some("s"),
            &[1, 2, 3],
            &[1, 2, 4],
            90.0,
            70.0,
            40.0,
            50.0,
            40.0,
            false,
        ));
        assert!(filter_hsp(
            &hsp,
            100,
            "q",
            100,
            Some("q"),
            &[1, 2, 3],
            &[1, 2, 3],
            70.0,
            70.0,
            40.0,
            50.0,
            40.0,
            true,
        ));
    }

    #[test]
    fn test_apply_filters_matches() {
        let mut keep = make_match(0, 90, (0, 100));
        keep.hsps[0].length = 100;
        keep.hsps[0].identities = 90;
        let mut drop = make_match(1, 50, (0, 100));
        drop.hsps[0].length = 100;
        drop.hsps[0].identities = 50;
        let mut matches = vec![keep, drop];
        apply_filters_matches(
            &mut matches,
            100,
            "q",
            &[0, 1, 2],
            100,
            Some("s"),
            &[0, 1, 3],
            80.0,
            0.0,
            0.0,
            0.0,
            0.0,
            false,
        );
        assert_eq!(matches[0].hsps.len(), 1);
        assert!(matches[1].hsps.is_empty());
    }

    #[test]
    fn test_target_add_hit_and_inner_culling() {
        let mut target = Target::new(7, &[0, 1, 2, 3], 42, None);
        let mut h1 = Hsp::new();
        h1.score = 70;
        h1.evalue = 1.0e-5;
        h1.frame = 0;
        h1.query_source_range = Interval::new(0, 20);
        h1.query_range = Interval::new(0, 20);
        h1.subject_range = Interval::new(0, 20);
        let mut h2 = h1.clone();
        h2.score = 90;
        h2.evalue = 1.0e-9;
        h2.frame = 1;
        target.add_hit(h1);
        target.add_hit(h2);
        assert_eq!(target.filter_score, 90);
        assert_eq!(target.best_context, 1);

        target.inner_culling(1, 70.0, 2);
        assert!(target.hsp[0].is_empty());
        assert_eq!(target.hsp[1].len(), 1);
        assert_eq!(target.hsp[1][0].score, 90);
    }

    #[test]
    fn test_hsp_from_approx_and_target_add_approx_hit() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let approx = ApproxHsp::from_parts(
            -2,
            3,
            55,
            0,
            Interval::new(1, 6),
            Interval::new(2, 7),
            Anchor::new(DiagonalSegment::new(1, 2, 5, 55), -2, 3, -2, 3, 55),
            1.0e-6,
        );
        let hsp = Hsp::from_approx_hsp(&approx, 10, 12, &sm);
        assert!(hsp.backtraced);
        assert_eq!(hsp.score, 55);
        assert_eq!(hsp.length, 5);
        assert_eq!(hsp.identities, 5);
        assert_eq!(hsp.subject_source_range, Interval::new(2, 7));

        let mut target = Target::new(3, &[0, 1, 2, 3, 4, 5, 6], 0, None);
        target.add_approx_hit(&approx, 10, &sm);
        assert!(target.done);
        assert_eq!(target.hsp[0].len(), 1);
        assert_eq!(target.filter_score, 55);
    }

    #[test]
    fn test_culling_and_append_targets() {
        let mut targets = vec![
            make_target(2, 70, 1.0e-4),
            make_target(0, 100, 1.0e-20),
            make_target(1, 90, 1.0e-10),
        ];
        culling_targets(&mut targets, false, 2, None, |score| score as f64);
        assert_eq!(targets.len(), 2);
        assert_eq!(targets[0].block_id, 0);
        assert_eq!(targets[1].block_id, 1);

        let mut low = make_target(4, 60, 1.0e-3);
        assert!(!append_hits_targets(
            &mut targets,
            vec![low.clone()],
            true,
            2,
            None,
            |score| score as f64,
        ));
        low.filter_score = 120;
        low.filter_evalue = 1.0e-30;
        assert!(append_hits_targets(
            &mut targets,
            vec![low],
            true,
            2,
            None,
            |score| score as f64,
        ));
    }

    #[test]
    fn test_band_and_hsp_band_thresholds() {
        assert_eq!(band(20, ExtensionMode::BandedFast, 0), 12);
        assert_eq!(band(120, ExtensionMode::BandedFast, 0), 30);
        assert_eq!(band(120, ExtensionMode::BandedSlow, 0), 30);
        assert_eq!(band(700, ExtensionMode::BandedSlow, 0), 150);
        assert_eq!(band(700, ExtensionMode::BandedSlow, 23), 23);

        let h = ApproxHsp::from_parts(
            -5,
            5,
            40,
            0,
            Interval::new(0, 80),
            Interval::new(0, 20),
            Anchor::default(),
            f64::MAX,
        );
        assert_eq!(hsp_band(50, 100, 100, &h, 0.0, 0.5), 50);
        assert_eq!(hsp_band(50, 100, 100, &h, 0.7, 0.5), 5);
    }

    #[test]
    fn test_add_dp_targets_full_and_banded() {
        let mut work = crate::align::ungapped::WorkTarget {
            block_id: 0,
            seq: vec![0, 1, 2, 3, 4, 5, 6, 7].into(),
            ungapped_score: [0; MAX_CONTEXT as usize],
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix: None,
            done: false,
        };
        work.ungapped_score[0] = 33;
        let mut dp_targets: [Targets; MAX_CONTEXT as usize] =
            std::array::from_fn(|_| crate::dp::swipe::targets());
        add_dp_targets(
            &work,
            9,
            None,
            &[&[0, 1, 2, 3, 4, 5, 6, 7]],
            &mut dp_targets,
            HspValues::NONE,
            ExtensionMode::Full,
            &GappedScoreConfig::default(),
        );
        let total: i64 = dp_targets[0].iter().map(|v| v.size()).sum();
        assert_eq!(total, 1);
        assert_eq!(dp_targets[0][0].as_slice()[0].target_idx, 9);

        let mut work = crate::align::ungapped::WorkTarget {
            block_id: 0,
            seq: vec![0, 1, 2, 3, 4, 5, 6, 7].into(),
            ungapped_score: [0; MAX_CONTEXT as usize],
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix: None,
            done: false,
        };
        work.hsp[0].push(ApproxHsp::from_parts(
            -1,
            1,
            45,
            0,
            Interval::new(1, 5),
            Interval::new(1, 5),
            Anchor::new(DiagonalSegment::new(1, 1, 4, 45), -1, 1, -1, 1, 45),
            f64::MAX,
        ));
        let mut dp_targets: [Targets; MAX_CONTEXT as usize] =
            std::array::from_fn(|_| crate::dp::swipe::targets());
        add_dp_targets(
            &work,
            4,
            None,
            &[&[0, 1, 2, 3, 4, 5, 6, 7]],
            &mut dp_targets,
            HspValues::NONE,
            ExtensionMode::BandedFast,
            &GappedScoreConfig::default(),
        );
        let total: i64 = dp_targets[0].iter().map(|v| v.size()).sum();
        assert_eq!(total, 1);
        let target = dp_targets[0]
            .iter()
            .find_map(|v| v.as_slice().first())
            .unwrap();
        assert_eq!(target.target_idx, 4);
        assert!(target.d_begin <= -1);
        assert!(target.d_end >= 2);
        assert_eq!(target.anchor.score, 45);
    }

    #[test]
    fn test_align_work_targets_done_and_swipe_paths() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let mut done = crate::align::ungapped::WorkTarget {
            block_id: 3,
            seq: query.clone().into(),
            ungapped_score: [0; MAX_CONTEXT as usize],
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix: None,
            done: true,
        };
        done.hsp[0].push(ApproxHsp::from_parts(
            0,
            0,
            50,
            0,
            Interval::new(0, 8),
            Interval::new(0, 8),
            Anchor::new(DiagonalSegment::new(0, 0, 8, 50), 0, 0, 0, 0, 50),
            1.0e-9,
        ));
        let mut targets = vec![done];
        let mut stat = Statistics::new();
        let out = align_work_targets(
            &mut targets,
            &[query.as_slice()],
            Some("q"),
            &[],
            query.len() as i32,
            Flags::NONE,
            HspValues::COORDS,
            ExtensionMode::BandedFast,
            &mut stat,
            &GappedScoreConfig::default(),
            &sm,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].block_id, 3);
        assert_eq!(out[0].filter_score, 50);
        assert_eq!(out[0].hsp[0].len(), 1);

        let mut work = crate::align::ungapped::WorkTarget {
            block_id: 4,
            seq: query.clone().into(),
            ungapped_score: [0; MAX_CONTEXT as usize],
            hsp: std::array::from_fn(|_| Vec::new()),
            matrix: None,
            done: false,
        };
        work.hsp[0].push(ApproxHsp::from_parts(
            0,
            0,
            40,
            0,
            Interval::new(0, 8),
            Interval::new(0, 8),
            Anchor::new(DiagonalSegment::new(0, 0, 8, 40), 0, 0, 0, 0, 40),
            f64::MAX,
        ));
        let mut targets = vec![work];
        let mut stat = Statistics::new();
        let out = align_work_targets(
            &mut targets,
            &[query.as_slice()],
            Some("q"),
            &[],
            query.len() as i32,
            Flags::NONE,
            HspValues::COORDS,
            ExtensionMode::BandedFast,
            &mut stat,
            &GappedScoreConfig::default(),
            &sm,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].block_id, 4);
        assert!(out[0].filter_score > 0);
        assert_eq!(out[0].hsp[0].len(), 1);
        // This standalone config has Source's null pool: DP runs directly,
        // without counting a queued task (swipe_wrapper.cpp:285).
        assert_eq!(stat.get(StatValue::SwipeTasksTotal), 0);
        assert!(stat.get(StatValue::GrossDpCells) > 0);
    }

    #[test]
    fn test_full_db_align_groups_hsps_by_target() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let mut block = Block::new();
        block
            .push_back(&query, None, None, 0, SequenceType::AminoAcid, 0, false)
            .unwrap();
        block
            .push_back(
                &[7, 6, 5, 4, 3, 2, 1, 0],
                None,
                None,
                1,
                SequenceType::AminoAcid,
                0,
                false,
            )
            .unwrap();

        let mut cfg = GappedScoreConfig::default();
        cfg.query_contexts = 1;
        let mut stat = Statistics::new();
        let out = full_db_align(
            &[query.as_slice()],
            &[],
            Flags::NONE,
            HspValues::COORDS,
            &mut stat,
            &block,
            &cfg,
            &sm,
        );

        assert!(!out.is_empty());
        assert!(out.iter().any(|target| target.block_id == 0));
        for target in &out {
            let hsp_count: usize = target.hsp.iter().map(Vec::len).sum();
            assert!(hsp_count > 0);
        }
    }

    #[test]
    fn test_filter_hspvalues_and_first_round_filter_all() {
        let mut cfg = GappedScoreConfig::default();
        cfg.max_hsps = 2;
        cfg.min_id = 90.0;
        cfg.query_cover = 80.0;
        cfg.subject_cover = 70.0;
        let v = filter_hspvalues(&cfg);
        assert!(v.all(HspValues::QUERY_COORDS));
        assert!(v.all(HspValues::TARGET_COORDS));
        assert!(v.all(HspValues::IDENT | HspValues::LENGTH));
        assert!(!first_round_filter_all(&cfg, HspValues::COORDS));
        assert!(first_round_filter_all(
            &cfg,
            HspValues::COORDS | HspValues::IDENT | HspValues::LENGTH
        ));
    }

    #[test]
    fn test_add_final_dp_targets_and_align_targets_final() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let mut target = Target::new(11, &query, 50, None);
        let mut hsp = Hsp::new();
        hsp.score = 50;
        hsp.evalue = 1.0e-8;
        hsp.frame = 0;
        hsp.d_begin = 0;
        hsp.d_end = 1;
        hsp.query_range = Interval::new(0, 8);
        hsp.query_source_range = Interval::new(0, 8);
        hsp.subject_range = Interval::new(0, 8);
        target.add_hit(hsp);

        let mut cfg = GappedScoreConfig::default();
        cfg.max_target_seqs = 10;
        let mut dp_targets: [Targets; MAX_CONTEXT as usize] =
            std::array::from_fn(|_| crate::dp::swipe::targets());
        add_final_dp_targets(
            &target,
            0,
            &[query.as_slice()],
            &mut dp_targets,
            Flags::NONE,
            HspValues::COORDS,
            &cfg,
        );
        let total: i64 = dp_targets[0].iter().map(|v| v.size()).sum();
        assert_eq!(total, 1);

        let mut targets = vec![target];
        let mut stat = Statistics::new();
        let out = align_targets_final(
            &mut targets,
            0,
            &[query.as_slice()],
            "q",
            &[],
            query.len() as i32,
            0.0,
            Flags::NONE,
            HspValues::NONE,
            false,
            ExtensionMode::BandedFast,
            &mut stat,
            &cfg,
            &sm,
            HspValues::COORDS,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].target_block_id, 11);
        assert!(!out[0].hsps.is_empty());
        assert!(out[0].filter_score > 0);
    }

    #[test]
    fn test_recompute_alt_hsps_finds_unmasked_copy() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let subject = query.clone();
        let mut m = Match::new_extension(5, &subject, None, 0, 40, 1.0e-5);
        let mut hsp = Hsp::new();
        hsp.score = 40;
        hsp.evalue = 1.0e-5;
        hsp.frame = 0;
        hsp.query_range = Interval::new(0, 4);
        hsp.query_source_range = Interval::new(0, 4);
        hsp.subject_range = Interval::new(0, 4);
        m.hsps.push(hsp);
        let mut matches = vec![m];
        let mut cfg = GappedScoreConfig::default();
        cfg.max_hsps = 2;
        let mut stat = Statistics::new();
        recompute_alt_hsps(
            &mut matches,
            &[query.as_slice()],
            &[],
            query.len() as i32,
            HspValues::COORDS,
            &mut stat,
            &cfg,
            &sm,
        );
        assert!(matches[0].hsps.len() >= 2);
        assert!(matches[0]
            .hsps
            .iter()
            .any(|h| h.query_range.begin >= 4 && h.subject_range.begin >= 4));
    }

    #[test]
    fn test_extend_decision_helpers_match_cpp_rules() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut cfg = GappedScoreConfig::default();
        assert_eq!(ranking_chunk_size(1_000, 10_000, 25, &cfg), 128);
        cfg.ext_chunk_size = 33;
        assert_eq!(ranking_chunk_size(1_000, 10_000, 25, &cfg), 33);
        cfg.ext_chunk_size = 0;
        cfg.mapany = true;
        assert_eq!(ranking_chunk_size(1_000, 10_000, 25, &cfg), 16);
        cfg.mapany = false;
        cfg.toppercent = Some(10.0);
        assert_eq!(ranking_chunk_size(1_000, 10_000, 25, &cfg), 128);

        assert!(!have_filters(&cfg));
        cfg.min_id = 90.0;
        assert!(have_filters(&cfg));
        assert!(first_round_hspv(&cfg, HspValues::COORDS).all(HspValues::IDENT | HspValues::LENGTH));
        cfg.min_id = 0.0;
        cfg.cluster_threshold_present = true;
        assert!(first_round_hspv(&cfg, HspValues::TRANSCRIPT).all(HspValues::TRANSCRIPT));

        cfg.toppercent = None;
        cfg.target_hard_cap = Some(10);
        assert!(ranking_terminate(true, 100, 99, 10, 0, &cfg, &sm));
        cfg.target_hard_cap = None;
        cfg.mapany = true;
        assert!(ranking_terminate(true, 100, 99, 1, 1, &cfg, &sm));
        cfg.mapany = false;
        cfg.ranking_score_drop_factor = 0.9;
        assert!(ranking_terminate(false, 100, 80, 1, 0, &cfg, &sm));

        cfg.add_self_aln = true;
        cfg.self_ = false;
        cfg.current_query_block = 2;
        cfg.current_ref_block = 2;
        assert!(add_self_aln(&cfg));
        cfg.current_ref_block = 1;
        assert!(!add_self_aln(&cfg));

        let self_match = Match::self_match(7, &[0, 1, 2]);
        assert_eq!(self_match.target_block_id, 7);
        assert_eq!(self_match.filter_score, i32::MAX);
        assert_eq!(self_match.hsps[0].subject_range, Interval::new(0, 3));
    }

    #[test]
    fn test_lazy_masking_counts_unmasked_targets() {
        let mut block = Block::new();
        block
            .push_back(&[0, 1, 2], None, None, 0, SequenceType::AminoAcid, 0, false)
            .unwrap();
        block
            .push_back(&[3, 4, 5], None, None, 1, SequenceType::AminoAcid, 0, false)
            .unwrap();
        assert_eq!(lazy_masking(&[0, 1], &mut block, MaskingAlgo::None), 0);
        assert_eq!(lazy_masking(&[0, 1], &mut block, MaskingAlgo::Seg), 2);
        assert_eq!(lazy_masking(&[0, 1], &mut block, MaskingAlgo::Seg), 0);
    }

    #[test]
    fn test_extend_chunk_runs_ungapped_and_alignment_stages() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let mut block = Block::new();
        block
            .push_back(&query, None, None, 0, SequenceType::AminoAcid, 0, false)
            .unwrap();
        let mut seed_hits = FlatArray::new();
        seed_hits.push_back(&[SeedHit::new(3, 3, 40, 0)]);
        let target_ids = vec![0];
        let query_comp = crate::stats::cbs::compute_composition(&query);
        let mut stat = Statistics::new();
        let out = extend_chunk(
            &[query.as_slice()],
            Some("q"),
            query.len() as i32,
            &[],
            &query_comp,
            &seed_hits,
            &target_ids,
            &mut block,
            &mut stat,
            Flags::NONE,
            HspValues::COORDS,
            ExtensionMode::BandedFast,
            &GappedScoreConfig::default(),
            &UngappedStageConfig::default(),
            &sm,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
        );
        assert_eq!(stat.get(StatValue::TargetHits2), 1);
        assert_eq!(stat.get(StatValue::TargetHits3), 1);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].block_id, 0);
        assert!(out[0].filter_score > 0);
    }

    #[test]
    fn test_extend_seed_hit_list_seed_only_and_gapped_paths() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let mut block = Block::new();
        block
            .push_back(&query, None, None, 0, SequenceType::AminoAcid, 0, false)
            .unwrap();

        let mut list = SeedHitList::default();
        list.seed_hits.push_back(&[SeedHit::new(3, 3, 40, 0)]);
        list.target_block_ids.push(0);
        list.target_scores
            .push(crate::align::gapped_filter::TargetScore {
                target: 0,
                score: 40,
            });

        let query_comp = crate::stats::cbs::compute_composition(&query);
        let mut stat = Statistics::new();
        let seed_only = extend_seed_hit_list(
            0,
            &[query.as_slice()],
            "q",
            query.len() as i32,
            &[],
            &query_comp,
            &mut block,
            &mut stat,
            Flags::NONE,
            &mut list.clone(),
            ExtensionMode::None,
            &GappedScoreConfig::default(),
            &UngappedStageConfig::default(),
            &sm,
            HspValues::COORDS,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
        );
        assert_eq!(seed_only.len(), 1);
        assert_eq!(seed_only[0].seq.as_ref(), query.as_slice());
        assert_eq!(seed_only[0].filter_score, 40);
        assert!(seed_only[0].hsps[0].seed_only);

        let mut stat = Statistics::new();
        let gapped = extend_seed_hit_list(
            0,
            &[query.as_slice()],
            "q",
            query.len() as i32,
            &[],
            &query_comp,
            &mut block,
            &mut stat,
            Flags::NONE,
            &mut list,
            ExtensionMode::BandedFast,
            &GappedScoreConfig::default(),
            &UngappedStageConfig::default(),
            &sm,
            HspValues::COORDS,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
        );
        assert_eq!(stat.get(StatValue::TargetHits4), 1);
        assert_eq!(stat.get(StatValue::TargetHits5), 1);
        assert_eq!(gapped.len(), 1);
        assert_eq!(gapped[0].target_block_id, 0);
        assert!(gapped[0].filter_score > 0);

        let subject_pos = block.seqs().position(0, 3) as u64;
        let mut hits = vec![Hit::with_score(0, subject_pos, 3, 40)];
        let mut stat = Statistics::new();
        let from_hits = extend(
            0,
            &mut hits,
            &[query.as_slice()],
            "q",
            query.len() as i32,
            &[],
            &query_comp,
            &mut block,
            &mut stat,
            Flags::NONE,
            ExtensionMode::BandedFast,
            &GappedScoreConfig::default(),
            &UngappedStageConfig::default(),
            &sm,
            HspValues::COORDS,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
            Option::<fn(BlockId, &SeedHitList) -> Vec<Match>>::None,
        );
        assert_eq!(stat.get(StatValue::TargetHits0), 1);
        assert_eq!(from_hits.len(), 1);
        assert_eq!(from_hits[0].target_block_id, 0);

        let mut hits = vec![Hit::with_score(0, subject_pos, 3, 40)];
        let mut cfg = GappedScoreConfig::default();
        cfg.global_ranking_targets = 1;
        let mut stat = Statistics::new();
        let ranked = extend(
            0,
            &mut hits,
            &[query.as_slice()],
            "q",
            query.len() as i32,
            &[],
            &query_comp,
            &mut block,
            &mut stat,
            Flags::NONE,
            ExtensionMode::Full,
            &cfg,
            &UngappedStageConfig::default(),
            &sm,
            HspValues::COORDS,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
            Option::<fn(BlockId, &SeedHitList) -> Vec<Match>>::None,
        );
        assert_eq!(ranked.len(), 1);
        assert_eq!(ranked[0].target_block_id, 0);
        assert_eq!(ranked[0].ungapped_score, 40);

        let mut hits = vec![Hit::with_score(0, subject_pos, 3, 40)];
        let mut cfg = GappedScoreConfig::default();
        cfg.lazy_masking = true;
        cfg.target_masking = MaskingAlgo::Seg;
        let mut stat = Statistics::new();
        let lazy = extend_mut(
            0,
            &mut hits,
            &[query.as_slice()],
            "q",
            query.len() as i32,
            &[],
            &query_comp,
            &mut block,
            &mut stat,
            Flags::NONE,
            ExtensionMode::BandedFast,
            &cfg,
            &UngappedStageConfig::default(),
            &sm,
            HspValues::COORDS,
            |_, _| -1,
            |_, _| -1,
            sm.gap_open(),
            sm.gap_extend(),
            1,
            100,
            Option::<fn(BlockId, &SeedHitList) -> Vec<Match>>::None,
        );
        assert_eq!(stat.get(StatValue::MaskedLazy), 1);
        assert_eq!(lazy.len(), 1);
    }
}
