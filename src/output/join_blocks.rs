use crate::basic::value::{DictId, OId};
use crate::output::format::FormatCode;
use crate::output::intermediate::{IntermediateRecord, OutputFormat, FINISHED};
use std::io::{self, Cursor, Read, Write};

/// `SequenceFile` lookup surface used by C++ `JoinRecord`.
pub trait JoinBlocksDb {
    fn oid(&self, target_dict_id: DictId, ref_block: i64) -> OId;
}

/// Explicit replacement for the process-global settings used by the C++
/// `join_blocks`, `join_worker`, and `join_query` functions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JoinBlocksConfig {
    /// Select score ordering (`!config.toppercent.blank()`) instead of e-value
    /// ordering.
    pub use_score_order: bool,
    /// Byte written between non-empty per-query output buffers.
    pub query_separator: Option<u8>,
    /// Whether gaps between aligned query ids and the trailing query range are
    /// reported through `JoinBlocksCallbacks::write_unaligned`.
    pub report_unaligned: bool,
    /// Total number of queries, used for the trailing unaligned range.
    pub query_count: u32,
}

impl Default for JoinBlocksConfig {
    fn default() -> Self {
        Self {
            use_score_order: false,
            query_separator: None,
            report_unaligned: false,
            query_count: 0,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoinTargetAction {
    Include,
    Next,
    Finished,
}

/// Per-target hooks for the parts of C++ `join_query` owned by the configured
/// output format and target-culling implementation.
pub trait JoinQueryCallbacks {
    fn cull(
        &mut self,
        records: &[IntermediateRecord],
        block_idx: i64,
        target_oid: OId,
    ) -> JoinTargetAction;

    fn write_match(
        &mut self,
        out: &mut Vec<u8>,
        record: &IntermediateRecord,
        block_idx: i64,
        target_oid: OId,
        target_num: usize,
        hsp_num: usize,
    ) -> io::Result<()>;

    fn add(&mut self, records: &[IntermediateRecord], block_idx: i64, target_oid: OId);
}

/// Observable counters updated by C++ `join_query`/`join_worker`.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct JoinStatistics {
    pub aligned: u64,
    pub pairwise: u64,
    pub matches: u64,
}

/// Query-level formatting hooks used by the translated worker. This keeps the
/// merge algorithm independent of concrete query/database storage while still
/// retaining the C++ call order exactly.
pub trait JoinBlocksCallbacks: JoinQueryCallbacks {
    fn write_query_intro(&mut self, out: &mut Vec<u8>, query_id: u32) -> io::Result<()>;
    fn write_query_epilog(&mut self, out: &mut Vec<u8>, query_id: u32) -> io::Result<()>;
    fn write_unaligned(&mut self, out: &mut Vec<u8>, query_id: u32) -> io::Result<()>;
}

/// Rust translation of C++ `JoinWriter`.
#[derive(Debug)]
pub struct JoinWriter<W> {
    pub file: W,
}

impl<W> JoinWriter<W> {
    /// Matches C++ `JoinWriter::JoinWriter(file)`.
    pub fn new(file: W) -> Self {
        Self { file }
    }
}

impl<W: Write> JoinWriter<W> {
    /// Matches C++ `JoinWriter::operator()(buf)`.
    pub fn consume(&mut self, buf: &mut Vec<u8>) -> io::Result<()> {
        self.file.write_all(buf)?;
        buf.clear();
        Ok(())
    }
}

/// Rust translation of C++ `JoinRecord`.
#[derive(Debug, Clone)]
pub struct JoinRecord {
    pub block: i64,
    pub same_subject: bool,
    pub info: IntermediateRecord,
}

impl JoinRecord {
    /// Matches C++ `JoinRecord::cmp_evalue(lhs, rhs)`.
    pub fn cmp_evalue(lhs: &JoinRecord, rhs: &JoinRecord) -> bool {
        rhs.same_subject
            || (!rhs.same_subject
                && (lhs.info.evalue > rhs.info.evalue
                    || (lhs.info.evalue == rhs.info.evalue && Self::cmp_score(lhs, rhs))))
    }

    /// Matches C++ `JoinRecord::cmp_score(lhs, rhs)`.
    pub fn cmp_score(lhs: &JoinRecord, rhs: &JoinRecord) -> bool {
        rhs.same_subject
            || (!rhs.same_subject
                && (lhs.info.score < rhs.info.score
                    || (lhs.info.score == rhs.info.score && rhs.db_precedence(lhs))))
    }

    /// Matches C++ `JoinRecord::db_precedence(rhs)`.
    pub fn db_precedence(&self, rhs: &JoinRecord) -> bool {
        self.info.target_oid < rhs.info.target_oid
    }

    /// Matches C++ `JoinRecord::JoinRecord(ref_block, subject, reader, db)`.
    pub fn new<R: io::Read, D: JoinBlocksDb>(
        ref_block: i64,
        subject: DictId,
        reader: &mut R,
        db: &D,
        output_format: &OutputFormat,
    ) -> io::Result<Self> {
        let mut info = IntermediateRecord::read(reader, output_format)?;
        let same_subject = info.target_dict_id == subject;
        if output_format.code != FormatCode::Daa {
            info.target_oid = db.oid(info.target_dict_id, ref_block);
        }
        Ok(Self {
            block: ref_block,
            same_subject,
            info,
        })
    }

    /// Matches C++ `JoinRecord::push_next(block, subject, reader, records)`.
    pub fn push_next<D: JoinBlocksDb>(
        block: i64,
        subject: DictId,
        reader: &mut Cursor<Vec<u8>>,
        records: &mut Vec<JoinRecord>,
        db: &D,
        output_format: &OutputFormat,
    ) -> io::Result<bool> {
        if reader.position() as usize == reader.get_ref().len() {
            return Ok(false);
        }
        let record = Self::new(block, subject, reader, db, output_format)?;
        records.push(record);
        Ok(true)
    }
}

/// Rust translation of C++ `JoinFetcher`.
#[derive(Debug)]
pub struct StreamJoinFetcher<R: Read> {
    files: Vec<R>,
    query_ids: Vec<u32>,
    query_last: u32,
    pub buf: Vec<Vec<u8>>,
    pub query_id: u32,
    pub unaligned_from: u32,
}

pub type JoinFetcher = StreamJoinFetcher<Cursor<Vec<u8>>>;

impl StreamJoinFetcher<Cursor<Vec<u8>>> {
    /// In-memory adapter retained for callers and conformance fixtures.
    pub fn init(files: Vec<Vec<u8>>) -> io::Result<Self> {
        Self::from_readers(files.into_iter().map(Cursor::new).collect())
    }
}

impl<R: Read> StreamJoinFetcher<R> {
    /// Source streaming boundary: only one query payload per reference block
    /// is resident, irrespective of the total intermediate-file size.
    pub fn from_readers(mut files: Vec<R>) -> io::Result<Self> {
        if files.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "join_blocks requires at least one input block",
            ));
        }
        let mut query_ids = Vec::with_capacity(files.len());
        for file in &mut files {
            query_ids.push(read_u32(file)?);
        }
        let blocks = files.len();
        Ok(Self {
            files,
            query_ids,
            query_last: u32::MAX,
            buf: vec![Vec::new(); blocks],
            query_id: FINISHED,
            unaligned_from: 0,
        })
    }

    /// Matches C++ `JoinFetcher::finish()`.
    pub fn finish(&mut self) {
        self.files.clear();
        self.query_ids.clear();
        self.buf.clear();
    }

    /// Matches C++ `JoinFetcher::next()`.
    pub fn next(&self) -> u32 {
        self.query_ids.iter().copied().min().unwrap_or(FINISHED)
    }

    /// Matches C++ `JoinFetcher::block_count()`.
    pub fn block_count(&self) -> usize {
        self.files.len()
    }

    /// Matches C++ `JoinFetcher::fetch(b)`.
    pub fn fetch(&mut self, b: usize) -> io::Result<()> {
        let size = read_u32(&mut self.files[b])? as usize;
        self.buf[b].clear();
        // Read through `take` so a corrupt size cannot force a 4 GiB
        // allocation before the short read is noticed.
        let read = (&mut self.files[b])
            .take(size as u64)
            .read_to_end(&mut self.buf[b])?;
        if read != size {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "failed to fill whole buffer",
            ));
        }
        self.query_ids[b] = read_u32(&mut self.files[b])?;
        Ok(())
    }

    /// Matches C++ `JoinFetcher::operator()()`.
    pub fn fetch_next(&mut self) -> io::Result<bool> {
        self.query_id = self.next();
        self.unaligned_from = self.query_last.wrapping_add(1);
        self.query_last = self.query_id;
        for i in 0..self.buf.len() {
            if self.query_ids[i] == self.query_id && self.query_id != FINISHED {
                self.fetch(i)?;
            } else {
                self.buf[i].clear();
            }
        }
        Ok(self.next() != FINISHED)
    }
}

/// One actual fetched Source query task, including its preceding unaligned
/// range. Keep one replacement buffer slot per reference block in the fetcher.
pub(crate) struct JoinPayload {
    pub query_id: u32,
    pub unaligned_from: u32,
    pub buffers: Vec<Vec<u8>>,
}

pub(crate) fn fetch_join_payload<R: Read>(
    fetcher: &mut StreamJoinFetcher<R>,
    exhausted: &mut bool,
) -> io::Result<Option<JoinPayload>> {
    if *exhausted {
        return Ok(None);
    }
    let more = fetcher.fetch_next()?;
    *exhausted = !more;
    if fetcher.query_id == FINISHED {
        return Ok(None);
    }
    let blocks = fetcher.block_count();
    Ok(Some(JoinPayload {
        query_id: fetcher.query_id,
        unaligned_from: fetcher.unaligned_from,
        buffers: std::mem::replace(&mut fetcher.buf, vec![Vec::new(); blocks]),
    }))
}

struct JoinWorkState<P, O> {
    produce: P,
    tail: usize,
    head: usize,
    done: bool,
    flushing: bool,
    ready: std::collections::BTreeMap<usize, O>,
    error: Option<io::Error>,
}

/// Source TaskQueue's bounded fetch/work/ordered-write contract. Only claiming
/// the next input and advancing queue state hold the scheduling mutex. Query
/// merging and rendering execute on independent scoped workers, and the sole
/// ordered flusher writes outside that mutex. No database/query owner is cloned.
pub(crate) fn run_join_workers<J, O, P, W, C>(
    threads: usize,
    produce: P,
    work: W,
    consume: C,
) -> io::Result<()>
where
    J: Send,
    O: Send,
    P: FnMut() -> io::Result<Option<J>> + Send,
    W: Fn(J) -> io::Result<O> + Sync,
    C: FnMut(O) -> io::Result<()> + Send,
{
    use std::sync::{Condvar, Mutex};
    if threads == 0 {
        return Err(io::Error::other("Join worker count must be positive."));
    }
    let limit = threads
        .checked_mul(3)
        .ok_or_else(|| io::Error::other("Join queue size overflow."))?;
    let state = Mutex::new(JoinWorkState {
        produce,
        tail: 0,
        head: 0,
        done: false,
        flushing: false,
        ready: std::collections::BTreeMap::new(),
        error: None,
    });
    let available = Condvar::new();
    let consume = Mutex::new(consume);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let state = &state;
            let available = &available;
            let consume = &consume;
            let work = &work;
            let spawned = std::thread::Builder::new().spawn_scoped(scope, move || {
                let result =
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> io::Result<()> {
                        loop {
                            let (ordinal, job) = {
                                let mut state =
                                    state.lock().unwrap_or_else(|error| error.into_inner());
                                while !state.done
                                    && state.error.is_none()
                                    && state.tail - state.head >= limit
                                {
                                    state = available
                                        .wait(state)
                                        .unwrap_or_else(|error| error.into_inner());
                                }
                                if state.done || state.error.is_some() {
                                    return Ok(());
                                }
                                let Some(job) = (state.produce)()? else {
                                    state.done = true;
                                    available.notify_all();
                                    return Ok(());
                                };
                                let ordinal = state.tail;
                                state.tail += 1;
                                (ordinal, job)
                            };
                            let output = work(job)?;
                            let mut next = {
                                let mut state =
                                    state.lock().unwrap_or_else(|error| error.into_inner());
                                if state.error.is_some() {
                                    return Ok(());
                                }
                                state.ready.insert(ordinal, output);
                                let head = state.head;
                                if !state.flushing && state.ready.contains_key(&head) {
                                    state.flushing = true;
                                    state.ready.remove(&head)
                                } else {
                                    None
                                }
                            };
                            while let Some(output) = next {
                                (consume.lock().unwrap_or_else(|error| error.into_inner()))(
                                    output,
                                )?;
                                let mut state =
                                    state.lock().unwrap_or_else(|error| error.into_inner());
                                state.head += 1;
                                available.notify_all();
                                if state.error.is_some() {
                                    return Ok(());
                                }
                                let head = state.head;
                                next = state.ready.remove(&head);
                                if next.is_none() {
                                    state.flushing = false;
                                }
                            }
                        }
                    }));
                let failure = match result {
                    Ok(Ok(())) => return,
                    Ok(Err(error)) => error,
                    Err(_) => io::Error::other("Join worker panicked."),
                };
                // Source catches here and exits the executable immediately.
                // Embedded/library callers retain the original typed error.
                crate::util::io::exit_source_worker_error(&failure);
                let mut state = state.lock().unwrap_or_else(|error| error.into_inner());
                if state.error.is_none() {
                    state.error = Some(failure);
                }
                available.notify_all();
            });
            if let Err(error) = spawned {
                let mut shared = state.lock().unwrap_or_else(|error| error.into_inner());
                if shared.error.is_none() {
                    shared.error = Some(error);
                }
                available.notify_all();
                break;
            }
        }
    });
    let state = state
        .into_inner()
        .unwrap_or_else(|error| error.into_inner());
    if let Some(error) = state.error {
        return Err(error);
    }
    if state.head != state.tail || !state.ready.is_empty() {
        return Err(io::Error::other("Missing joined query output."));
    }
    Ok(())
}

/// Translation of C++ `join_query`, with format/culling/database-global work
/// represented by explicit callback and configuration arguments.
pub fn join_query<D: JoinBlocksDb, C: JoinQueryCallbacks>(
    buf: &[Vec<u8>],
    out: &mut Vec<u8>,
    statistics: &mut JoinStatistics,
    db: &D,
    output_format: &OutputFormat,
    config: &JoinBlocksConfig,
    callbacks: &mut C,
) -> io::Result<()> {
    let mut joiner = BlockJoiner::new(buf, db, output_format, config.use_score_order)?;
    let mut target_hsp = Vec::new();
    let mut block_idx = 0;
    let mut target_oid = 0;
    let mut target_num = 0usize;

    while joiner.get(
        &mut target_hsp,
        &mut block_idx,
        &mut target_oid,
        db,
        output_format,
    )? {
        match callbacks.cull(&target_hsp, block_idx, target_oid) {
            JoinTargetAction::Finished => break,
            JoinTargetAction::Next => continue,
            JoinTargetAction::Include => {}
        }
        for (hsp_num, record) in target_hsp.iter().enumerate() {
            callbacks.write_match(out, record, block_idx, target_oid, target_num, hsp_num)?;
        }
        callbacks.add(&target_hsp, block_idx, target_oid);
        target_num += 1;
        statistics.pairwise += 1;
        statistics.matches += target_hsp.len() as u64;
    }
    Ok(())
}

/// Translation of C++ `join_worker`. The C++ task queue parallelizes this
/// loop, then reorders buffers by task number; emitting the same buffers in
/// this sequential implementation has identical externally visible ordering.
pub fn join_worker<D: JoinBlocksDb, C: JoinBlocksCallbacks>(
    fetcher: &mut StreamJoinFetcher<impl Read>,
    db: &D,
    output_format: &OutputFormat,
    config: &JoinBlocksConfig,
    callbacks: &mut C,
    statistics: &mut JoinStatistics,
) -> io::Result<Vec<Vec<u8>>> {
    let mut outputs = Vec::new();
    let report_unaligned = config.report_unaligned && output_format.code != FormatCode::Daa;
    loop {
        let has_more = fetcher.fetch_next()?;
        if fetcher.query_id == FINISHED {
            break;
        }
        statistics.aligned += 1;
        let mut out = Vec::new();
        if report_unaligned {
            for query_id in fetcher.unaligned_from..fetcher.query_id {
                callbacks.write_unaligned(&mut out, query_id)?;
            }
        }
        callbacks.write_query_intro(&mut out, fetcher.query_id)?;
        join_query(
            &fetcher.buf,
            &mut out,
            statistics,
            db,
            output_format,
            config,
            callbacks,
        )?;
        callbacks.write_query_epilog(&mut out, fetcher.query_id)?;
        outputs.push(out);
        if !has_more {
            break;
        }
    }
    Ok(outputs)
}

/// Translation of C++ `join_blocks`, accepting already-read temporary block
/// bytes and returning the exact merged byte stream.
pub fn join_blocks<D: JoinBlocksDb, C: JoinBlocksCallbacks>(
    files: Vec<Vec<u8>>,
    db: &D,
    output_format: &OutputFormat,
    config: &JoinBlocksConfig,
    callbacks: &mut C,
) -> io::Result<(Vec<u8>, JoinStatistics)> {
    let mut fetcher = JoinFetcher::init(files)?;
    let mut statistics = JoinStatistics::default();
    let outputs = join_worker(
        &mut fetcher,
        db,
        output_format,
        config,
        callbacks,
        &mut statistics,
    )?;
    let last_query = fetcher.query_last;
    fetcher.finish();

    let mut merged = Vec::new();
    for (n, output) in outputs.iter().enumerate() {
        if n != 0 {
            if let Some(separator) = config.query_separator {
                merged.push(separator);
            }
        }
        merged.extend_from_slice(output);
    }
    if config.report_unaligned && output_format.code != FormatCode::Daa {
        let mut trailing = Vec::new();
        for query_id in last_query.wrapping_add(1)..config.query_count {
            callbacks.write_unaligned(&mut trailing, query_id)?;
        }
        merged.extend_from_slice(&trailing);
    }
    Ok((merged, statistics))
}

/// Rust translation of C++ `BlockJoiner`.
#[derive(Debug)]
pub struct BlockJoiner {
    pub records: Vec<JoinRecord>,
    cursors: Vec<Cursor<Vec<u8>>>,
    use_score_order: bool,
}

impl BlockJoiner {
    /// Matches C++ `BlockJoiner::BlockJoiner(buf, db, output_format, use_score_order)`.
    ///
    /// The buffers are per-query record payloads. C++ strips the query id and
    /// payload size in `JoinFetcher::fetch` before constructing `BlockJoiner`.
    pub fn new<D: JoinBlocksDb>(
        buf: &[Vec<u8>],
        db: &D,
        output_format: &OutputFormat,
        use_score_order: bool,
    ) -> io::Result<Self> {
        let mut records = Vec::new();
        let mut cursors = Vec::with_capacity(buf.len());
        for (block, bytes) in buf.iter().enumerate() {
            let mut cursor = Cursor::new(bytes.clone());
            JoinRecord::push_next(
                block as i64,
                u32::MAX as DictId,
                &mut cursor,
                &mut records,
                db,
                output_format,
            )?;
            cursors.push(cursor);
        }
        Ok(Self {
            records,
            cursors,
            use_score_order,
        })
    }

    /// Matches C++ `BlockJoiner::get(target_hsp, block_idx, target_oid, db)`.
    pub fn get<D: JoinBlocksDb>(
        &mut self,
        target_hsp: &mut Vec<IntermediateRecord>,
        block_idx: &mut i64,
        target_oid: &mut OId,
        db: &D,
        output_format: &OutputFormat,
    ) -> io::Result<bool> {
        if self.records.is_empty() {
            return Ok(false);
        }

        let first_idx = self.top_record_index();
        let block = self.records[first_idx].block;
        *block_idx = block;
        *target_oid = self.records[first_idx].info.target_oid;
        let subject = self.records[first_idx].info.target_dict_id;
        target_hsp.clear();

        loop {
            if self.records.is_empty() {
                return Ok(true);
            }
            let next_idx = self.top_record_index();
            if self.records[next_idx].block != block
                || self.records[next_idx].info.target_dict_id != subject
            {
                return Ok(true);
            }

            let next = self.records.swap_remove(next_idx);
            target_hsp.push(next.info);
            let cursor = &mut self.cursors[block as usize];
            JoinRecord::push_next(block, subject, cursor, &mut self.records, db, output_format)?;
        }
    }

    fn top_record_index(&self) -> usize {
        let pred = if self.use_score_order {
            JoinRecord::cmp_score
        } else {
            JoinRecord::cmp_evalue
        };
        let mut best = 0;
        for i in 1..self.records.len() {
            if pred(&self.records[best], &self.records[i]) {
                best = i;
            }
        }
        best
    }
}

fn read_u32<R: Read>(reader: &mut R) -> io::Result<u32> {
    let mut bytes = [0u8; std::mem::size_of::<u32>()];
    reader.read_exact(&mut bytes)?;
    Ok(u32::from_ne_bytes(bytes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::hsp::Hsp;
    use crate::dp::swipe::HspValues;
    use crate::util::interval::Interval;

    #[test]
    fn native_join_workers_overlap_and_commit_in_bounded_input_order() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let first_wave = std::sync::Barrier::new(3);
        let outstanding = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let mut next = 0;
        let mut committed = Vec::new();
        run_join_workers(
            3,
            || {
                if next == 30 {
                    return Ok(None);
                }
                let id = next;
                next += 1;
                let count = outstanding.fetch_add(1, Ordering::SeqCst) + 1;
                peak.fetch_max(count, Ordering::SeqCst);
                Ok(Some(id))
            },
            |id| {
                // This cannot complete with a serial work callback or one held
                // under the scheduler/ordered-output mutex.
                if id < 3 {
                    first_wave.wait();
                }
                Ok(id)
            },
            |id| {
                committed.push(id);
                outstanding.fetch_sub(1, Ordering::SeqCst);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(committed, (0..30).collect::<Vec<_>>());
        assert!((3..=9).contains(&peak.load(Ordering::SeqCst)));
        assert_eq!(outstanding.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn native_join_workers_preserve_embedded_typed_errors_and_wake_waiters() {
        let mut next = 0;
        let error = run_join_workers(
            3,
            || {
                let id = next;
                next += 1;
                Ok(Some(id))
            },
            |id| {
                if id == 2 {
                    Err(io::Error::from_raw_os_error(5))
                } else {
                    Ok(id)
                }
            },
            |_| Ok(()),
        )
        .unwrap_err();
        assert_eq!(error.raw_os_error(), Some(5));
    }

    #[derive(Debug)]
    struct TestDb;

    impl JoinBlocksDb for TestDb {
        fn oid(&self, target_dict_id: DictId, ref_block: i64) -> OId {
            (ref_block as OId) * 1000 + target_dict_id as OId
        }
    }

    fn hsp(score: i32, evalue: f64, q: i32, s: i32) -> Hsp {
        let mut hsp = Hsp::new();
        hsp.score = score;
        hsp.evalue = evalue;
        hsp.query_range = Interval::new(q, q + 3);
        hsp.query_source_range = Interval::new(q, q + 3);
        hsp.subject_range = Interval::new(s, s + 3);
        hsp.identities = 2;
        hsp.length = 3;
        hsp
    }

    fn record_bytes(format: &OutputFormat, dict: DictId, hsp: &Hsp) -> Vec<u8> {
        let mut out = Vec::new();
        IntermediateRecord::write(&mut out, hsp, 0, dict, 0, format).unwrap();
        out
    }

    #[test]
    fn test_join_writer_writes_and_clears_buffer() {
        let mut writer = JoinWriter::new(Vec::new());
        let mut buf = b"abc".to_vec();
        writer.consume(&mut buf).unwrap();
        assert_eq!(writer.file, b"abc");
        assert!(buf.is_empty());
    }

    #[test]
    fn test_join_record_comparators_match_cpp_heap_predicates() {
        let mut low = JoinRecord {
            block: 0,
            same_subject: false,
            info: IntermediateRecord::default(),
        };
        low.info.score = 10;
        low.info.evalue = 1.0e-2;
        low.info.target_oid = 10;
        let mut high = low.clone();
        high.info.score = 20;
        high.info.evalue = 1.0e-5;
        high.info.target_oid = 20;

        assert!(JoinRecord::cmp_evalue(&low, &high));
        assert!(JoinRecord::cmp_score(&low, &high));

        let mut same_subject = low.clone();
        same_subject.same_subject = true;
        assert!(JoinRecord::cmp_evalue(&high, &same_subject));
        assert!(JoinRecord::cmp_score(&high, &same_subject));
    }

    #[test]
    fn test_block_joiner_groups_same_subject_and_refills_block() {
        let format = OutputFormat::new(FormatCode::Tabular, HspValues::COORDS);
        let db = TestDb;
        let mut b0 = Vec::new();
        b0.extend(record_bytes(&format, 7, &hsp(80, 1.0e-20, 1, 2)));
        b0.extend(record_bytes(&format, 7, &hsp(70, 1.0e-18, 5, 6)));
        let b1 = record_bytes(&format, 9, &hsp(60, 1.0e-10, 9, 10));

        let mut joiner = BlockJoiner::new(&[b0, b1], &db, &format, false).unwrap();
        let mut hsps = Vec::new();
        let mut block = -1;
        let mut oid = 0;

        assert!(joiner
            .get(&mut hsps, &mut block, &mut oid, &db, &format)
            .unwrap());
        assert_eq!(block, 0);
        assert_eq!(oid, 7);
        assert_eq!(hsps.len(), 2);
        assert_eq!(hsps[0].target_dict_id, 7);
        assert_eq!(hsps[1].target_dict_id, 7);

        assert!(joiner
            .get(&mut hsps, &mut block, &mut oid, &db, &format)
            .unwrap());
        assert_eq!(block, 1);
        assert_eq!(oid, 1009);
        assert_eq!(hsps.len(), 1);

        assert!(!joiner
            .get(&mut hsps, &mut block, &mut oid, &db, &format)
            .unwrap());
    }

    #[test]
    fn test_block_joiner_score_order_uses_score_before_evalue() {
        let format = OutputFormat::new(FormatCode::Tabular, HspValues::COORDS);
        let db = TestDb;
        let b0 = record_bytes(&format, 5, &hsp(40, 1.0e-40, 1, 2));
        let b1 = record_bytes(&format, 6, &hsp(90, 1.0e-2, 3, 4));

        let mut joiner = BlockJoiner::new(&[b0, b1], &db, &format, true).unwrap();
        let mut hsps = Vec::new();
        let mut block = -1;
        let mut oid = 0;

        assert!(joiner
            .get(&mut hsps, &mut block, &mut oid, &db, &format)
            .unwrap());
        assert_eq!(block, 1);
        assert_eq!(oid, 1006);
        assert_eq!(hsps[0].score, 90);
    }

    fn query_buffer(query_id: u32, payload: Vec<u8>) -> Vec<u8> {
        let mut out = Vec::new();
        let seek = IntermediateRecord::write_query_intro(&mut out, query_id);
        out.extend(payload);
        IntermediateRecord::finish_query(&mut out, seek);
        out
    }

    fn join_file(records: Vec<(u32, Vec<u8>)>) -> Vec<u8> {
        let mut out = Vec::new();
        for (query_id, payload) in records {
            out.extend(query_buffer(query_id, payload));
        }
        out.extend_from_slice(&FINISHED.to_ne_bytes());
        out
    }

    #[test]
    fn test_join_fetcher_fetches_min_query_and_leaves_other_blocks_empty() {
        let format = OutputFormat::new(FormatCode::Tabular, HspValues::COORDS);
        let db = TestDb;
        let f0 = join_file(vec![
            (42, record_bytes(&format, 7, &hsp(80, 1.0e-20, 1, 2))),
            (45, record_bytes(&format, 8, &hsp(70, 1.0e-18, 3, 4))),
        ]);
        let f1 = join_file(vec![(
            43,
            record_bytes(&format, 9, &hsp(60, 1.0e-10, 9, 10)),
        )]);

        let mut fetcher = JoinFetcher::init(vec![f0, f1]).unwrap();
        assert_eq!(fetcher.block_count(), 2);
        assert!(fetcher.fetch_next().unwrap());
        assert_eq!(fetcher.query_id, 42);
        assert_eq!(fetcher.unaligned_from, 0);
        assert!(!fetcher.buf[0].is_empty());
        assert!(fetcher.buf[1].is_empty());

        let mut joiner = BlockJoiner::new(&fetcher.buf, &db, &format, false).unwrap();
        let mut hsps = Vec::new();
        let mut block = -1;
        let mut oid = 0;
        assert!(joiner
            .get(&mut hsps, &mut block, &mut oid, &db, &format)
            .unwrap());
        assert_eq!(block, 0);
        assert_eq!(oid, 7);
        assert_eq!(hsps[0].target_dict_id, 7);

        assert!(fetcher.fetch_next().unwrap());
        assert_eq!(fetcher.query_id, 43);
        assert!(fetcher.buf[0].is_empty());
        assert!(!fetcher.buf[1].is_empty());

        assert!(!fetcher.fetch_next().unwrap());
        assert_eq!(fetcher.query_id, 45);
        assert!(!fetcher.buf[0].is_empty());
        assert!(fetcher.buf[1].is_empty());
        fetcher.finish();
        assert_eq!(fetcher.block_count(), 0);
    }

    #[test]
    fn test_join_fetcher_rejects_truncated_payload() {
        let format = OutputFormat::new(FormatCode::Tabular, HspValues::COORDS);
        let mut file = Vec::new();
        file.extend_from_slice(&42u32.to_ne_bytes());
        file.extend_from_slice(&8u32.to_ne_bytes());
        file.extend_from_slice(&[1, 2, 3]);

        let mut fetcher = JoinFetcher::init(vec![file]).unwrap();
        let err = fetcher.fetch_next().unwrap_err().kind();
        assert_eq!(err, io::ErrorKind::UnexpectedEof);

        let file = join_file(vec![(
            42,
            record_bytes(&format, 7, &hsp(80, 1.0e-20, 1, 2)),
        )]);
        let mut fetcher = JoinFetcher::init(vec![file]).unwrap();
        fetcher.fetch_next().unwrap();
        let mut payload = fetcher.buf[0].clone();
        payload.pop();
        let err = BlockJoiner::new(&[payload], &TestDb, &format, false)
            .unwrap_err()
            .kind();
        assert_eq!(err, io::ErrorKind::UnexpectedEof);
    }

    #[test]
    fn test_join_fetcher_finished_only_stops_without_payload() {
        let mut fetcher = JoinFetcher::init(vec![FINISHED.to_ne_bytes().to_vec()]).unwrap();
        assert!(!fetcher.fetch_next().unwrap());
        assert_eq!(fetcher.query_id, FINISHED);
        assert!(fetcher.buf[0].is_empty());
    }

    #[derive(Default)]
    struct BinaryCallbacks {
        seen_targets: Vec<(i64, OId, usize)>,
    }

    impl JoinQueryCallbacks for BinaryCallbacks {
        fn cull(
            &mut self,
            _records: &[IntermediateRecord],
            _block_idx: i64,
            _target_oid: OId,
        ) -> JoinTargetAction {
            JoinTargetAction::Include
        }

        fn write_match(
            &mut self,
            out: &mut Vec<u8>,
            record: &IntermediateRecord,
            block_idx: i64,
            target_oid: OId,
            _target_num: usize,
            _hsp_num: usize,
        ) -> io::Result<()> {
            out.push(b'M');
            out.extend_from_slice(&record.score.to_le_bytes());
            self.seen_targets
                .push((block_idx, target_oid, record.score as usize));
            Ok(())
        }

        fn add(&mut self, _records: &[IntermediateRecord], _block_idx: i64, _target_oid: OId) {}
    }

    impl JoinBlocksCallbacks for BinaryCallbacks {
        fn write_query_intro(&mut self, out: &mut Vec<u8>, query_id: u32) -> io::Result<()> {
            out.push(b'Q');
            out.extend_from_slice(&query_id.to_le_bytes());
            Ok(())
        }

        fn write_query_epilog(&mut self, out: &mut Vec<u8>, _query_id: u32) -> io::Result<()> {
            out.push(b'E');
            Ok(())
        }

        fn write_unaligned(&mut self, out: &mut Vec<u8>, query_id: u32) -> io::Result<()> {
            out.push(b'U');
            out.extend_from_slice(&query_id.to_le_bytes());
            Ok(())
        }
    }

    #[test]
    fn test_join_blocks_exact_binary_and_query_order() {
        let format = OutputFormat::new(FormatCode::Tabular, HspValues::COORDS);
        let block0 = join_file(vec![
            (1, record_bytes(&format, 7, &hsp(80, 1.0e-20, 1, 2))),
            (4, record_bytes(&format, 8, &hsp(60, 1.0e-10, 3, 4))),
        ]);
        let block1 = join_file(vec![(1, record_bytes(&format, 9, &hsp(90, 1.0e-30, 5, 6)))]);
        let config = JoinBlocksConfig {
            use_score_order: false,
            query_separator: Some(b'|'),
            report_unaligned: true,
            query_count: 6,
        };
        let mut callbacks = BinaryCallbacks::default();
        let (actual, statistics) = join_blocks(
            vec![block0, block1],
            &TestDb,
            &format,
            &config,
            &mut callbacks,
        )
        .unwrap();

        let mut expected = Vec::new();
        expected.push(b'U');
        expected.extend_from_slice(&0u32.to_le_bytes());
        expected.push(b'Q');
        expected.extend_from_slice(&1u32.to_le_bytes());
        expected.push(b'M');
        expected.extend_from_slice(&90u32.to_le_bytes());
        expected.push(b'M');
        expected.extend_from_slice(&80u32.to_le_bytes());
        expected.push(b'E');
        expected.push(b'|');
        for query_id in [2u32, 3] {
            expected.push(b'U');
            expected.extend_from_slice(&query_id.to_le_bytes());
        }
        expected.push(b'Q');
        expected.extend_from_slice(&4u32.to_le_bytes());
        expected.push(b'M');
        expected.extend_from_slice(&60u32.to_le_bytes());
        expected.push(b'E');
        expected.push(b'U');
        expected.extend_from_slice(&5u32.to_le_bytes());

        assert_eq!(actual, expected);
        assert_eq!(statistics.aligned, 2);
        assert_eq!(statistics.pairwise, 3);
        assert_eq!(statistics.matches, 3);
        assert_eq!(
            callbacks.seen_targets,
            vec![(1, 1009, 90), (0, 7, 80), (0, 8, 60)]
        );
    }

    #[test]
    fn test_join_blocks_rejects_no_input_blocks() {
        let err = JoinFetcher::init(Vec::new()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}
