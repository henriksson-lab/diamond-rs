//! Taxonomy node storage translated from
//! `diamond/src/data/taxonomy_nodes.{h,cpp}`.

use crate::basic::value::TaxId;
use crate::data::blastdb::taxdmp::read_nodes_dmp_bytes_io_path;
use crate::data::taxid_table::TaxidTable;
use crate::util::io::{Deserializer, IoResult, Serializer, StreamEntity};
use std::collections::BTreeSet;
use std::io::{self, Write};

/// Stable on-disk taxonomic rank values used by DIAMOND databases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum Rank {
    None = 0,
    Superkingdom = 1,
    CellularRoot = 2,
    AcellularRoot = 3,
    Domain = 4,
    Realm = 5,
    Kingdom = 6,
    Subkingdom = 7,
    Superphylum = 8,
    Phylum = 9,
    Subphylum = 10,
    Superclass = 11,
    ClassRank = 12,
    Subclass = 13,
    Infraclass = 14,
    Cohort = 15,
    Subcohort = 16,
    Superorder = 17,
    Order = 18,
    Suborder = 19,
    Infraorder = 20,
    Parvorder = 21,
    Superfamily = 22,
    Family = 23,
    Subfamily = 24,
    Tribe = 25,
    Subtribe = 26,
    Genus = 27,
    Subgenus = 28,
    Section = 29,
    Subsection = 30,
    Series = 31,
    SpeciesGroup = 32,
    SpeciesSubgroup = 33,
    Species = 34,
    Subspecies = 35,
    Varietas = 36,
    Forma = 37,
    Strain = 38,
    Biotype = 39,
    Clade = 40,
    FormaSpecialis = 41,
    Genotype = 42,
    Isolate = 43,
    Morph = 44,
    Pathogroup = 45,
    Serogroup = 46,
    Serotype = 47,
    Subvariety = 48,
}

impl Default for Rank {
    fn default() -> Self {
        Self::None
    }
}

impl Rank {
    pub const COUNT: usize = 49;
    pub const NAMES: [&'static str; Self::COUNT] = [
        "no rank",
        "superkingdom",
        "cellular root",
        "acellular root",
        "domain",
        "realm",
        "kingdom",
        "subkingdom",
        "superphylum",
        "phylum",
        "subphylum",
        "superclass",
        "class",
        "subclass",
        "infraclass",
        "cohort",
        "subcohort",
        "superorder",
        "order",
        "suborder",
        "infraorder",
        "parvorder",
        "superfamily",
        "family",
        "subfamily",
        "tribe",
        "subtribe",
        "genus",
        "subgenus",
        "section",
        "subsection",
        "series",
        "species group",
        "species subgroup",
        "species",
        "subspecies",
        "varietas",
        "forma",
        "strain",
        "biotype",
        "clade",
        "forma specialis",
        "genotype",
        "isolate",
        "morph",
        "pathogroup",
        "serogroup",
        "serotype",
        "subvariety",
    ];

    /// Matches the integer constructor in `taxonomy_nodes.h`.
    pub fn new(index: usize) -> Self {
        Self::from_index(index).expect("Invalid taxonomic rank index")
    }

    /// Matches `Rank::Rank(const char*)` with a recoverable Rust error.
    pub fn parse(name: &str) -> Result<Self, String> {
        Self::parse_bytes(name.as_bytes()).map_err(|error| error.to_string())
    }
    pub fn parse_bytes(name: &[u8]) -> io::Result<Self> {
        if let Some(rank) = Self::predefined_bytes(name).and_then(Self::from_index) {
            return Ok(rank);
        }
        let end = name
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(name.len());
        let mut message = b"Invalid taxonomic rank: ".to_vec();
        message.extend_from_slice(&name[..end]);
        Err(crate::util::io::RawDiagnosticError(message).into_io())
    }
    /// Rank(const char*) and predefined both use the C-string prefix.
    pub fn predefined(name: &str) -> Option<usize> {
        Self::predefined_bytes(name.as_bytes())
    }
    pub fn predefined_bytes(name: &[u8]) -> Option<usize> {
        let end = name
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(name.len());
        Self::NAMES
            .iter()
            .position(|candidate| candidate.as_bytes() == &name[..end])
    }

    pub fn name(self) -> &'static str {
        Self::NAMES[self as usize]
    }

    pub fn from_index(index: usize) -> Option<Self> {
        Some(match index {
            0 => Self::None,
            1 => Self::Superkingdom,
            2 => Self::CellularRoot,
            3 => Self::AcellularRoot,
            4 => Self::Domain,
            5 => Self::Realm,
            6 => Self::Kingdom,
            7 => Self::Subkingdom,
            8 => Self::Superphylum,
            9 => Self::Phylum,
            10 => Self::Subphylum,
            11 => Self::Superclass,
            12 => Self::ClassRank,
            13 => Self::Subclass,
            14 => Self::Infraclass,
            15 => Self::Cohort,
            16 => Self::Subcohort,
            17 => Self::Superorder,
            18 => Self::Order,
            19 => Self::Suborder,
            20 => Self::Infraorder,
            21 => Self::Parvorder,
            22 => Self::Superfamily,
            23 => Self::Family,
            24 => Self::Subfamily,
            25 => Self::Tribe,
            26 => Self::Subtribe,
            27 => Self::Genus,
            28 => Self::Subgenus,
            29 => Self::Section,
            30 => Self::Subsection,
            31 => Self::Series,
            32 => Self::SpeciesGroup,
            33 => Self::SpeciesSubgroup,
            34 => Self::Species,
            35 => Self::Subspecies,
            36 => Self::Varietas,
            37 => Self::Forma,
            38 => Self::Strain,
            39 => Self::Biotype,
            40 => Self::Clade,
            41 => Self::FormaSpecialis,
            42 => Self::Genotype,
            43 => Self::Isolate,
            44 => Self::Morph,
            45 => Self::Pathogroup,
            46 => Self::Serogroup,
            47 => Self::Serotype,
            48 => Self::Subvariety,
            _ => return None,
        })
    }
}

impl std::fmt::Display for Rank {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// Parent and rank tables indexed by NCBI taxonomy id.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TaxonomyNodes {
    pub(crate) parent: TaxidTable<TaxId>,
    pub(crate) rank: TaxidTable<Rank>,
}

impl TaxonomyNodes {
    pub fn from_nodes_dmp(file_name: &str) -> Result<Self, String> {
        Self::from_nodes_dmp_path(std::path::Path::new(file_name))
    }
    pub fn from_nodes_dmp_source(file_name: &str, buffer_size: usize) -> Result<Self, String> {
        Self::from_nodes_dmp_source_path(std::path::Path::new(file_name), buffer_size)
    }
    pub fn from_nodes_dmp_source_io(file_name: &str, buffer_size: usize) -> io::Result<Self> {
        Self::from_nodes_dmp_source_io_path(std::path::Path::new(file_name), buffer_size)
    }

    /// Matches `TaxonomyNodes(const string&)`.
    pub fn from_nodes_dmp_path(file_name: &std::path::Path) -> Result<Self, String> {
        Self::from_nodes_profile_io(file_name, None).map_err(|error| error.to_string())
    }
    pub fn from_nodes_dmp_source_path(
        file_name: &std::path::Path,
        buffer_size: usize,
    ) -> Result<Self, String> {
        Self::from_nodes_dmp_source_io_path(file_name, buffer_size)
            .map_err(|error| error.to_string())
    }
    /// Source constructor with the actual typed file/open/read error retained.
    pub fn from_nodes_dmp_source_io_path(
        file_name: &std::path::Path,
        buffer_size: usize,
    ) -> io::Result<Self> {
        Self::from_nodes_profile_io(file_name, Some(buffer_size))
    }
    fn from_nodes_profile_io(
        file_name: &std::path::Path,
        source_buffer: Option<usize>,
    ) -> io::Result<Self> {
        let mut nodes = Self::default();
        let callback = |taxid, parent, rank_name: &[u8]| {
            if taxid < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid negative taxon id: {taxid}"),
                ));
            }
            let rank = Rank::parse_bytes(rank_name)?;
            // The source's resize(taxid + 1) shrank its tables when a later
            // row had a smaller taxid.
            nodes.parent.set(taxid, parent);
            nodes.rank.set(taxid, rank);
            Ok(())
        };
        if let Some(buffer) = source_buffer {
            crate::data::blastdb::taxdmp::read_nodes_dmp_bytes_io_with_source_buffer_path(
                file_name, buffer, callback,
            )
        } else {
            read_nodes_dmp_bytes_io_path(file_name, callback)
        }?;
        Ok(nodes)
    }

    /// Matches the database constructor. Builds before 131 contain no rank
    /// array; newer builds store one rank byte per parent entry.
    pub fn from_deserializer<S: StreamEntity>(
        input: &mut Deserializer<S>,
        db_build: u32,
    ) -> IoResult<Self> {
        Self::read(db_build, |bytes| input.read_exact(bytes))
    }

    /// `from_deserializer` with a function that fills its whole argument.
    pub(crate) fn read(
        db_build: u32,
        mut read_exact: impl FnMut(&mut [u8]) -> IoResult<()>,
    ) -> IoResult<Self> {
        let mut count = [0; 4];
        read_exact(&mut count)?;
        let count = u32::from_le_bytes(count) as usize;
        let mut buffer = [0u8; 1 << 14];
        let mut nodes = Self::default();
        let mut left = count;
        while left > 0 {
            let n = left.min(buffer.len() / 4);
            let bytes = &mut buffer[..n * 4];
            read_exact(bytes)?;
            for &parent in bytes.as_chunks().0 {
                nodes.parent.push(i32::from_le_bytes(parent));
            }
            left -= n;
        }
        if db_build >= 131 {
            left = count;
            while left > 0 {
                let n = left.min(buffer.len());
                let bytes = &mut buffer[..n];
                read_exact(bytes)?;
                for &rank in bytes.iter() {
                    nodes
                        .rank
                        .push(Rank::from_index(rank as usize).unwrap_or(Rank::None));
                }
                left -= n;
            }
        }
        Ok(nodes)
    }

    /// Matches `TaxonomyNodes::save`'s binary representation.
    pub fn save<S: StreamEntity>(&self, out: &mut Serializer<S>) -> IoResult<()> {
        self.write(|bytes| out.write_raw(bytes))
    }

    /// Write the exact `TaxonomyNodes::save` database representation to a
    /// standard Rust writer. New databases always contain the rank byte for
    /// every parent entry (database build >= 131).
    pub fn write_to<W: Write>(&self, out: &mut W) -> io::Result<()> {
        self.write(|bytes| out.write_all(bytes))
    }

    /// The format has one entry for each taxid up to the largest one. Those
    /// of unset taxids are zero.
    fn write<E>(&self, mut write_all: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
        write_all(&(self.parent.len() as u32).to_le_bytes())?;
        // Both callbacks of `try_for_each` write.
        let write_all = std::cell::RefCell::new(&mut write_all);
        self.parent.try_for_each(
            |parent| (*write_all.borrow_mut())(&parent.to_le_bytes()),
            |gap| write_zeros(gap as u64 * 4, &mut **write_all.borrow_mut()),
        )?;
        self.rank.try_for_each(
            |&rank| (*write_all.borrow_mut())(&[rank as u8]),
            |gap| write_zeros(gap as u64, &mut **write_all.borrow_mut()),
        )
    }

    pub fn get_parent(&self, taxid: TaxId) -> Result<TaxId, String> {
        usize::try_from(taxid)
            .ok()
            .and_then(|index| self.parent.get(index))
            .copied()
            .ok_or_else(|| format!("No taxonomy node found for taxon id {taxid}"))
    }

    pub fn rank(&self, taxid: TaxId) -> i32 {
        usize::try_from(taxid)
            .ok()
            .and_then(|index| self.rank.get(index))
            .map_or(-1, |&rank| rank as i32)
    }

    /// Test whether `query` or one of its ancestors is in `filter`.
    pub fn contained(&self, query: TaxId, filter: &BTreeSet<TaxId>) -> Result<bool, String> {
        const MAX_LINEAGE: usize = 64;
        if filter.contains(&1) {
            return Ok(true);
        }
        let mut parent = query;
        let mut depth = 0usize;
        while parent > 1 && !filter.contains(&parent) {
            parent = self.get_parent(parent)?;
            if parent <= 0 {
                return Ok(false);
            }
            depth += 1;
            if depth > MAX_LINEAGE {
                return Err("Path in taxonomy too long (contained).".to_string());
            }
        }
        Ok(parent > 1)
    }

    /// Vector overload of C++ `contained`.
    pub fn contained_any(&self, query: &[TaxId], filter: &BTreeSet<TaxId>) -> Result<bool, String> {
        if filter.contains(&1) {
            return Ok(true);
        }
        for &taxid in query {
            if self.contained(taxid, filter)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn max(&self) -> TaxId {
        self.parent.len().saturating_sub(1) as TaxId
    }

    pub fn len(&self) -> usize {
        self.parent.len()
    }

    pub fn is_empty(&self) -> bool {
        self.parent.is_empty()
    }

    pub fn parents(&self) -> &TaxidTable<TaxId> {
        &self.parent
    }

    pub fn ranks(&self) -> &TaxidTable<Rank> {
        &self.rank
    }

    /// Counts computed by the original `save` implementation for its status
    /// report, exposed without coupling storage to global logging streams.
    pub fn rank_counts(&self) -> [usize; Rank::COUNT] {
        let mut counts = [0; Rank::COUNT];
        let mut unset = 0;
        let Ok(()) = self.rank.try_for_each(
            |&rank| {
                counts[rank as usize] += 1;
                Ok::<_, std::convert::Infallible>(())
            },
            |gap| {
                unset += gap;
                Ok(())
            },
        );
        counts[Rank::None as usize] += unset;
        counts
    }
}

/// Write `count` zero bytes: the database entries of taxids without a value.
pub(crate) fn write_zeros<E>(
    mut count: u64,
    write_all: &mut dyn FnMut(&[u8]) -> Result<(), E>,
) -> Result<(), E> {
    const ZEROS: [u8; 1 << 14] = [0; 1 << 14];
    while count > 0 {
        let n = count.min(ZEROS.len() as u64);
        write_all(&ZEROS[..n as usize])?;
        count -= n;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn source_rank_parser_retains_raw_diagnostic_and_c_string_prefix() {
        assert_eq!(
            super::Rank::parse_bytes(b"species\0ignored").unwrap(),
            super::Rank::Species
        );
        let error = super::Rank::parse_bytes(b"rank\xff").unwrap_err();
        assert_eq!(
            crate::util::io::RawDiagnosticError::find(&error),
            Some(b"Invalid taxonomic rank: rank\xff".as_slice())
        );
        let path = std::env::temp_dir().join(format!(
            "diamond-raw-rank-{}-{}.dmp",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::write(&path, b"2\t|\t1\t|\trank\xff\t|\t\nmalformed-next-row\n").unwrap();
        let error =
            super::TaxonomyNodes::from_nodes_dmp_source_io(path.to_str().unwrap(), 32).unwrap_err();
        assert_eq!(
            crate::util::io::RawDiagnosticError::find(&error),
            Some(b"Invalid taxonomic rank: rank\xff".as_slice())
        );
        std::fs::remove_file(path).unwrap();
    }

    use super::*;
    use crate::util::io::VecStream;
    use std::io::Write;

    fn temp_file(label: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "diamond-rs-taxonomy-nodes-{label}-{}-{}.dmp",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }

    #[test]
    fn rank_names_indices_and_parsing_match_cpp() {
        assert_eq!(Rank::COUNT, 49);
        for (index, name) in Rank::NAMES.iter().enumerate() {
            let rank = Rank::parse(name).unwrap();
            assert_eq!(rank as usize, index);
            assert_eq!(rank.name(), *name);
            assert_eq!(Rank::predefined(name), Some(index));
        }
        assert_eq!(Rank::from_index(Rank::COUNT), None);
        assert_eq!(Rank::predefined("root"), None);
        assert_eq!(
            Rank::parse("root").unwrap_err(),
            "Invalid taxonomic rank: root"
        );
    }

    #[test]
    fn nodes_dmp_constructor_returns_invalid_rank_error() {
        let path = temp_file("invalid-rank");
        {
            let mut file = std::fs::File::create(&path).unwrap();
            writeln!(file, "1\t|\t1\t|\tno rank\t|\t").unwrap();
            writeln!(file, "2\t|\t1\t|\tnot a rank\t|\t").unwrap();
        }
        let error = TaxonomyNodes::from_nodes_dmp(path.to_str().unwrap()).unwrap_err();
        assert_eq!(error, "Invalid taxonomic rank: not a rank");
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn save_load_layout_and_legacy_rank_gate_match_cpp() {
        let nodes = TaxonomyNodes {
            parent: vec![0, 1, 1, 2].into(),
            rank: vec![Rank::None, Rank::None, Rank::Superkingdom, Rank::Species].into(),
        };
        let mut output = Serializer::new(VecStream::new());
        nodes.save(&mut output).unwrap();
        let bytes = output.into_inner().unwrap();
        assert_eq!(&bytes.data()[..4], &4u32.to_ne_bytes());

        let mut input = Deserializer::new(VecStream::from_vec(bytes.data().to_vec()));
        assert_eq!(
            TaxonomyNodes::from_deserializer(&mut input, 131).unwrap(),
            nodes
        );

        let mut legacy = Deserializer::new(VecStream::from_vec(bytes.data().to_vec()));
        let legacy = TaxonomyNodes::from_deserializer(&mut legacy, 130).unwrap();
        assert_eq!(legacy.parents(), nodes.parents());
        assert!(legacy.ranks().is_empty());
    }

    #[test]
    fn parent_rank_containment_and_counts_cover_header_api() {
        let nodes = TaxonomyNodes {
            parent: vec![0, 1, 1, 2, 3, 0].into(),
            rank: vec![
                Rank::None,
                Rank::None,
                Rank::Superkingdom,
                Rank::Phylum,
                Rank::Species,
                Rank::None,
            ]
            .into(),
        };
        assert_eq!(nodes.get_parent(4), Ok(3));
        assert_eq!(
            nodes.get_parent(-1).unwrap_err(),
            "No taxonomy node found for taxon id -1"
        );
        assert_eq!(nodes.rank(4), Rank::Species as i32);
        assert_eq!(nodes.rank(99), -1);
        assert_eq!(nodes.max(), 5);

        let filter = BTreeSet::from([2]);
        assert!(nodes.contained(4, &filter).unwrap());
        assert!(!nodes.contained(5, &filter).unwrap());
        assert!(nodes.contained_any(&[5, 4], &filter).unwrap());
        assert_eq!(nodes.rank_counts()[Rank::None as usize], 3);
        assert_eq!(nodes.rank_counts()[Rank::Species as usize], 1);
    }
}
