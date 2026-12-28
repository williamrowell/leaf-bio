//! Reads any supported file as a stream of records. BAM, CRAM and BCF records
//! become SAM and VCF lines, so the views only deal with text. A region uses
//! the index beside the file when there is one, and scans the file otherwise.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use noodles::bgzf::{self, VirtualPosition};
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::csi::BinningIndex;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::sam::alignment::RecordBuf;
use noodles::vcf::variant::io::Write as _;
use noodles::{bcf, csi, fasta, tabix, vcf};

use crate::cram::{Unchecked, Unknown, containers};
use crate::format::{Compression, Format};
use crate::region::{Region, locate};
use crate::{bam, cram};

/// How many bases of one sequence are kept to show. The rest are counted.
pub const PREVIEW: usize = 12_000;

const BGZF_END: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

#[derive(Clone)]
pub struct Fasta {
    pub name: String,
    pub description: String,
    /// The length of the whole sequence, when the file or its index tells.
    pub length: Option<u64>,
    /// The position of the first counted base.
    pub start: u64,
    /// How often each byte occurs in the counted bases.
    pub counts: [u64; 256],
    /// The first counted bases, at most `PREVIEW`.
    pub bases: Vec<u8>,
}

impl Fasta {
    pub fn counted(&self) -> u64 {
        self.counts.iter().sum()
    }
}

#[derive(Clone)]
pub struct Fastq {
    pub name: String,
    pub description: String,
    pub bases: Vec<u8>,
    /// Phred scores, without the ASCII offset.
    pub scores: Vec<u8>,
}

#[derive(Clone)]
pub enum Record {
    Line(String),
    Fasta(Box<Fasta>),
    Fastq(Fastq),
}

pub trait Sink {
    /// Comes once, before the records.
    fn header(&mut self, lines: Vec<String>, region: Option<&Region>, index: Option<&Path>);
    /// Gives `false` when it needs no more.
    fn record(&mut self, record: Record) -> bool;
    fn note(&mut self, note: String);
}

struct Counted {
    file: File,
    read: Arc<AtomicU64>,
}

impl Read for Counted {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let count = self.file.read(out)?;
        self.read.fetch_add(count as u64, Ordering::Relaxed);
        Ok(count)
    }
}

impl Seek for Counted {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        self.file.seek(to)
    }
}

trait ReadSeek: Read + Seek {}
impl<T: Read + Seek> ReadSeek for T {}

/// Decompressed data that can move to a virtual position if it is BGZF. BAM
/// and BCF are also valid uncompressed.
enum Blocks {
    Bgzf(Box<bgzf::io::Reader<BufReader<Counted>>>),
    Other(Box<dyn BufRead>),
}

impl Read for Blocks {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Bgzf(reader) => reader.read(out),
            Self::Other(reader) => reader.read(out),
        }
    }
}

impl BufRead for Blocks {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Bgzf(reader) => reader.fill_buf(),
            Self::Other(reader) => reader.fill_buf(),
        }
    }

    fn consume(&mut self, count: usize) {
        match self {
            Self::Bgzf(reader) => reader.consume(count),
            Self::Other(reader) => reader.consume(count),
        }
    }
}

/// The parts of a BGZF file that an index says can hold a region, or all of it.
struct Chunks {
    queue: VecDeque<Chunk>,
    end: Option<VirtualPosition>,
    all: bool,
}

impl Chunks {
    fn all() -> Self {
        Self {
            queue: VecDeque::new(),
            end: None,
            all: true,
        }
    }

    fn new(index: &dyn BinningIndex, id: usize, region: &Region) -> io::Result<Self> {
        let queue = index.query(id, interval(region))?.into();
        Ok(Self {
            queue,
            end: None,
            all: false,
        })
    }

    /// Moves to the next record, or gives `false` after the last chunk.
    fn ready(&mut self, reader: &mut Blocks) -> io::Result<bool> {
        let (false, Blocks::Bgzf(reader)) = (self.all, reader) else {
            return Ok(true);
        };
        loop {
            if self.end.is_some_and(|end| reader.virtual_position() < end) {
                return Ok(true);
            }
            let Some(chunk) = self.queue.pop_front() else {
                return Ok(false);
            };
            reader.seek(chunk.start())?;
            self.end = Some(chunk.end());
        }
    }
}

fn interval(region: &Region) -> Interval {
    let position = |n: u64| Position::new(n as usize).unwrap_or(Position::MIN);
    match region.end {
        Some(end) => (position(region.start)..=position(end)).into(),
        None => (position(region.start)..).into(),
    }
}

pub struct Source {
    pub path: PathBuf,
    pub format: Format,
    pub compression: Compression,
    pub size: u64,
    pub read: Arc<AtomicU64>,
}

impl Source {
    pub fn open(path: PathBuf, format: Option<Format>) -> Result<Self, String> {
        let shown = path.display().to_string();
        let failed = |e: io::Error| format!("Can't read {shown} ({}).", reason(&e));
        let info = std::fs::metadata(&path).map_err(failed)?;
        if !info.is_file() {
            return Err(format!(
                "{shown} isn't a regular file. Give a sequence or annotation file."
            ));
        }
        let kind = path.extension().and_then(|e| e.to_str()).unwrap_or("");
        if format.is_none() && ["bai", "csi", "tbi", "crai", "fai", "gzi"].contains(&kind) {
            return Err(format!("{shown} is an index. Open the file it belongs to."));
        }
        if info.len() == 0 {
            return Err(format!("{shown} is empty."));
        }
        let mut start = Vec::new();
        File::open(&path)
            .map_err(failed)?
            .take(64)
            .read_to_end(&mut start)
            .map_err(failed)?;
        let mut source = Self {
            compression: Compression::sniff(&start),
            format: Format::Bed,
            size: info.len(),
            read: Arc::default(),
            path,
        };
        source.format = match format {
            Some(format) => format,
            None => {
                let mut start = Vec::new();
                let read = source
                    .decoded()
                    .and_then(|r| r.take(65536).read_to_end(&mut start));
                if let Err(e) = read
                    && start.is_empty()
                {
                    return Err(failed(e));
                }
                Format::sniff(&start, &source.path).ok_or_else(|| {
                    format!(
                        "Can't tell what {shown} holds. Name its format with --format: {}.",
                        Format::NAMES
                    )
                })?
            }
        };
        source.read.store(0, Ordering::Relaxed);
        Ok(source)
    }

    fn counted(&self) -> io::Result<Counted> {
        Ok(Counted {
            file: File::open(&self.path)?,
            read: self.read.clone(),
        })
    }

    fn decoded(&self) -> io::Result<Box<dyn BufRead>> {
        const SIZE: usize = 256 * 1024;
        let file = BufReader::with_capacity(SIZE, self.counted()?);
        Ok(match self.compression {
            Compression::None => Box::new(file),
            Compression::Bgzf | Compression::Gzip => Box::new(BufReader::with_capacity(
                SIZE,
                flate2::bufread::MultiGzDecoder::new(file),
            )),
            Compression::Bzip2 => Box::new(BufReader::with_capacity(
                SIZE,
                bzip2::bufread::MultiBzDecoder::new(file),
            )),
            Compression::Xz => Box::new(BufReader::with_capacity(
                SIZE,
                liblzma::bufread::XzDecoder::new_multi_decoder(file),
            )),
            Compression::Zstd => Box::new(BufReader::with_capacity(
                SIZE,
                zstd::Decoder::with_buffer(file)?,
            )),
        })
    }

    fn blocks(&self) -> io::Result<Blocks> {
        Ok(match self.compression {
            Compression::Bgzf => Blocks::Bgzf(Box::new(bgzf::io::Reader::new(BufReader::new(
                self.counted()?,
            )))),
            _ => Blocks::Other(self.decoded()?),
        })
    }

    /// `reads.bam` has its index at `reads.bam.bai` or at `reads.bai`.
    pub fn index(&self) -> Option<PathBuf> {
        let kinds: &[&str] = match self.format {
            Format::Bam | Format::Bcf if self.compression != Compression::Bgzf => return None,
            Format::Bam => &["bai", "csi"],
            Format::Cram => &["crai"],
            Format::Bcf => &["csi"],
            Format::Fasta => &["fai"],
            Format::Fastq => return None,
            _ if self.compression == Compression::Bgzf => &["tbi", "csi"],
            _ => return None,
        };
        kinds.iter().find_map(|kind| {
            let mut beside = self.path.clone().into_os_string();
            beside.push(format!(".{kind}"));
            let instead = self.path.with_extension(kind);
            [PathBuf::from(beside), instead]
                .into_iter()
                .find(|p| p.is_file())
        })
    }

    fn check(&self, sink: &mut dyn Sink) {
        if self.compression == Compression::Bgzf {
            let end = File::open(&self.path).and_then(|mut file| {
                let mut end = Vec::new();
                file.seek(SeekFrom::End(
                    -(BGZF_END.len() as i64).min(self.size as i64),
                ))?;
                file.read_to_end(&mut end)?;
                Ok(end)
            });
            if end.is_ok_and(|end| end != BGZF_END) {
                sink.note("The file has no BGZF end marker, so it may be cut short.".into());
            }
        }
        let changed = |p: &Path| p.metadata().and_then(|m| m.modified()).ok();
        if let Some(index) = self.index()
            && changed(&index) < changed(&self.path)
        {
            sink.note(format!(
                "{} is older than the file. Rebuild it if a region looks wrong.",
                name(&index)
            ));
        }
    }

    pub fn stream(
        &self,
        region: Option<&str>,
        reference: Option<&Path>,
        sink: &mut dyn Sink,
    ) -> Result<(), String> {
        self.check(sink);
        // The CRAM and BCF decoders panic on some damaged files.
        catch_unwind(AssertUnwindSafe(|| self.records(region, reference, sink))).unwrap_or_else(
            |_| Err("Stopped at data that can't be decoded. The file may be damaged.".into()),
        )
    }

    fn records(
        &self,
        region: Option<&str>,
        reference: Option<&Path>,
        sink: &mut dyn Sink,
    ) -> Result<(), String> {
        match self.format {
            Format::Fasta => self.fasta(region, sink),
            Format::Fastq if region.is_some() => {
                Err("FASTQ reads have no positions, so --region can't be used.".into())
            }
            Format::Fastq => self.fastq(sink).map_err(|e| stopped(&e)),
            Format::Bam => self.bam(region, sink),
            Format::Bcf => self.bcf(region, sink),
            Format::Cram => self.cram(region, reference, sink),
            _ => self.text(region, sink),
        }
    }

    fn load_index(&self, path: &Path) -> io::Result<Box<dyn BinningIndex>> {
        Ok(match path.extension().and_then(|e| e.to_str()) {
            Some("bai") => Box::new(noodles::bam::bai::fs::read(path)?),
            Some("tbi") => Box::new(tabix::fs::read(path)?),
            _ => Box::new(csi::fs::read(path)?),
        })
    }

    /// Finds the region's chunks. `id` gives a sequence's place in the file's
    /// own header, for an index that has no names.
    fn chunks(
        &self,
        region: Option<&Region>,
        id: impl Fn(&str) -> Option<usize>,
    ) -> Result<(Chunks, Option<PathBuf>), String> {
        let (Some(region), Some(path)) = (region, self.index()) else {
            return Ok((Chunks::all(), None));
        };
        let failed = |e: io::Error| bad_index(&path, &e);
        let index = self.load_index(&path).map_err(failed)?;
        let id = match index.header() {
            Some(header) => {
                let names = header.reference_sequence_names();
                let names: Vec<String> = names.iter().map(ToString::to_string).collect();
                match names.iter().position(|n| *n == region.name) {
                    Some(id) => Some(id),
                    None => return Err(missing(region, &names)),
                }
            }
            None => id(&region.name),
        };
        let chunks = match id {
            Some(id) => Chunks::new(&*index, id, region).map_err(failed)?,
            None => Chunks::all(),
        };
        Ok((chunks, Some(path)))
    }

    fn text(&self, wanted: Option<&str>, sink: &mut dyn Sink) -> Result<(), String> {
        let failed = |e: io::Error| stopped(&e);
        let mut plain = self.decoded().map_err(failed)?;
        let mut header = Vec::new();
        let mut line = String::new();
        // `line` holds the first record after this loop.
        while next_line(&mut plain, &mut line).map_err(failed)? {
            if !line.is_empty() && !self.format.is_header(&line) {
                break;
            }
            if !line.is_empty() {
                header.push(std::mem::take(&mut line));
            }
        }
        let mut known = names(self.format, &header);
        if known.is_empty()
            && wanted.is_some()
            && let Some(path) = self.index()
        {
            let index = self.load_index(&path).map_err(|e| bad_index(&path, &e))?;
            if let Some(header) = index.header() {
                known = header
                    .reference_sequence_names()
                    .iter()
                    .map(ToString::to_string)
                    .collect();
            }
        }
        let region = parse(wanted, &known, self.format.is_alignment())?;
        let id = |name: &str| known.iter().position(|k| k == name);
        let (mut chunks, index) = self.chunks(region.as_ref(), id)?;
        sink.header(header, region.as_ref(), index.as_deref());

        let mut give = |line: &str| {
            let inside = |r: &Region| locate(self.format, line).is_some_and(|at| r.overlaps(at));
            region.as_ref().is_some_and(|r| !inside(r))
                || sink.record(Record::Line(line.to_owned()))
        };
        if !chunks.all {
            let mut reader = self.blocks().map_err(failed)?;
            while chunks.ready(&mut reader).map_err(failed)?
                && next_line(&mut reader, &mut line).map_err(failed)?
            {
                if !line.is_empty() && !self.format.is_header(&line) && !give(&line) {
                    break;
                }
            }
            return Ok(());
        }
        loop {
            if line == "##FASTA" || line.starts_with('>') {
                sink.note("The sequences after ##FASTA aren't shown.".into());
                break;
            }
            if !line.is_empty() && !self.format.is_header(&line) && !give(&line) {
                break;
            }
            if !next_line(&mut plain, &mut line).map_err(failed)? {
                break;
            }
        }
        Ok(())
    }

    fn bam(&self, wanted: Option<&str>, sink: &mut dyn Sink) -> Result<(), String> {
        let failed = |e: io::Error| stopped(&e);
        let mut input = self.blocks().map_err(failed)?;
        let bam::Header { lines, names } = bam::Header::read(&mut input).map_err(failed)?;
        let region = parse(wanted, &names, true)?;
        let id = |name: &str| names.iter().position(|n| n == name);
        let (mut chunks, index) = self.chunks(region.as_ref(), id)?;
        sink.header(lines, region.as_ref(), index.as_deref());

        let mut buffer = Vec::new();
        while chunks.ready(&mut input).map_err(failed)?
            && let Some(line) = bam::line(&mut input, &names, &mut buffer).map_err(failed)?
        {
            if !give_line(line, self.format, region.as_ref(), sink) {
                break;
            }
        }
        Ok(())
    }

    fn bcf(&self, wanted: Option<&str>, sink: &mut dyn Sink) -> Result<(), String> {
        let failed = |e: io::Error| stopped(&e);
        let mut input = self.blocks().map_err(failed)?;
        let mut start = [0; 5];
        input.read_exact(&mut start).map_err(failed)?;
        // BCF 2.1 has the same layout as 2.2, which is all the reader accepts.
        if start == *b"BCF\x02\x01" {
            start[4] = 2;
        }
        let mut reader = bcf::io::Reader::from(io::Cursor::new(start).chain(input));
        let header = reader.read_header().map_err(failed)?;
        let mut writer = vcf::io::Writer::new(Vec::new());
        writer.write_header(&header).map_err(failed)?;
        let lines = to_lines(writer.get_ref());
        let region = parse(wanted, &names(Format::Vcf, &lines), true)?;
        let id = |name: &str| header.string_maps().contigs().get_index_of(name);
        let (mut chunks, index) = self.chunks(region.as_ref(), id)?;
        sink.header(lines, region.as_ref(), index.as_deref());

        let mut record = bcf::Record::default();
        while chunks.ready(reader.get_mut().get_mut().1).map_err(failed)?
            && reader.read_record(&mut record).map_err(failed)? > 0
        {
            writer.get_mut().clear();
            writer
                .write_variant_record(&header, &record)
                .map_err(failed)?;
            let line = String::from_utf8_lossy(writer.get_ref())
                .trim_end()
                .to_owned();
            if !give_line(line, self.format, region.as_ref(), sink) {
                break;
            }
        }
        Ok(())
    }

    fn cram(
        &self,
        wanted: Option<&str>,
        reference: Option<&Path>,
        sink: &mut dyn Sink,
    ) -> Result<(), String> {
        let failed = |e: io::Error| match (e.kind(), reference) {
            (io::ErrorKind::NotFound, Some(path)) => {
                format!(
                    "{} doesn't have a sequence this file needs. Give the reference it was made with.",
                    name(path)
                )
            }
            _ if e.to_string().contains("checksum mismatch") && reference.is_some() => {
                format!(
                    "Stopped at a checksum that doesn't match ({e}). Check that the reference is the one this file was made with."
                )
            }
            _ => stopped(&e),
        };
        let open = || self.counted().map(BufReader::new);
        let header = noodles::cram::io::Reader::new(open().map_err(failed)?)
            .read_header()
            .map_err(failed)?;
        let lines = cram_header(open().map_err(failed)?).map_err(failed)?;
        let known: Vec<String> = header
            .reference_sequences()
            .keys()
            .map(ToString::to_string)
            .collect();
        let region = parse(wanted, &known, true)?;
        let index = self.index().filter(|_| region.is_some());
        sink.header(lines, region.as_ref(), index.as_deref());

        let guessed = Arc::new(AtomicBool::new(false));
        let (repository, input): (_, Box<dyn ReadSeek>) = match reference {
            Some(path) => (repository(path)?, Box::new(open().map_err(failed)?)),
            None => {
                let lengths = header.reference_sequences().values();
                let longest = lengths.map(|s| usize::from(s.length())).max().unwrap_or(0);
                let unknown = Unknown::new(longest, guessed.clone());
                (
                    fasta::Repository::new(unknown),
                    Box::new(Unchecked::new(open().map_err(failed)?)),
                )
            }
        };
        let mut reader = noodles::cram::io::reader::Builder::default()
            .set_reference_sequence_repository(repository)
            .build_from_reader(input);
        reader.read_header().map_err(failed)?;

        let mut told = false;
        let mut give = |record: RecordBuf| -> io::Result<bool> {
            let hidden = guessed.load(Ordering::Relaxed) && !record.flags().is_unmapped();
            if hidden && !told {
                told = true;
                sink.note("SEQ is `*` because these bases are stored as differences from a reference. Give it with --reference ref.fa.".into());
            }
            Ok(give_line(
                cram::line(&record, &known, hidden),
                self.format,
                region.as_ref(),
                sink,
            ))
        };
        if let (Some(region), Some(path)) = (&region, &index) {
            let entries = noodles::cram::crai::fs::read(path).map_err(|e| bad_index(path, &e))?;
            let id = header
                .reference_sequences()
                .get_index_of(region.name.as_bytes());
            let entries = containers(entries, id.unwrap_or(usize::MAX));
            let target = noodles::core::Region::new(region.name.as_str(), interval(region));
            let query = reader.query(&header, &entries, &target).map_err(failed)?;
            for record in query.records() {
                if !record.and_then(&mut give).map_err(failed)? {
                    break;
                }
            }
            return Ok(());
        }
        for record in reader.records(&header) {
            if !record.and_then(&mut give).map_err(failed)? {
                break;
            }
        }
        Ok(())
    }

    fn fastq(&self, sink: &mut dyn Sink) -> io::Result<()> {
        let mut input = self.decoded()?;
        sink.header(Vec::new(), None, None);
        let mut line = String::new();
        let mut number = 0u64;
        while next_line(&mut input, &mut line)? {
            if line.is_empty() {
                continue;
            }
            number += 1;
            let bad = |what: &str| {
                io::Error::new(io::ErrorKind::InvalidData, format!("read {number} {what}"))
            };
            let title = line
                .strip_prefix('@')
                .ok_or_else(|| bad("doesn't start with `@`"))?;
            let (name, description) = split_title(title);
            let mut bases = Vec::new();
            loop {
                if !next_line(&mut input, &mut line)? {
                    return Err(bad("has no quality line"));
                }
                if line.starts_with('+') {
                    break;
                }
                bases.extend_from_slice(line.as_bytes());
            }
            // Quality can start with `@`, so only its length ends the record.
            let mut scores: Vec<u8> = Vec::with_capacity(bases.len());
            loop {
                if !next_line(&mut input, &mut line)? {
                    if scores.len() < bases.len() {
                        return Err(bad("is cut short"));
                    }
                    break;
                }
                scores.extend(line.bytes().map(|b| b.saturating_sub(33)));
                if scores.len() >= bases.len() {
                    break;
                }
            }
            if scores.len() != bases.len() {
                return Err(bad("has a different number of bases and quality scores"));
            }
            if !sink.record(Record::Fastq(Fastq {
                name,
                description,
                bases,
                scores,
            })) {
                break;
            }
        }
        Ok(())
    }

    fn fasta(&self, wanted: Option<&str>, sink: &mut dyn Sink) -> Result<(), String> {
        let Some(wanted) = wanted else {
            sink.header(Vec::new(), None, None);
            return self.scan_fasta(None, sink).map_err(|e| stopped(&e));
        };
        let seekable = match self.compression {
            Compression::None => true,
            Compression::Bgzf => {
                let mut gzi = self.path.clone().into_os_string();
                gzi.push(".gzi");
                Path::new(&gzi).is_file()
            }
            _ => false,
        };
        let Some(path) = self.index().filter(|_| seekable) else {
            let region = Region::parse(wanted, &[])?;
            sink.header(Vec::new(), Some(&region), None);
            return self
                .scan_fasta(Some(&region), sink)
                .map_err(|e| stopped(&e));
        };
        let failed = |e: io::Error| bad_index(&path, &e);
        let index = fasta::fai::fs::read(&path).map_err(failed)?;
        let known: Vec<String> = index
            .as_ref()
            .iter()
            .map(|r| r.name().to_string())
            .collect();
        let region = parse(Some(wanted), &known, true)?.expect("a region was given");
        let entry = index
            .as_ref()
            .iter()
            .find(|r| r.name() == region.name.as_str());
        let length = entry.map_or(0, |r| r.length());
        sink.header(Vec::new(), Some(&region), Some(&path));
        if region.start > length {
            sink.note(format!("{} ends at {length}.", region.name));
            return Ok(());
        }
        let mut inside = region.clone();
        inside.end = Some(region.end.unwrap_or(length).min(length));
        let mut reader = if self.compression == Compression::Bgzf {
            fasta::io::indexed_reader::Builder::default()
                .set_index(index)
                .build_from_path(&self.path)
        } else {
            // The builder goes by the file name, which can lack `.gz`.
            let file = fasta::io::BufReader::Uncompressed(BufReader::new(
                File::open(&self.path).map_err(failed)?,
            ));
            fasta::io::indexed_reader::Builder::default()
                .set_index(index)
                .build_from_reader(file)
        }
        .map_err(failed)?;
        let target = noodles::core::Region::new(inside.name.as_str(), interval(&inside));
        let found = reader.query(&target).map_err(failed)?;
        let bases: &[u8] = found.sequence().as_ref();
        let mut counts = [0; 256];
        bases.iter().for_each(|b| counts[*b as usize] += 1);
        sink.record(Record::Fasta(Box::new(Fasta {
            name: region.name.clone(),
            description: String::new(),
            length: Some(length),
            start: region.start,
            counts,
            bases: bases[..bases.len().min(PREVIEW)].to_vec(),
        })));
        Ok(())
    }

    /// Goes through the file in pieces, since one line can hold a chromosome.
    fn scan_fasta(&self, region: Option<&Region>, sink: &mut dyn Sink) -> io::Result<()> {
        let mut input = self.decoded()?;
        let mut current: Option<(Fasta, u64)> = None;
        let mut found = false;
        let mut line_start = true;
        let mut finish = |current: Option<(Fasta, u64)>, sink: &mut dyn Sink| -> bool {
            let Some((mut fasta, seen)) = current else {
                return true;
            };
            fasta.length = Some(seen);
            match region {
                None => sink.record(Record::Fasta(Box::new(fasta))),
                Some(region) if region.within(&fasta.name).is_some() => {
                    found = true;
                    if fasta.counted() > 0 {
                        sink.record(Record::Fasta(Box::new(fasta)));
                    } else {
                        sink.note(format!("{} ends at {seen}.", fasta.name));
                    }
                    false
                }
                Some(_) => true,
            }
        };
        loop {
            let piece = input.fill_buf()?;
            if piece.is_empty() {
                break;
            }
            if line_start && matches!(piece[0], b'>' | b';') {
                let comment = piece[0] == b';';
                let mut line = String::new();
                next_line(&mut input, &mut line)?;
                if comment {
                    continue;
                }
                if !finish(current.take(), sink) {
                    return Ok(());
                }
                let (name, description) = split_title(&line[1..]);
                let start = region
                    .and_then(|r| r.within(&name))
                    .map_or(1, |(first, _)| first);
                let fasta = Fasta {
                    name,
                    description,
                    length: None,
                    start,
                    counts: [0; 256],
                    bases: Vec::new(),
                };
                current = Some((fasta, 0));
                continue;
            }
            let (end, used) = match memchr(piece) {
                Some(at) => (at, at + 1),
                None => (piece.len(), piece.len()),
            };
            line_start = used > end;
            if let Some((fasta, seen)) = &mut current {
                let line = &piece[..end];
                let line = if line_start {
                    line.trim_ascii_end()
                } else {
                    line
                };
                let mut add = |line: &[u8]| {
                    let wanted = region.map_or(Some((1, u64::MAX)), |r| r.within(&fasta.name));
                    let (first, last) = wanted.map_or((0, 0), |(first, last)| {
                        let size = line.len() as u64;
                        let skip = (first - 1).saturating_sub(*seen).min(size);
                        (skip as usize, last.saturating_sub(*seen).min(size) as usize)
                    });
                    *seen += line.len() as u64;
                    if first < last {
                        let inside = &line[first..last];
                        inside.iter().for_each(|b| fasta.counts[*b as usize] += 1);
                        let room = PREVIEW.saturating_sub(fasta.bases.len()).min(inside.len());
                        fasta.bases.extend_from_slice(&inside[..room]);
                    }
                };
                // A piece can end between `\r` and `\n`.
                if line.contains(&b'\r') {
                    add(&line
                        .iter()
                        .copied()
                        .filter(|b| *b != b'\r')
                        .collect::<Vec<_>>());
                } else {
                    add(line);
                }
            }
            input.consume(used);
        }
        if finish(current.take(), sink)
            && let Some(region) = region
            && !found
        {
            sink.note(format!("The file has no sequence named {}.", region.name));
        }
        Ok(())
    }
}

fn memchr(piece: &[u8]) -> Option<usize> {
    let at = unsafe { libc::memchr(piece.as_ptr().cast(), i32::from(b'\n'), piece.len()) };
    (!at.is_null()).then(|| at as usize - piece.as_ptr() as usize)
}

fn split_title(title: &str) -> (String, String) {
    let (name, rest) = title.split_once([' ', '\t']).unwrap_or((title, ""));
    (name.to_owned(), rest.trim().to_owned())
}

/// Reads a line without its ending. Gives `false` at the end of the file.
fn next_line(input: &mut (impl BufRead + ?Sized), line: &mut String) -> io::Result<bool> {
    let mut bytes = Vec::new();
    line.clear();
    if input.read_until(b'\n', &mut bytes)? == 0 {
        return Ok(false);
    }
    while matches!(bytes.last(), Some(b'\n' | b'\r')) {
        bytes.pop();
    }
    line.push_str(&String::from_utf8_lossy(&bytes));
    Ok(true)
}

fn give_line(line: String, format: Format, region: Option<&Region>, sink: &mut dyn Sink) -> bool {
    let inside = |r: &Region| locate(format, &line).is_some_and(|at| r.overlaps(at));
    region.is_some_and(|r| !inside(r)) || sink.record(Record::Line(line))
}

fn to_lines(bytes: &[u8]) -> Vec<String> {
    String::from_utf8_lossy(bytes)
        .lines()
        .map(str::to_owned)
        .collect()
}

/// The header text as it is in the file.
fn cram_header(input: impl Read) -> io::Result<Vec<String>> {
    let mut reader = noodles::cram::io::Reader::new(input);
    let mut header = reader.header_reader();
    header.read_magic_number()?;
    header.read_format_version()?;
    header.read_file_id()?;
    let mut container = header.container_reader()?;
    let mut text = Vec::new();
    container.raw_sam_header_reader()?.read_to_end(&mut text)?;
    Ok(to_lines(&text))
}

/// The sequence names a header lists, in order.
pub fn names(format: Format, header: &[String]) -> Vec<String> {
    let listed = |line: &String| {
        if format.is_alignment() {
            let rest = line.strip_prefix("@SQ\t")?;
            return rest
                .split('\t')
                .find_map(|f| f.strip_prefix("SN:"))
                .map(str::to_owned);
        }
        let rest = line.strip_prefix("##contig=<")?;
        let id = &rest[rest.find("ID=")? + 3..];
        Some(id.split([',', '>']).next()?.to_owned())
    };
    header.iter().filter_map(listed).collect()
}

/// `complete` says that a sequence missing from `known` isn't in the file.
fn parse(text: Option<&str>, known: &[String], complete: bool) -> Result<Option<Region>, String> {
    let Some(text) = text else { return Ok(None) };
    let region = Region::parse(text, known)?;
    if complete && !known.is_empty() && !known.contains(&region.name) {
        return Err(missing(&region, known));
    }
    Ok(Some(region))
}

fn missing(region: &Region, known: &[String]) -> String {
    let more = if known.len() > 5 { " and more" } else { "" };
    let some = known.iter().take(5).cloned().collect::<Vec<_>>().join(", ");
    format!(
        "The file has no sequence named {}. It has {some}{more}.",
        region.name
    )
}

fn repository(path: &Path) -> Result<fasta::Repository, String> {
    let failed = |e: io::Error| {
        format!(
            "Can't use the reference {} ({}).",
            path.display(),
            reason(&e)
        )
    };
    let mut start = Vec::new();
    File::open(path)
        .and_then(|f| f.take(64).read_to_end(&mut start))
        .map_err(failed)?;
    let mut fai = path.to_path_buf().into_os_string();
    fai.push(".fai");
    let builder = fasta::io::indexed_reader::Builder::default();
    let builder = if Path::new(&fai).is_file() {
        builder
    } else if Compression::sniff(&start) == Compression::None {
        builder.set_index(fasta::fs::index(path).map_err(failed)?)
    } else {
        return Err(format!(
            "The compressed reference {} needs its .fai and .gzi index. Run `samtools faidx` on it.",
            path.display()
        ));
    };
    let reader = builder.build_from_path(path).map_err(failed)?;
    Ok(fasta::Repository::new(
        fasta::repository::adapters::IndexedReader::new(reader),
    ))
}

pub fn name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into(),
    )
}

fn reason(error: &io::Error) -> String {
    match error.kind() {
        io::ErrorKind::NotFound => "no such file".into(),
        io::ErrorKind::PermissionDenied => "permission denied".into(),
        _ => error.to_string(),
    }
}

fn bad_index(path: &Path, error: &io::Error) -> String {
    format!("Can't use the index {} ({}).", name(path), reason(error))
}

fn stopped(error: &io::Error) -> String {
    match error.kind() {
        io::ErrorKind::UnexpectedEof => "Stopped early: the file is cut short.".into(),
        _ => format!("Stopped early: {}.", reason(error).trim_end_matches('.')),
    }
}
