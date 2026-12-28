//! Turns records into the text Leaf shows. A page is a heading, one block per
//! record and a closing line that says how to see more.

use std::collections::BTreeMap;
use std::path::Path;

use crate::format::Format;
use crate::region::{Region, cells, cigar_span};
use crate::source::{Fasta, Fastq, PREVIEW, Record, name, names};
use crate::stats::Stats;
use crate::text::{self, Table, clean, clip, commas, count, encoded, long, percent};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Records,
    Detail,
    Raw,
    Header,
    Stats,
}

impl Mode {
    pub fn named(name: &str) -> Option<Self> {
        Some(match name {
            "records" => Self::Records,
            "detail" => Self::Detail,
            "raw" => Self::Raw,
            "header" => Self::Header,
            "stats" => Self::Stats,
            _ => return None,
        })
    }
}

/// The most genotype columns in the variant table.
const SAMPLES: usize = 6;

/// How many header entries of one kind are listed.
const ENTRIES: usize = 60;

pub struct View {
    pub mode: Mode,
    pub format: Format,
    pub width: usize,
    pub skip: u64,
    pub limit: usize,
    /// The file name and what is known before reading.
    pub title: Vec<String>,
    pub header: Vec<String>,
    pub notes: Vec<String>,
    pub records: Vec<Record>,
    pub stats: Stats,
    /// How many records went by, including skipped ones.
    pub seen: u64,
    pub more: bool,
    pub started: bool,
    region: Option<String>,
    variants: Meta,
}

/// What a VCF header says about its fields and samples.
#[derive(Default)]
struct Meta {
    info: BTreeMap<String, String>,
    format: BTreeMap<String, String>,
    samples: Vec<String>,
}

impl View {
    pub fn new(
        mode: Mode,
        format: Format,
        width: usize,
        skip: u64,
        limit: usize,
        title: Vec<String>,
    ) -> Self {
        Self {
            mode,
            format,
            width,
            skip,
            limit,
            title,
            header: Vec::new(),
            notes: Vec::new(),
            records: Vec::new(),
            stats: Stats::new(format),
            seen: 0,
            more: false,
            started: false,
            region: None,
            variants: Meta::default(),
        }
    }

    pub fn start(&mut self, header: Vec<String>, region: Option<&Region>, index: Option<&Path>) {
        self.started = true;
        let mut facts = Vec::new();
        if self.format.is_alignment() {
            let fields = |tag: &str| header.iter().filter(|l| l.starts_with(tag)).count() as u64;
            if let Some(order) = header.first().and_then(|l| tag(l, "SO")) {
                facts.push(format!("sorted by {order}").replace("sorted by unsorted", "unsorted"));
            }
            facts.push(count(fields("@SQ\t"), "reference"));
            let mut samples: Vec<_> = header
                .iter()
                .filter(|l| l.starts_with("@RG\t"))
                .filter_map(|l| tag(l, "SM"))
                .collect();
            samples.sort_unstable();
            samples.dedup();
            match samples[..] {
                [] => {}
                [one] => facts.push(format!("sample {one}")),
                _ => facts.push(count(samples.len() as u64, "sample")),
            }
        } else if self.format.is_variant() {
            for line in &header {
                if let Some(rest) = line.strip_prefix("##fileformat=") {
                    facts.push(rest.to_owned());
                } else if let Some((id, about)) = described(line, "##INFO=<") {
                    self.variants.info.insert(id, about);
                } else if let Some((id, about)) = described(line, "##FORMAT=<") {
                    self.variants.format.insert(id, about);
                } else if line.starts_with("#CHROM") {
                    self.variants.samples = line
                        .split('\t')
                        .skip(9)
                        .filter(|s| !s.is_empty())
                        .map(str::to_owned)
                        .collect();
                }
            }
            facts.push(count(self.variants.samples.len() as u64, "sample"));
        }
        self.stats.samples = self.variants.samples.clone();
        if !facts.is_empty() {
            self.title.push(facts.join(" · "));
        }
        if let Some(region) = region {
            let how = index.map_or("scanned, no index".into(), |p| format!("from {}", name(p)));
            self.title.push(format!("Region {region} ({how})"));
            self.region = Some(region.to_string());
        }
        self.header = header;
    }

    /// Takes a record and says whether more are needed.
    pub fn take(&mut self, record: Record) -> bool {
        match self.mode {
            Mode::Header => return false,
            Mode::Stats => {
                self.seen += 1;
                self.stats.add(&record);
                return true;
            }
            _ => {}
        }
        if self.seen >= self.skip {
            if self.records.len() == self.limit {
                self.more = true;
                return false;
            }
            self.records.push(record);
        }
        self.seen += 1;
        true
    }

    /// The text to show now. `done` is false while the file is being read.
    pub fn page(&self, done: bool, again: &str) -> String {
        let mut head: Vec<String> = self
            .title
            .iter()
            .map(|l| clip(&clean(l), self.width))
            .collect();
        head.push(String::new());
        let mut foot = Vec::new();
        let mut blocks = match self.mode {
            Mode::Header => self.header_blocks(),
            Mode::Stats => {
                let note = if done { "" } else { " so far" };
                head.push(format!("{}{note}", count(self.seen, self.format.noun())));
                self.stats.lines(self.width)
            }
            Mode::Raw => self.records.iter().map(|r| self.raw(r)).collect(),
            Mode::Detail => self.records.iter().map(|r| self.detail(r) + "\n").collect(),
            Mode::Records => self.overview(&mut foot),
        };
        for block in &mut blocks {
            *block = clean(block);
        }
        // Keep room for the closing lines.
        let room = text::LIMIT - 4096;
        let mut used = encoded(&head.join("\n"));
        let mut shown = 0;
        for block in &blocks {
            used += encoded(block) + 2;
            if used > room {
                break;
            }
            shown += 1;
        }
        let cut = shown < blocks.len();
        let mut out = head;
        out.extend(blocks.drain(..shown));
        while out.last().is_some_and(|l| l.trim().is_empty()) {
            out.pop();
        }
        if let Some(last) = out.last_mut() {
            last.truncate(last.trim_end().len());
        }
        out.push(String::new());
        out.append(&mut foot);
        if !matches!(self.mode, Mode::Header | Mode::Stats) {
            // A table's first block is its heading.
            let heading = usize::from(self.mode == Mode::Records && self.is_table());
            let shown = shown.saturating_sub(heading) as u64;
            out.push(self.closing(shown, cut, done, again));
        } else if cut {
            out.push("The rest doesn't fit in one view.".into());
        }
        out.extend(self.notes.iter().map(|n| clip(&clean(n), 1000)));
        out.join("\n")
    }

    fn is_table(&self) -> bool {
        !self.records.is_empty() && !matches!(self.format, Format::Fasta | Format::Fastq)
    }

    fn closing(&self, shown: u64, cut: bool, done: bool, again: &str) -> String {
        let noun = self.format.noun();
        if self.records.is_empty() {
            if !done {
                return format!("Reading. {} so far.", count(self.seen, noun));
            }
            let place = self
                .region
                .as_ref()
                .map(|r| format!(" in {r}"))
                .unwrap_or_default();
            return match self.seen {
                0 => format!("No {noun}s{place}."),
                n => format!(
                    "Nothing after --skip {}. There are {}{place}.",
                    self.skip,
                    count(n, noun)
                ),
            };
        }
        let last = self.skip + shown;
        let span = match shown {
            1 => format!("{} {}", title(noun), commas(last)),
            _ => format!(
                "{}s {} to {}",
                title(noun),
                commas(self.skip + 1),
                commas(last)
            ),
        };
        if self.more || cut {
            return format!("{span}. For more: {again} --skip {last}");
        }
        if !done {
            return format!("{} so far.", count(last, noun));
        }
        if self.skip > 0 {
            return format!("{span}, the last.");
        }
        format!("{} in all.", count(last, noun))
    }

    fn raw(&self, record: &Record) -> String {
        match record {
            Record::Line(line) => long(line),
            Record::Fasta(f) => {
                let mut out = format!(">{} {}", f.name, f.description)
                    .trim_end()
                    .to_owned();
                for row in f.bases.chunks(60) {
                    out += "\n";
                    out += &String::from_utf8_lossy(row);
                }
                out + &rest(f)
            }
            Record::Fastq(f) => {
                let scores: String = f
                    .scores
                    .iter()
                    .map(|q| char::from(q.saturating_add(33)))
                    .collect();
                let title = format!("@{} {}", f.name, f.description);
                format!(
                    "{}\n{}\n+\n{}",
                    title.trim_end(),
                    long(&String::from_utf8_lossy(&f.bases)),
                    long(&scores)
                )
            }
        }
    }

    fn overview(&self, foot: &mut Vec<String>) -> Vec<String> {
        if self.records.is_empty() {
            return Vec::new();
        }
        let lines: Vec<Vec<&str>> = self
            .records
            .iter()
            .filter_map(|r| match r {
                Record::Line(line) => Some(cells(self.format, line)),
                _ => None,
            })
            .collect();
        let table = match self.format {
            Format::Fasta | Format::Fastq => {
                if self.format == Format::Fastq {
                    foot.push(text::LEGEND.into());
                }
                return self.records.iter().map(|r| self.sequence(r)).collect();
            }
            Format::Sam | Format::Bam | Format::Cram => alignments(&lines),
            Format::Vcf | Format::Bcf => {
                let left = self.variants.samples.len().saturating_sub(SAMPLES);
                if left > 0 {
                    foot.push(format!(
                        "{} more not shown. Use --view detail or --view raw.",
                        count(left as u64, "sample")
                    ));
                }
                self.variant_table(&lines)
            }
            Format::Bed => {
                foot.push("BED starts count from 0. LENGTH is END minus START.".into());
                intervals(&lines)
            }
            Format::Gff | Format::Gtf => features(&lines),
        };
        table.lines(self.width)
    }

    /// Two or three lines for one FASTA or FASTQ record.
    fn sequence(&self, record: &Record) -> String {
        match record {
            Record::Fasta(f) => {
                let mut facts = vec![length(f)];
                facts.extend(composition(&f.counts));
                let head = clip(&format!("{}  {}", f.name, facts.join(" · ")), self.width);
                let mut out = head;
                if !f.description.is_empty() {
                    out += &format!("\n  {}", clip(&f.description, self.width - 2));
                }
                if self.region.is_some() {
                    out += "\n\n";
                    out += &text::sequence(&f.bases, f.start, self.width).join("\n");
                    return out + &rest(f);
                }
                let mut bases = String::from_utf8_lossy(&f.bases).into_owned();
                if f.counted() > f.bases.len() as u64 {
                    bases.push('…');
                }
                format!("{out}\n  {}\n", clip(&bases, self.width - 2))
            }
            Record::Fastq(f) => {
                let room = self.width - 2;
                let bases = clip(&String::from_utf8_lossy(&f.bases), room);
                let scores = clip(&text::blocks(f.scores.iter().copied()), room);
                let title = clip(&format!("{}  {}", f.name, read_facts(f)), self.width);
                format!("{title}\n  {bases}\n  {scores}\n")
            }
            Record::Line(line) => clip(line, self.width),
        }
    }

    fn detail(&self, record: &Record) -> String {
        match record {
            Record::Fasta(f) => {
                let mut out = format!("{}\n", f.name);
                if !f.description.is_empty() {
                    out += &format!("{}\n", long(&f.description));
                }
                out += &length(f);
                for fact in composition(&f.counts) {
                    out += &format!(" · {fact}");
                }
                out += "\n\n";
                out += &text::sequence(&f.bases, f.start, self.width).join("\n");
                out + &rest(f) + "\n"
            }
            Record::Fastq(f) => {
                let mut out = format!("{}\n", f.name);
                if !f.description.is_empty() {
                    out += &format!("{}\n", long(&f.description));
                }
                out += &format!("{}\n\n", read_facts(f));
                let kept = f.bases.len().min(PREVIEW / 2);
                out += &paired(&f.bases[..kept], &f.scores[..kept], self.width);
                if kept < f.bases.len() {
                    out += &format!("\n{} more bases", commas((f.bases.len() - kept) as u64));
                }
                out + "\n"
            }
            Record::Line(line) => {
                let cells = cells(self.format, line);
                match self.format {
                    Format::Sam | Format::Bam | Format::Cram => self.alignment(&cells),
                    Format::Vcf | Format::Bcf => self.variant(&cells),
                    Format::Bed if cells.len() == 12 => fields(&BED_NAMES, &cells),
                    Format::Bed => fields(&BED_NAMES[..6], &cells),
                    _ => feature(&cells),
                }
            }
        }
    }

    fn alignment(&self, cells: &[&str]) -> String {
        if cells.len() < 11 {
            return long(&cells.join("\t"));
        }
        let flag: u16 = cells[1].parse().unwrap_or(0);
        let start: u64 = cells[3].parse().unwrap_or(0);
        let mut rows = vec![("read", cells[0].to_owned())];
        rows.push(("flag", format!("{flag}: {}", flag_words(flag).join(", "))));
        rows.push((
            "position",
            match flag & 4 {
                0 => format!(
                    "{}:{}-{}",
                    cells[2],
                    commas(start),
                    commas(start + cigar_span(cells[5]).max(1) - 1)
                ),
                _ => "unmapped".into(),
            },
        ));
        rows.push((
            "mapping quality",
            match cells[4] {
                "255" => "255 (not available)".into(),
                q => q.into(),
            },
        ));
        rows.push(("cigar", long(cells[5])));
        if cells[6] != "*" {
            let chromosome = if cells[6] == "=" { cells[2] } else { cells[6] };
            let at = cells[7].parse().map_or(cells[7].into(), commas);
            rows.push((
                "mate",
                format!("{chromosome}:{at}, template length {}", cells[8]),
            ));
        }
        rows.push(("read length", commas(read_length(cells))));
        for field in &cells[11..] {
            let mut parts = field.splitn(3, ':');
            let (tag, _, value) = (
                parts.next().unwrap_or(""),
                parts.next(),
                parts.next().unwrap_or(""),
            );
            let label = tag_name(tag);
            let value = if label.is_empty() {
                long(value)
            } else {
                format!("{} ({label})", long(value))
            };
            rows.push((tag, value));
        }
        let mut out = columns(&rows);
        if cells[9] != "*" {
            let scores: Vec<u8> = match cells[10] {
                "*" => Vec::new(),
                q => q.bytes().map(|b| b.saturating_sub(33)).collect(),
            };
            let bases = cells[9].as_bytes();
            let kept = bases.len().min(PREVIEW / 2);
            out += &format!(
                "\n{}\n",
                paired(
                    &bases[..kept],
                    &scores[..kept.min(scores.len())],
                    self.width
                )
            );
            if kept < bases.len() {
                out += &format!("{} more bases\n", commas((bases.len() - kept) as u64));
            }
        }
        out
    }

    fn variant(&self, cells: &[&str]) -> String {
        if cells.len() < 8 {
            return long(&cells.join("\t"));
        }
        let mut rows = vec![
            (
                "position",
                format!(
                    "{}:{}",
                    cells[0],
                    cells[1].parse().map_or(cells[1].into(), commas)
                ),
            ),
            ("id", cells[2].into()),
            ("change", format!("{} > {}", long(cells[3]), long(cells[4]))),
            ("type", variant_kind(cells[3], cells[4]).into()),
            ("quality", cells[5].into()),
            ("filter", cells[6].into()),
        ];
        for field in cells[7].split(';').filter(|f| *f != "." && !f.is_empty()) {
            let (key, value) = field.split_once('=').unwrap_or((field, "yes"));
            let about = self
                .variants
                .info
                .get(key)
                .map(|a| format!("  ({a})"))
                .unwrap_or_default();
            rows.push((key, long(value) + &about));
        }
        let mut out = columns(&rows);
        if let Some(keys) = cells.get(8) {
            let keys: Vec<&str> = keys.split(':').collect();
            let mut table = Table::new(std::iter::once("sample").chain(keys.iter().copied()));
            for (i, sample) in cells[9..].iter().enumerate().take(ENTRIES) {
                let name = self
                    .variants
                    .samples
                    .get(i)
                    .cloned()
                    .unwrap_or_else(|| format!("sample {}", i + 1));
                let mut row = vec![name];
                row.extend(sample.split(':').map(str::to_owned));
                row.resize(keys.len() + 1, ".".into());
                table.row(row);
            }
            out += &format!("\n{}\n", table.lines(self.width).join("\n"));
            for key in keys {
                if let Some(about) = self.variants.format.get(key) {
                    out += &format!("{key}: {about}\n");
                }
            }
            let left = (cells.len() - 9).saturating_sub(ENTRIES);
            if left > 0 {
                out += &format!("{} more\n", count(left as u64, "sample"));
            }
        }
        out
    }

    fn variant_table(&self, lines: &[Vec<&str>]) -> Table {
        let mut heads: Vec<String> = [
            "CHROM", ">POS", "ID", "REF", "ALT", ">QUAL", "FILTER", "TYPE",
        ]
        .map(String::from)
        .into();
        let shown: Vec<_> = self.variants.samples.iter().take(SAMPLES).collect();
        heads.extend(shown.iter().map(|s| (*s).clone()));
        heads.push("INFO".into());
        let mut table = Table::new(heads);
        for cells in lines {
            let get = |i: usize| cells.get(i).copied().unwrap_or("");
            let mut row: Vec<String> = [0, 1].map(|i| get(i).to_owned()).into();
            row.extend([2, 3, 4].map(|i| clip(get(i), 24)));
            row.extend([
                get(5).to_owned(),
                clip(get(6), 20),
                variant_kind(get(3), get(4)).into(),
            ]);
            let genotyped = get(8).split(':').next() == Some("GT");
            for i in 0..shown.len() {
                let cell = get(9 + i);
                row.push(clip(
                    if genotyped {
                        cell.split(':').next().unwrap_or("")
                    } else {
                        cell
                    },
                    12,
                ));
            }
            row.push(clip(get(7), self.width));
            table.row(row);
        }
        table
    }

    fn header_blocks(&self) -> Vec<String> {
        if self.header.is_empty() {
            return vec![format!(
                "This file has no header. {} files start with their records.",
                self.format.title()
            )];
        }
        let known = names(self.format, &self.header);
        let mut out: Vec<String> = Vec::new();
        let mut section = |name: &str, table: Table, total: usize| {
            if !table.is_empty() {
                out.push(format!("{name} ({})", commas(total as u64)));
                out.extend(table.lines(self.width));
                if total > ENTRIES {
                    out.push(format!("{} more", commas((total - ENTRIES) as u64)));
                }
                out.push(String::new());
            }
        };
        if self.format.is_alignment() {
            let mut table = Table::new(["name", ">length"]);
            let lines = self.header.iter().filter(|l| l.starts_with("@SQ\t"));
            for line in lines.take(ENTRIES) {
                let size = tag(line, "LN").and_then(|n| n.parse().ok()).map(commas);
                table.row(vec![
                    tag(line, "SN").unwrap_or("?").into(),
                    size.unwrap_or_else(|| "?".into()),
                ]);
            }
            section("References", table, known.len());
            for (kind, name, keys) in [
                ("@RG\t", "Read groups", ["ID", "SM", "LB", "PL", "PU"]),
                ("@PG\t", "Programs", ["ID", "PN", "VN", "PP", "CL"]),
            ] {
                let lines: Vec<_> = self.header.iter().filter(|l| l.starts_with(kind)).collect();
                let mut table = Table::new(keys);
                for line in lines.iter().take(ENTRIES) {
                    table.row(
                        keys.iter()
                            .map(|k| tag(line, k).unwrap_or("").to_owned())
                            .collect(),
                    );
                }
                section(name, table, lines.len());
            }
            let other = |l: &&String| !["@SQ\t", "@RG\t", "@PG\t"].iter().any(|k| l.starts_with(k));
            out.extend(self.header.iter().filter(other).map(|l| long(l)));
        } else if self.format.is_variant() {
            let mut table = Table::new(["name", ">length"]);
            for line in self
                .header
                .iter()
                .filter(|l| l.starts_with("##contig=<"))
                .take(ENTRIES)
            {
                let size = attribute(line, "length")
                    .and_then(|n| n.parse().ok())
                    .map(commas);
                table.row(vec![
                    attribute(line, "ID").unwrap_or("?").into(),
                    size.unwrap_or_default(),
                ]);
            }
            section("Contigs", table, known.len());
            for (kind, name) in [
                ("##INFO=<", "Info fields"),
                ("##FORMAT=<", "Sample fields"),
                ("##FILTER=<", "Filters"),
            ] {
                let lines: Vec<_> = self.header.iter().filter(|l| l.starts_with(kind)).collect();
                let mut table = Table::new(["id", "number", "type", "description"]);
                for line in lines.iter().take(ENTRIES) {
                    let get = |key| attribute(line, key).unwrap_or("").to_owned();
                    table.row(vec![
                        get("ID"),
                        get("Number"),
                        get("Type"),
                        get("Description"),
                    ]);
                }
                section(name, table, lines.len());
            }
            let mut table = Table::new(["name"]);
            for sample in self.variants.samples.iter().take(ENTRIES) {
                table.row(vec![sample.clone()]);
            }
            section("Samples", table, self.variants.samples.len());
            let kinds = [
                "##contig=<",
                "##INFO=<",
                "##FORMAT=<",
                "##FILTER=<",
                "#CHROM",
            ];
            let other = |l: &&String| !kinds.iter().any(|k| l.starts_with(k));
            out.extend(self.header.iter().filter(other).map(|l| long(l)));
        } else {
            out.extend(self.header.iter().map(|l| long(l)));
        }
        out
    }
}

fn title(noun: &str) -> String {
    let mut out = noun[..1].to_uppercase();
    out += &noun[1..];
    out
}

fn tag<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    line.split('\t')
        .skip(1)
        .find_map(|f| f.strip_prefix(key)?.strip_prefix(':'))
}

/// Reads `key` from `##INFO=<ID=DP,Description="Depth, raw">`.
fn attribute<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = &line[line.find('<')? + 1..];
    loop {
        let (name, value) = rest.split_once('=')?;
        let (value, after) = match value.strip_prefix('"') {
            Some(quoted) => {
                let end = quoted
                    .char_indices()
                    .find(|(i, c)| *c == '"' && !quoted[..*i].ends_with('\\'))
                    .map_or(quoted.len(), |(i, _)| i);
                (&quoted[..end], quoted.get(end + 1..).unwrap_or(""))
            }
            None => {
                let end = value.find([',', '>']).unwrap_or(value.len());
                (&value[..end], &value[end..])
            }
        };
        if name == key {
            return Some(value);
        }
        rest = after.strip_prefix(',')?;
    }
}

fn described(line: &str, kind: &str) -> Option<(String, String)> {
    line.starts_with(kind).then_some(())?;
    Some((
        attribute(line, "ID")?.into(),
        attribute(line, "Description")?.into(),
    ))
}

fn columns<K: AsRef<str>>(rows: &[(K, String)]) -> String {
    let size = |k: &K| k.as_ref().chars().count();
    let width = rows.iter().map(|(k, _)| size(k)).max().unwrap_or(0).min(24);
    let line = |(k, v): &(K, String)| {
        format!(
            "{}{}  {v}\n",
            k.as_ref(),
            " ".repeat(width.saturating_sub(size(k)))
        )
    };
    rows.iter().map(line).collect()
}

pub fn is_protein(counts: &[u64; 256]) -> bool {
    b"EFILPQZJXO*"
        .iter()
        .any(|b| counts[*b as usize] + counts[b.to_ascii_lowercase() as usize] > 0)
}

pub fn both(counts: &[u64; 256], bases: &[u8]) -> u64 {
    bases
        .iter()
        .map(|b| counts[*b as usize] + counts[b.to_ascii_lowercase() as usize])
        .sum()
}

fn length(f: &Fasta) -> String {
    let unit = if is_protein(&f.counts) { "aa" } else { "bp" };
    match f.length {
        Some(length) if length != f.counted() => {
            format!("{} of {} {unit}", commas(f.counted()), commas(length))
        }
        _ => format!("{} {unit}", commas(f.counted())),
    }
}

fn composition(counts: &[u64; 256]) -> Vec<String> {
    if is_protein(counts) {
        return vec!["protein".into()];
    }
    let gc = both(counts, b"GCS");
    let mut out = vec![format!("GC {}", percent(gc, gc + both(counts, b"ATUW")))];
    let unknown = both(counts, b"N");
    if unknown > 0 {
        out.push(format!("N {}", percent(unknown, counts.iter().sum())));
    }
    out
}

fn rest(f: &Fasta) -> String {
    match f.counted() - f.bases.len() as u64 {
        0 => String::new(),
        n => format!("\n{} more", commas(n)),
    }
}

/// The mean score. Averages error rates, since scores are logarithms.
pub fn mean_quality(scores: &[u8]) -> Option<f64> {
    if scores.is_empty() {
        return None;
    }
    let errors: f64 = scores
        .iter()
        .map(|q| 10f64.powf(-f64::from(*q) / 10.0))
        .sum();
    // Adding zero turns -0.0 into 0.0.
    Some(-10.0 * (errors / scores.len() as f64).log10() + 0.0)
}

fn read_facts(f: &Fastq) -> String {
    let gc = f.bases.iter().filter(|b| b"GCgc".contains(b)).count() as u64;
    let known = f.bases.iter().filter(|b| b"ACGTUacgtu".contains(b)).count() as u64;
    let quality = mean_quality(&f.scores).map_or("-".into(), |q| format!("Q{q:.1}"));
    format!(
        "{} bp · mean {quality} · GC {}",
        commas(f.bases.len() as u64),
        percent(gc, known)
    )
}

/// Bases in numbered rows with their quality underneath.
fn paired(bases: &[u8], scores: &[u8], width: usize) -> String {
    let digits = commas(bases.len() as u64).len();
    let row = (width.saturating_sub(digits + 2) / 10 * 10).clamp(10, 100);
    let mut out = String::new();
    for (i, piece) in bases.chunks(row).enumerate() {
        out += &format!(
            "{:>digits$}  {}\n",
            commas((i * row + 1) as u64),
            String::from_utf8_lossy(piece)
        );
        if let Some(scores) = scores.get(i * row..(i * row + piece.len()).min(scores.len()))
            && !scores.is_empty()
        {
            out += &format!("{:digits$}  {}\n", "", text::blocks(scores.iter().copied()));
        }
    }
    out.trim_end().to_owned()
}

fn read_length(cells: &[&str]) -> u64 {
    if cells[9] != "*" {
        return cells[9].len() as u64;
    }
    let mut total = 0;
    let mut n = 0;
    for c in cells[5].bytes() {
        match c {
            b'0'..=b'9' => n = n * 10 + u64::from(c - b'0'),
            _ => {
                total += if b"MIS=X".contains(&c) { n } else { 0 };
                n = 0;
            }
        }
    }
    total
}

pub const FLAGS: [(u16, &str); 12] = [
    (0x1, "paired"),
    (0x2, "proper pair"),
    (0x4, "unmapped"),
    (0x8, "mate unmapped"),
    (0x10, "reverse strand"),
    (0x20, "mate on reverse strand"),
    (0x40, "first in pair"),
    (0x80, "second in pair"),
    (0x100, "secondary"),
    (0x200, "failed quality checks"),
    (0x400, "duplicate"),
    (0x800, "supplementary"),
];

fn flag_words(flag: u16) -> Vec<&'static str> {
    let words: Vec<_> = FLAGS
        .iter()
        .filter(|(bit, _)| flag & bit != 0)
        .map(|(_, w)| *w)
        .collect();
    if words.is_empty() {
        vec!["mapped to the forward strand"]
    } else {
        words
    }
}

/// A flag in a few characters, such as `R1 + dup`.
fn flag_short(flag: u16) -> String {
    let mut out = Vec::new();
    match flag & 0xc0 {
        0x40 => out.push("R1"),
        0x80 => out.push("R2"),
        _ => {}
    }
    out.push(match flag & 0x14 {
        0 => "+",
        0x10 => "-",
        _ => "unmapped",
    });
    for (bit, word) in [
        (0x100, "sec"),
        (0x800, "supp"),
        (0x400, "dup"),
        (0x200, "fail"),
    ] {
        if flag & bit != 0 {
            out.push(word);
        }
    }
    out.join(" ")
}

fn tag_name(tag: &str) -> &'static str {
    match tag {
        "AS" => "alignment score",
        "BC" => "sample barcode",
        "CB" => "cell barcode",
        "HP" => "haplotype",
        "MC" => "mate CIGAR",
        "MD" => "mismatched positions",
        "MQ" => "mate mapping quality",
        "NH" => "hits for this read",
        "NM" => "edit distance",
        "PS" => "phase set",
        "RG" => "read group",
        "SA" => "other alignments of this read",
        "UB" => "molecular barcode",
        "XS" => "next best score",
        _ => "",
    }
}

fn alignments(lines: &[Vec<&str>]) -> Table {
    let mut table = Table::new([
        "REF", ">POS", "READ", "STRAND", ">MAPQ", "CIGAR", ">TLEN", ">LEN", "SEQ",
    ]);
    for cells in lines {
        if cells.len() < 11 {
            table.row(cells.iter().take(9).map(|c| clip(c, 40)).collect());
            continue;
        }
        let flag = flag_short(cells[1].parse().unwrap_or(0));
        table.row(vec![
            cells[2].into(),
            cells[3].into(),
            clip(cells[0], 40),
            flag,
            cells[4].into(),
            clip(cells[5], 30),
            cells[8].into(),
            read_length(cells).to_string(),
            clip(cells[9], 400),
        ]);
    }
    table
}

pub fn variant_kind(reference: &str, alternates: &str) -> &'static str {
    let mut kinds = alternates.split(',').map(|alt| allele_kind(reference, alt));
    let first = kinds.next().unwrap_or("none");
    if kinds.all(|k| k == first) {
        first
    } else {
        "mixed"
    }
}

pub fn allele_kind(reference: &str, alt: &str) -> &'static str {
    if alt == "." || alt.is_empty() || alt == "<*>" || alt == "<NON_REF>" {
        "none"
    } else if alt == "*" {
        "overlap"
    } else if alt.starts_with('<') {
        "symbolic"
    } else if alt.contains(['[', ']']) || alt.starts_with('.') || alt.ends_with('.') {
        "breakend"
    } else {
        match alt.len().cmp(&reference.len()) {
            std::cmp::Ordering::Greater => "insertion",
            std::cmp::Ordering::Less => "deletion",
            std::cmp::Ordering::Equal if alt.len() == 1 => "SNV",
            std::cmp::Ordering::Equal => "MNV",
        }
    }
}

const BED_NAMES: [&str; 12] = [
    "chrom",
    "start",
    "end",
    "name",
    "score",
    "strand",
    "thick start",
    "thick end",
    "color",
    "blocks",
    "block sizes",
    "block starts",
];

fn intervals(lines: &[Vec<&str>]) -> Table {
    let extra = lines.iter().map(Vec::len).max().unwrap_or(3).clamp(3, 12);
    let mut heads: Vec<String> = ["CHROM", ">START", ">END", ">LENGTH"]
        .map(String::from)
        .into();
    // Other formats based on BED share only the first six columns.
    let named = if extra == 12 { 12 } else { 6 };
    heads.extend((3..extra).map(|i| {
        if i < named {
            BED_NAMES[i].to_uppercase()
        } else {
            format!("COLUMN {}", i + 1)
        }
    }));
    let mut table = Table::new(heads);
    for cells in lines {
        let get = |i: usize| cells.get(i).copied().unwrap_or("");
        let size = get(1).parse::<u64>().ok().zip(get(2).parse::<u64>().ok());
        let size = size.map_or("?".into(), |(s, e)| commas(e.saturating_sub(s)));
        let mut row = vec![get(0).into(), get(1).into(), get(2).into(), size];
        row.extend((3..extra).map(|i| clip(get(i), 40)));
        table.row(row);
    }
    table
}

fn fields(names: &[&str], cells: &[&str]) -> String {
    let label = |i: usize| {
        names
            .get(i)
            .map_or_else(|| format!("column {}", i + 1), |n| (*n).into())
    };
    let rows: Vec<_> = cells
        .iter()
        .enumerate()
        .map(|(i, c)| (label(i), long(c)))
        .collect();
    columns(&rows)
}

/// Attributes from `ID=x;Name=y` or `gene_id "x"; gene_name "y";`.
fn attributes(text: &str) -> Vec<(String, String)> {
    let mut parts = vec![String::new()];
    let mut quoted = false;
    for c in text.chars() {
        match c {
            '"' => quoted = !quoted,
            ';' if !quoted => parts.push(String::new()),
            c => parts.last_mut().expect("never empty").push(c),
        }
    }
    let split = |part: &String| {
        let part = part.trim();
        let (key, value) = part.split_once(['=', ' ']).unwrap_or((part, ""));
        (!key.is_empty()).then(|| (key.to_owned(), unescape(value.trim())))
    };
    parts.iter().filter_map(split).collect()
}

/// GFF3 writes reserved characters as `%2C`.
fn unescape(text: &str) -> String {
    let bytes = text.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let code = (bytes[i] == b'%')
            .then(|| bytes.get(i + 1..i + 3))
            .flatten()
            .and_then(|hex| u8::from_str_radix(std::str::from_utf8(hex).ok()?, 16).ok());
        out.push(code.unwrap_or(bytes[i]));
        i += if code.is_some() { 3 } else { 1 };
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn features(lines: &[Vec<&str>]) -> Table {
    let mut table = Table::new([
        "SEQUENCE",
        "TYPE",
        ">START",
        ">END",
        ">LENGTH",
        "STRAND",
        "NAME",
        "SOURCE",
        "ATTRIBUTES",
    ]);
    for cells in lines {
        let get = |i: usize| cells.get(i).copied().unwrap_or("");
        let all = attributes(get(8));
        let find = |keys: &[&str]| {
            let found = keys
                .iter()
                .find_map(|k| all.iter().find(|(key, v)| key == k && !v.is_empty()));
            found.map(|(_, v)| v.clone()).unwrap_or_default()
        };
        let name = find(&[
            "Name",
            "gene_name",
            "gene",
            "ID",
            "transcript_id",
            "gene_id",
            "Parent",
        ]);
        let size = get(3).parse::<u64>().ok().zip(get(4).parse::<u64>().ok());
        let size = size.map_or("?".into(), |(s, e)| commas((e + 1).saturating_sub(s)));
        let list: Vec<_> = all.iter().map(|(k, v)| format!("{k}={v}")).collect();
        table.row(vec![
            get(0).into(),
            get(2).into(),
            get(3).into(),
            get(4).into(),
            size,
            get(6).into(),
            clip(&name, 40),
            clip(get(1), 20),
            clip(&list.join("; "), 400),
        ]);
    }
    table
}

fn feature(cells: &[&str]) -> String {
    let names = [
        "sequence", "source", "type", "start", "end", "score", "strand", "phase",
    ];
    let mut out = fields(&names, &cells[..cells.len().min(8)]);
    if let Some(text) = cells.get(8) {
        let rows: Vec<_> = attributes(text)
            .into_iter()
            .map(|(k, v)| (format!("  {k}"), long(&v)))
            .collect();
        out += "attributes\n";
        out += &columns(&rows);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_attributes_can_hold_commas_and_escaped_quotes() {
        let line = r#"##INFO=<ID=DP,Number=1,Description="Depth, \"raw\"",Source="x">"#;
        assert_eq!(attribute(line, "Description"), Some(r#"Depth, \"raw\""#));
        assert_eq!(attribute(line, "Source"), Some("x"));
        assert_eq!(attribute(line, "Missing"), None);
    }

    #[test]
    fn gff_and_gtf_attributes_read_the_same_way() {
        let pair = |k: &str, v: &str| (k.to_owned(), v.to_owned());
        assert_eq!(
            attributes("ID=a;Note=b%2Cc"),
            [pair("ID", "a"), pair("Note", "b,c")]
        );
        assert_eq!(
            attributes(r#"gene_id "a"; note "b; c";"#),
            [pair("gene_id", "a"), pair("note", "b; c")]
        );
    }

    #[test]
    fn variants_are_named_by_their_alleles() {
        assert_eq!(variant_kind("A", "G"), "SNV");
        assert_eq!(variant_kind("A", "G,AT"), "mixed");
        assert_eq!(variant_kind("AT", "A"), "deletion");
        assert_eq!(variant_kind("A", "<DEL>"), "symbolic");
        assert_eq!(variant_kind("A", "A[chr2:5["), "breakend");
    }

    #[test]
    fn a_page_stays_under_the_limit_and_says_where_to_resume() {
        let mut view = View::new(Mode::Raw, Format::Bed, 80, 10, 1000, vec!["x".into()]);
        view.start(Vec::new(), None, None);
        for i in 0..1010 {
            view.take(Record::Line(format!(
                "chr1\t{i}\t{}\t{}",
                i + 1,
                "\"".repeat(200)
            )));
        }
        let page = view.page(true, "leaf bio x");
        assert!(encoded(&page) <= text::LIMIT);
        let last: u64 = page.rsplit(' ').next().unwrap().parse().unwrap();
        let shown = page.lines().filter(|l| l.starts_with("chr1")).count() as u64;
        assert_eq!(last, 10 + shown);
    }

    #[test]
    fn mean_quality_averages_error_rates() {
        assert!((mean_quality(&[10, 30]).unwrap() - 12.967).abs() < 0.001);
        assert_eq!(mean_quality(&[]), None);
    }
}
