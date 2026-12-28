//! Whole-file summaries. Alignment counts follow `samtools flagstat`.

use std::collections::{BTreeMap, HashMap};

use crate::format::Format;
use crate::region::{cells, cigar_span, locate};
use crate::source::Record;
use crate::text::{self, Table, commas, percent};
use crate::view::{allele_kind, both, is_protein, mean_quality};

/// How many sequences or types a table lists.
const ROWS: usize = 25;

/// How many read positions the quality profile covers.
const CYCLES: usize = 1000;

/// The most samples with genotype counts.
const SAMPLES: usize = 50;

pub struct Stats {
    format: Format,
    pub samples: Vec<String>,
    total: u64,
    /// How many sequences, reads or features have each length.
    lengths: BTreeMap<u64, u64>,
    bases: [u64; 256],
    /// The sum and count of scores at each read position.
    cycles: Vec<(u64, u64)>,
    scores: [u64; 256],
    read_quality: f64,
    /// Named counts, in the order the view lists them.
    counts: HashMap<&'static str, u64>,
    kinds: HashMap<String, u64>,
    places: HashMap<String, (u64, u64)>,
    order: Vec<String>,
    genotypes: Vec<[u64; 4]>,
}

impl Stats {
    pub fn new(format: Format) -> Self {
        Self {
            format,
            samples: Vec::new(),
            total: 0,
            lengths: BTreeMap::new(),
            bases: [0; 256],
            cycles: Vec::new(),
            scores: [0; 256],
            read_quality: 0.0,
            counts: HashMap::new(),
            kinds: HashMap::new(),
            places: HashMap::new(),
            order: Vec::new(),
            genotypes: Vec::new(),
        }
    }

    fn bump(&mut self, key: &'static str, when: bool) {
        if when {
            *self.counts.entry(key).or_default() += 1;
        }
    }

    fn get(&self, key: &str) -> u64 {
        self.counts.get(key).copied().unwrap_or(0)
    }

    fn place(&mut self, name: &str, size: u64) {
        if !self.places.contains_key(name) {
            self.places.insert(name.to_owned(), (0, 0));
            self.order.push(name.to_owned());
        }
        let entry = self.places.get_mut(name).expect("just added");
        entry.0 += 1;
        entry.1 += size;
    }

    fn kind(&mut self, name: &str) {
        match self.kinds.get_mut(name) {
            Some(n) => *n += 1,
            None => {
                self.kinds.insert(name.to_owned(), 1);
            }
        }
    }

    fn quality(&mut self, scores: &[u8]) {
        for (i, q) in scores.iter().enumerate() {
            self.scores[*q as usize] += 1;
            if i < CYCLES {
                if self.cycles.len() == i {
                    self.cycles.push((0, 0));
                }
                self.cycles[i].0 += u64::from(*q);
                self.cycles[i].1 += 1;
            }
        }
    }

    pub fn add(&mut self, record: &Record) {
        self.total += 1;
        match record {
            Record::Fasta(f) => {
                *self.lengths.entry(f.counted()).or_default() += 1;
                for (sum, n) in self.bases.iter_mut().zip(&f.counts) {
                    *sum += n;
                }
            }
            Record::Fastq(f) => {
                *self.lengths.entry(f.bases.len() as u64).or_default() += 1;
                f.bases.iter().for_each(|b| self.bases[*b as usize] += 1);
                self.quality(&f.scores);
                self.read_quality += mean_quality(&f.scores).unwrap_or(0.0);
            }
            Record::Line(line) => {
                let cells = cells(self.format, line);
                if self.format.is_alignment() {
                    self.alignment(&cells);
                } else if self.format.is_variant() {
                    self.variant(&cells);
                } else if let Some((name, start, end)) = locate(self.format, line) {
                    let empty = self.format == Format::Bed && cells[1] == cells[2];
                    let size = if empty {
                        0
                    } else {
                        (end + 1).saturating_sub(start)
                    };
                    *self.lengths.entry(size).or_default() += 1;
                    self.place(name, size);
                    if self.format != Format::Bed {
                        self.kind(cells[2]);
                    }
                    let strand = cells.get(if self.format == Format::Bed { 5 } else { 6 });
                    self.bump("forward", strand == Some(&"+"));
                    self.bump("reverse", strand == Some(&"-"));
                } else {
                    self.bump("unreadable", true);
                }
            }
        }
    }

    fn alignment(&mut self, cells: &[&str]) {
        let flag = cells.get(1).and_then(|f| f.parse::<u16>().ok());
        let (Some(flag), true) = (flag, cells.len() >= 11) else {
            return self.bump("unreadable", true);
        };
        let has = |bit: u16| flag & bit != 0;
        let mapped = !has(4);
        self.bump("secondary", has(0x100));
        self.bump("supplementary", has(0x800));
        self.bump("duplicates", has(0x400));
        self.bump("failed", has(0x200));
        self.bump("mapped", mapped);
        if mapped {
            self.place(cells[2], cigar_span(cells[5]));
        }
        if has(0x900) {
            return;
        }
        self.bump("primary", true);
        self.bump("primary mapped", mapped);
        self.bump("primary duplicates", has(0x400));
        self.bump(
            "mapped at 30",
            mapped && cells[4].parse::<u8>().is_ok_and(|q| (30..255).contains(&q)),
        );
        if cells[9] != "*" {
            *self.lengths.entry(cells[9].len() as u64).or_default() += 1;
            cells[9].bytes().for_each(|b| self.bases[b as usize] += 1);
        }
        if has(1) {
            self.bump("paired", true);
            self.bump("proper", has(2) && mapped);
            self.bump("both mapped", mapped && !has(8));
            self.bump("singletons", mapped && has(8));
            let elsewhere = mapped && !has(8) && cells[6] != "=" && cells[6] != cells[2];
            self.bump("elsewhere", elsewhere);
        }
    }

    fn variant(&mut self, cells: &[&str]) {
        if cells.len() < 8 {
            return self.bump("unreadable", true);
        }
        self.place(cells[0], 0);
        self.bump("multiallelic", cells[4].contains(','));
        self.bump("pass", cells[6] == "PASS");
        self.bump("unfiltered", cells[6] == ".");
        for filter in cells[6].split(';').filter(|f| !matches!(*f, "PASS" | ".")) {
            self.kind(&format!("filter {filter}"));
        }
        for alt in cells[4].split(',') {
            let kind = allele_kind(cells[3], alt);
            self.kind(kind);
            if kind == "SNV" {
                let pair = [cells[3], alt].map(str::to_ascii_uppercase);
                let pair = [pair[0].as_str(), pair[1].as_str()];
                let transition = matches!(pair, ["A", "G"] | ["G", "A"] | ["C", "T"] | ["T", "C"]);
                self.bump(
                    if transition {
                        "transitions"
                    } else {
                        "transversions"
                    },
                    true,
                );
            }
        }
        if cells
            .get(8)
            .is_some_and(|f| f.split(':').next() == Some("GT"))
        {
            let count = (cells.len() - 9).min(SAMPLES);
            if self.genotypes.len() < count {
                self.genotypes.resize(count, [0; 4]);
            }
            for (cell, counts) in cells[9..].iter().zip(&mut self.genotypes) {
                let genotype = cell.split(':').next().unwrap_or(".");
                let mut alleles = genotype.split(['/', '|']).filter(|a| !a.is_empty());
                let first = alleles.next().unwrap_or(".");
                let same = alleles.clone().all(|a| a == first);
                let kind = if first == "." || alleles.any(|a| a == ".") {
                    3
                } else if !same {
                    1
                } else if first == "0" {
                    0
                } else {
                    2
                };
                counts[kind] += 1;
            }
        }
    }

    /// The length at which the longest items hold `share` of all bases.
    fn n50(&self) -> u64 {
        let half = self.sum().div_ceil(2);
        let mut seen = 0;
        for (length, n) in self.lengths.iter().rev() {
            seen += length * n;
            if seen >= half {
                return *length;
            }
        }
        0
    }

    fn sum(&self) -> u64 {
        self.lengths.iter().map(|(length, n)| length * n).sum()
    }

    fn length_rows(&self, rows: &mut Vec<(String, String)>) {
        let count: u64 = self.lengths.values().sum();
        let (Some((shortest, _)), Some((longest, _))) = (
            self.lengths.first_key_value(),
            self.lengths.last_key_value(),
        ) else {
            return;
        };
        let mean = self.sum() as f64 / count as f64;
        rows.push(("shortest".into(), commas(*shortest)));
        rows.push(("mean length".into(), format!("{mean:.1}")));
        rows.push(("longest".into(), commas(*longest)));
    }

    pub fn lines(&self, width: usize) -> Vec<String> {
        if self.total == 0 {
            return Vec::new();
        }
        let mut rows: Vec<(String, String)> = Vec::new();
        let mut tables: Vec<(&str, Table, usize)> = Vec::new();
        let share = |n: u64, whole: u64| format!("{} ({})", commas(n), percent(n, whole));
        let mut row = |name: &str, value: String| rows.push((name.into(), value));
        match self.format {
            Format::Fasta | Format::Fastq => {
                let protein = self.format == Format::Fasta && is_protein(&self.bases);
                row(
                    if protein { "residues" } else { "bases" },
                    commas(self.sum()),
                );
                if !protein {
                    let gc = both(&self.bases, b"GCS");
                    row("GC", percent(gc, gc + both(&self.bases, b"ATUW")));
                    row("N", share(both(&self.bases, b"N"), self.sum()));
                }
                if self.format == Format::Fasta {
                    row("N50", commas(self.n50()));
                    let lower: u64 = (b'a'..=b'z').map(|b| self.bases[b as usize]).sum();
                    if lower > 0 {
                        row("lower case", share(lower, self.sum()));
                    }
                } else {
                    let scored: u64 = self.scores.iter().sum();
                    let above = |q: usize| self.scores[q..].iter().sum::<u64>();
                    row(
                        "mean read quality",
                        format!("Q{:.1}", self.read_quality / self.total as f64),
                    );
                    row("bases at Q20 or more", percent(above(20), scored));
                    row("bases at Q30 or more", percent(above(30), scored));
                    row("N50", commas(self.n50()));
                }
                self.length_rows(&mut rows);
            }
            Format::Sam | Format::Bam | Format::Cram => {
                let primary = self.get("primary");
                let paired = self.get("paired");
                row("primary", commas(primary));
                row("secondary", commas(self.get("secondary")));
                row("supplementary", commas(self.get("supplementary")));
                row("mapped", share(self.get("mapped"), self.total));
                row("primary mapped", share(self.get("primary mapped"), primary));
                row(
                    "primary at MAPQ 30 or more",
                    share(self.get("mapped at 30"), primary),
                );
                row(
                    "primary duplicates",
                    share(self.get("primary duplicates"), primary),
                );
                row("failed quality checks", commas(self.get("failed")));
                if paired > 0 {
                    row("paired", commas(paired));
                    row("properly paired", share(self.get("proper"), paired));
                    row("both mates mapped", share(self.get("both mapped"), paired));
                    row("mate unmapped", share(self.get("singletons"), paired));
                    row(
                        "mate on another reference",
                        share(self.get("elsewhere"), paired),
                    );
                }
                if self.sum() > 0 {
                    row("bases in primary reads", commas(self.sum()));
                    let gc = both(&self.bases, b"GCS");
                    row("GC", percent(gc, gc + both(&self.bases, b"ATUW")));
                }
                self.length_rows(&mut rows);
                tables.push(self.place_table("Reference", ">aligned bases"));
            }
            Format::Vcf | Format::Bcf => {
                row("PASS", share(self.get("pass"), self.total));
                row(
                    "no filter applied",
                    share(self.get("unfiltered"), self.total),
                );
                row("multiallelic", commas(self.get("multiallelic")));
                let (ti, tv) = (self.get("transitions"), self.get("transversions"));
                if ti + tv > 0 {
                    let ratio = if tv > 0 {
                        format!("{:.2}", ti as f64 / tv as f64)
                    } else {
                        "-".into()
                    };
                    row(
                        "transitions / transversions",
                        format!("{ratio} ({} / {})", commas(ti), commas(tv)),
                    );
                }
                tables.push(self.kind_table("Allele type or filter"));
                if !self.genotypes.is_empty() {
                    let mut table =
                        Table::new(["Sample", ">same as ref", ">het", ">hom alt", ">missing"]);
                    for (i, counts) in self.genotypes.iter().enumerate() {
                        let mut cells = vec![self.samples.get(i).cloned().unwrap_or_default()];
                        cells.extend(counts.map(commas));
                        table.row(cells);
                    }
                    tables.push(("sample", table, self.samples.len().saturating_sub(SAMPLES)));
                }
                tables.push(self.place_table("Sequence", ""));
            }
            _ => {
                row("forward strand", commas(self.get("forward")));
                row("reverse strand", commas(self.get("reverse")));
                row(
                    "total length",
                    format!("{} (overlaps count twice)", commas(self.sum())),
                );
                self.length_rows(&mut rows);
                if self.format != Format::Bed {
                    tables.push(self.kind_table("Type"));
                }
                tables.push(self.place_table("Sequence", ">total length"));
            }
        }
        if self.get("unreadable") > 0 {
            rows.push((
                "lines that can't be read".into(),
                commas(self.get("unreadable")),
            ));
        }
        let size = rows.iter().map(|(k, _)| k.len()).max().unwrap_or(0);
        let mut out: Vec<String> = rows
            .iter()
            .map(|(k, v)| format!("  {k:<size$}  {v}"))
            .collect();
        if !self.cycles.is_empty() {
            let shown = self.cycles.len().min(width);
            let step = self.cycles.len().div_ceil(shown);
            let scores = self.cycles.chunks(step).map(|part| {
                let (sum, n) = part.iter().fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
                (sum / n.max(1)) as u8
            });
            let span = if step == 1 {
                "each".into()
            } else {
                format!("each {step}")
            };
            out.push(String::new());
            out.push(format!(
                "Mean quality at positions 1 to {}, {span}",
                self.cycles.len()
            ));
            out.push(text::blocks(scores));
            out.push(text::LEGEND.into());
        }
        for (noun, table, left) in tables {
            if !table.is_empty() {
                out.push(String::new());
                out.extend(table.lines(width));
                if left > 0 {
                    out.push(format!("{} more", text::count(left as u64, noun)));
                }
            }
        }
        out
    }

    /// Counts for each sequence in file order.
    fn place_table(&self, title: &str, size: &str) -> (&'static str, Table, usize) {
        let mut table = Table::new([title, ">count", size]);
        for name in self.order.iter().take(ROWS) {
            let (n, total) = self.places[name];
            let total = if size.is_empty() {
                String::new()
            } else {
                commas(total)
            };
            table.row(vec![name.clone(), commas(n), total]);
        }
        ("sequence", table, self.order.len().saturating_sub(ROWS))
    }

    fn kind_table(&self, title: &str) -> (&'static str, Table, usize) {
        let mut kinds: Vec<_> = self.kinds.iter().collect();
        kinds.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
        let mut table = Table::new([title, ">count"]);
        for (name, n) in kinds.iter().take(ROWS) {
            table.row(vec![(*name).clone(), commas(**n)]);
        }
        ("type", table, kinds.len().saturating_sub(ROWS))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::source::Fastq;

    fn read(length: usize) -> Record {
        let (name, description) = ("r".into(), String::new());
        Record::Fastq(Fastq {
            name,
            description,
            bases: vec![b'G'; length],
            scores: vec![30; length],
        })
    }

    #[test]
    fn n50_is_the_length_that_covers_half_the_bases() {
        let mut stats = Stats::new(Format::Fastq);
        [2, 3, 4, 5, 6].iter().for_each(|n| stats.add(&read(*n)));
        assert_eq!(stats.n50(), 5);
    }

    #[test]
    fn genotypes_are_sorted_into_four_kinds() {
        let mut stats = Stats::new(Format::Vcf);
        let line = "c\t1\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/0:1\t0|1:2\t1/1:3\t./.:0\t1";
        stats.add(&Record::Line(line.into()));
        assert_eq!(
            stats.genotypes,
            [
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 1],
                [0, 0, 1, 0]
            ]
        );
    }
}
