//! The columns of the `records` tables: which ones a person asked for, and
//! what each one shows for a record.

use crate::format::Format;
use crate::text::{Table, blocks, clip, commas};
use crate::view::{Meta, attributes, read_length, variant_kind};

/// The most genotype columns that `SAMPLES` stands for.
pub const SAMPLES: usize = 6;

/// The longest tag value that `TAGS` shows.
const SHORT: usize = 12;

/// The columns shown when nobody asks for others.
pub fn defaults(format: Format) -> &'static [&'static str] {
    match format {
        Format::Fasta | Format::Fastq => &[],
        Format::Sam | Format::Bam | Format::Cram => &[
            "RNAME", "POS", "QNAME", "FLAGS", "MAPQ", "TLEN", "LEN", "TAGS",
        ],
        Format::Vcf | Format::Bcf => &[
            "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "TYPE", "SAMPLES", "INFO",
        ],
        // The numbers only show up in files that have those columns.
        Format::Bed => &[
            "CHROM", "START", "END", "LENGTH", "NAME", "SCORE", "STRAND", "7", "8", "9", "10",
            "11", "12",
        ],
        Format::Gff | Format::Gtf => &[
            "SEQUENCE",
            "TYPE",
            "START",
            "END",
            "LENGTH",
            "STRAND",
            "NAME",
            "SOURCE",
            "ATTRIBUTES",
        ],
    }
}

/// The setting that holds a person's own default columns for a format.
pub fn setting(format: Format) -> Option<&'static str> {
    Some(match format {
        Format::Fasta | Format::Fastq => return None,
        Format::Sam | Format::Bam | Format::Cram => "bam_columns",
        Format::Vcf | Format::Bcf => "vcf_columns",
        Format::Bed => "bed_columns",
        Format::Gff | Format::Gtf => "gff_columns",
    })
}

/// Applies `A,B` (only these), `+A` (these too) or `-A` (not this one).
pub fn choose(mut columns: Vec<String>, wanted: &str) -> Vec<String> {
    let items: Vec<&str> = wanted
        .split(',')
        .map(str::trim)
        .filter(|i| !i.is_empty())
        .collect();
    if items.iter().any(|i| !i.starts_with(['+', '-'])) {
        columns.clear();
    }
    for item in items {
        if let Some(name) = item.strip_prefix('-') {
            // `nm` and `NM` are different tags, so an exact match goes first.
            let exact = columns.iter().any(|c| c == name);
            columns.retain(|c| c != name && (exact || !c.eq_ignore_ascii_case(name)));
        } else {
            let name = item.strip_prefix('+').unwrap_or(item);
            if !columns.iter().any(|c| c == name) {
                columns.push(name.to_owned());
            }
        }
    }
    columns
}

type Cell<'a> = Box<dyn Fn(&[&str]) -> String + 'a>;

struct Column<'a> {
    head: String,
    cell: Cell<'a>,
}

fn column<'a>(head: impl Into<String>, cell: impl Fn(&[&str]) -> String + 'a) -> Vec<Column<'a>> {
    vec![Column {
        head: head.into(),
        cell: Box::new(cell),
    }]
}

/// Shows the text of one field.
fn field<'a>(head: &str, index: usize, width: usize) -> Vec<Column<'a>> {
    column(head, move |cells| clip(get(cells, index), width))
}

fn get<'a>(cells: &[&'a str], index: usize) -> &'a str {
    cells.get(index).copied().unwrap_or("")
}

/// The table, and the names of columns the file doesn't have.
pub fn table(
    format: Format,
    lines: &[Vec<&str>],
    wanted: &[String],
    meta: &Meta,
    width: usize,
) -> (Table, Vec<String>) {
    let find = |name: &str| match format {
        Format::Vcf | Format::Bcf => variant(name, lines, meta, width),
        Format::Bed => interval(name, lines, width),
        Format::Gff | Format::Gtf => feature(name, lines, width),
        _ => alignment(name, width),
    };
    // `pos` works for `POS` unless the file has something named `pos`.
    let find = |name: &str| find(name).or_else(|| find(&name.to_ascii_uppercase()));
    let mut columns = Vec::new();
    let mut unknown = Vec::new();
    for name in wanted {
        match find(name) {
            Some(found) => columns.extend(found),
            None if defaults(format).contains(&name.as_str()) => {}
            None => unknown.push(name.clone()),
        }
    }
    if columns.is_empty() {
        columns.extend(
            defaults(format)
                .iter()
                .filter_map(|name| find(name))
                .flatten(),
        );
    }
    let mut table = Table::new(columns.iter().map(|c| c.head.as_str()));
    for cells in lines {
        table.row(columns.iter().map(|c| (c.cell)(cells)).collect());
    }
    (table, unknown)
}

fn alignment<'a>(name: &str, width: usize) -> Option<Vec<Column<'a>>> {
    let number = |index| field(&format!(">{name}"), index, width);
    Some(match name {
        "QNAME" => field(name, 0, 40),
        "FLAG" => number(1),
        "RNAME" => field(name, 2, width),
        "POS" => number(3),
        "MAPQ" => number(4),
        "CIGAR" => field(name, 5, width),
        "RNEXT" => field(name, 6, width),
        "PNEXT" => number(7),
        "TLEN" => number(8),
        "SEQ" => field(name, 9, width),
        "QUAL" => column(name, move |cells| match get(cells, 10) {
            "*" => "*".into(),
            text => clip(&blocks(text.bytes().map(|b| b.saturating_sub(33))), width),
        }),
        "FLAGS" => column(name, |cells| {
            get(cells, 1)
                .parse()
                .map_or_else(|_| "?".into(), flag_short)
        }),
        "END" => column(">END", |cells| {
            let span = crate::region::cigar_span(get(cells, 5)).max(1);
            match get(cells, 3).parse::<u64>() {
                Ok(start) if start > 0 => (start + span - 1).to_string(),
                _ => String::new(),
            }
        }),
        "LEN" => column(">LEN", |cells| match cells.len() {
            0..11 => "?".into(),
            _ => read_length(cells).to_string(),
        }),
        "TAGS" => column(name, |cells| tag_summary(cells.get(11..).unwrap_or(&[]))),
        _ => {
            let bytes = name.as_bytes();
            let tag = bytes.len() == 2
                && bytes[0].is_ascii_alphabetic()
                && bytes[1].is_ascii_alphanumeric();
            if !tag {
                return None;
            }
            let start = format!("{name}:");
            column(name, move |cells| {
                let tags = cells.get(11..).unwrap_or(&[]);
                let value = tags
                    .iter()
                    .find_map(|t| Some(t.strip_prefix(&start)?.split_once(':')?.1));
                clip(value.unwrap_or(""), width)
            })
        }
    })
}

/// Splits a tag into its name and value, with no value for a long one.
fn short_tag(tag: &str) -> (&str, Option<&str>) {
    let mut parts = tag.splitn(3, ':');
    let name = parts.next().unwrap_or("");
    let kind = parts.next().unwrap_or("");
    let value = parts.next().unwrap_or("");
    let long = kind == "B" || ALWAYS_LONG.contains(&name) || value.chars().count() > SHORT;
    (name, (!long).then_some(value))
}

/// Short tags as `NM:1` and long ones as `[MD]`. A narrow table cuts the end
/// off, so tags with a shared meaning go first and private ones last.
fn tag_summary(tags: &[&str]) -> String {
    let mut parts: Vec<(u8, String)> = tags
        .iter()
        .map(|tag| match short_tag(tag) {
            (name, None) => (1, format!("[{name}]")),
            (name, Some(value)) => {
                let place = if tag_meaning(name).is_some() { 0 } else { 2 };
                (place, format!("{name}:{value}"))
            }
        })
        .collect();
    parts.sort_by_key(|(place, _)| *place);
    let parts: Vec<String> = parts.into_iter().map(|(_, text)| text).collect();
    parts.join(" ")
}

/// Tags whose size varies a lot. Their values stay out of the summary even
/// when one is short, so that the column looks the same from read to read.
const ALWAYS_LONG: [&str; 21] = [
    "BQ", "CO", "CQ", "CS", "CT", "CY", "E2", "MC", "MD", "ML", "MM", "OA", "OC", "OQ", "PT", "Q2",
    "QT", "QX", "R2", "SA", "U2",
];

/// What a tag means, from the SAM tags specification. The second list has tags
/// that aren't in it but that common programs share.
pub fn tag_meaning(tag: &str) -> Option<&'static str> {
    const STANDARD: [(&str, &str); 56] = [
        ("AM", "lowest mapping quality in the template"),
        ("AS", "alignment score"),
        ("BC", "sample barcode"),
        ("BQ", "base alignment quality offsets"),
        ("BZ", "quality of the OX barcode"),
        ("CB", "cell barcode"),
        ("CC", "reference of the next hit"),
        ("CG", "CIGAR too long for BAM"),
        ("CM", "color edit distance"),
        ("CO", "comment"),
        ("CP", "position of the next hit"),
        ("CQ", "color qualities"),
        ("CR", "uncorrected cell barcode"),
        ("CS", "color sequence"),
        ("CT", "read annotation"),
        ("CY", "quality of the CR barcode"),
        ("E2", "second most likely bases"),
        ("FI", "index of this segment"),
        ("FS", "segment suffix"),
        ("FZ", "flow signal"),
        ("H0", "perfect hits"),
        ("H1", "hits with 1 difference"),
        ("H2", "hits with 2 differences"),
        ("HI", "index of this hit"),
        ("IH", "hits in the file"),
        ("LB", "library"),
        ("MC", "mate CIGAR"),
        ("MD", "mismatched and deleted bases"),
        ("MI", "molecule"),
        ("ML", "base modification probabilities"),
        ("MM", "base modifications"),
        ("MN", "read length when MM was made"),
        ("MQ", "mate mapping quality"),
        ("NH", "reported alignments of this read"),
        ("NM", "edit distance"),
        ("OA", "original alignment"),
        ("OC", "original CIGAR"),
        ("OP", "original position"),
        ("OQ", "original qualities"),
        ("OX", "original molecular barcode"),
        ("PG", "program"),
        ("PQ", "template likelihood"),
        ("PT", "annotation of read parts"),
        ("PU", "platform unit"),
        ("Q2", "mate qualities"),
        ("QT", "quality of the BC barcode"),
        ("QX", "quality of the RX barcode"),
        ("R2", "mate sequence"),
        ("RG", "read group"),
        ("RX", "molecular barcode"),
        ("SA", "other alignments of a chimeric read"),
        ("SM", "mapping quality on its own"),
        ("TC", "segments in the template"),
        ("TS", "transcript strand"),
        ("U2", "error probability of E2"),
        ("UQ", "segment likelihood"),
    ];
    const COMMON: [(&str, &str); 3] = [
        ("HP", "haplotype"),
        ("PS", "phase set"),
        ("UB", "molecular barcode, corrected"),
    ];
    let all = STANDARD.iter().chain(&COMMON);
    all.into_iter()
        .find(|(name, _)| *name == tag)
        .map(|(_, about)| *about)
}

/// Explains the tags that a table shows, once for all of its rows.
pub fn tag_key(lines: &[Vec<&str>], wanted: &[String], width: usize) -> Vec<String> {
    let every = wanted.iter().any(|w| w.eq_ignore_ascii_case("TAGS"));
    let mut names: Vec<&str> = lines
        .iter()
        .flat_map(|cells| cells.get(11..).unwrap_or(&[]))
        .filter_map(|tag| tag.split(':').next())
        .filter(|name| every || wanted.iter().any(|w| w == name))
        .collect();
    names.sort_unstable();
    names.dedup();
    let known = names
        .iter()
        .filter_map(|name| Some(format!("{name} {}", tag_meaning(name)?)));
    let mut out = wrap("Tags: ", known, width);
    let tags = lines
        .iter()
        .flat_map(|cells| cells.get(11..).unwrap_or(&[]));
    if every
        && let Some(name) = tags
            .map(|t| short_tag(t))
            .find_map(|(n, v)| v.is_none().then_some(n))
    {
        out.push(format!(
            "A tag in brackets has a long value. See it with --detail or a column, such as --columns +{name}."
        ));
    }
    out
}

/// Fills lines with items, and never splits an item.
fn wrap(start: &str, items: impl Iterator<Item = String>, width: usize) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for item in items {
        match out.last_mut() {
            Some(line) if line.chars().count() + item.chars().count() + 3 <= width => {
                *line += " · ";
                *line += &item;
            }
            Some(_) => out.push(" ".repeat(start.len()) + &item),
            None => out.push(start.to_owned() + &item),
        }
    }
    out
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

fn info<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    text.split(';').find_map(|part| match part.split_once('=') {
        Some((name, value)) => (name == key).then_some(value),
        None => (part == key).then_some("yes"),
    })
}

/// One FORMAT value of a sample. `sample` counts from 0.
fn sample_value<'a>(cells: &[&'a str], sample: usize, key: &str) -> &'a str {
    let at = get(cells, 8).split(':').position(|k| k == key);
    at.and_then(|at| get(cells, 9 + sample).split(':').nth(at))
        .unwrap_or("")
}

/// A sample's genotype, or everything it has when there is none.
fn genotype(cells: &[&str], sample: usize) -> String {
    match get(cells, 8).split(':').any(|k| k == "GT") {
        true => clip(sample_value(cells, sample, "GT"), 12),
        false => clip(get(cells, 9 + sample), 12),
    }
}

fn variant<'a>(
    name: &str,
    lines: &[Vec<&str>],
    meta: &'a Meta,
    width: usize,
) -> Option<Vec<Column<'a>>> {
    let shown = || meta.samples.iter().enumerate().take(SAMPLES);
    let from_info = |key: &str| {
        let used = || lines.iter().any(|cells| info(get(cells, 7), key).is_some());
        (meta.info.contains_key(key) || used()).then(|| {
            let key = key.to_owned();
            column(key.clone(), move |cells| {
                clip(info(get(cells, 7), &key).unwrap_or(""), width)
            })
        })
    };
    Some(match name {
        "CHROM" => field(name, 0, width),
        "POS" => field(">POS", 1, width),
        "ID" | "REF" | "ALT" => {
            let index = 2 + ["ID", "REF", "ALT"].iter().position(|n| *n == name)?;
            field(name, index, 24)
        }
        "QUAL" => field(">QUAL", 5, width),
        "FILTER" => field(name, 6, 20),
        "TYPE" => column(name, |cells| {
            variant_kind(get(cells, 3), get(cells, 4)).into()
        }),
        "INFO" => field(name, 7, width),
        "SAMPLES" => shown()
            .flat_map(|(i, sample)| column(sample.as_str(), move |cells| genotype(cells, i)))
            .collect(),
        _ => {
            if let Some(key) = name.strip_prefix("FORMAT/") {
                let used = || {
                    lines
                        .iter()
                        .any(|cells| get(cells, 8).split(':').any(|k| k == key))
                };
                if !meta.format.contains_key(key) && !used() {
                    return None;
                }
                let one = |(i, sample): (usize, &String)| {
                    let key = key.to_owned();
                    column(format!("{sample}:{key}"), move |cells| {
                        clip(sample_value(cells, i, &key), width)
                    })
                };
                return Some(shown().flat_map(one).collect());
            }
            if let Some(key) = name.strip_prefix("INFO/") {
                return from_info(key);
            }
            if let Some(found) = from_info(name) {
                return Some(found);
            }
            let i = meta.samples.iter().position(|s| s == name)?;
            column(name, move |cells| genotype(cells, i))
        }
    })
}

fn length(start: &str, end: &str, both: u64) -> String {
    match (start.parse::<u64>(), end.parse::<u64>()) {
        (Ok(start), Ok(end)) => commas((end + both).saturating_sub(start)),
        _ => "?".into(),
    }
}

fn interval<'a>(name: &str, lines: &[Vec<&str>], width: usize) -> Option<Vec<Column<'a>>> {
    let count = lines.iter().map(Vec::len).max().unwrap_or(3);
    let nth = match name {
        "LENGTH" => {
            return Some(column(">LENGTH", |cells| {
                length(get(cells, 1), get(cells, 2), 0)
            }));
        }
        "START" => return Some(field(">START", 1, width)),
        "END" => return Some(field(">END", 2, width)),
        _ => match name.parse::<usize>() {
            Ok(n) => n.checked_sub(1)?,
            Err(_) => {
                let named = |n: &&str| n.eq_ignore_ascii_case(name);
                let at = crate::view::BED_NAMES.iter().position(named)?;
                // Other formats based on BED share only the first six columns.
                (at < 6 || count == 12).then_some(at)?
            }
        },
    };
    if nth >= count {
        return None;
    }
    let head = match crate::view::BED_NAMES.get(nth) {
        Some(name) if nth < 6 || count == 12 => name.to_uppercase(),
        _ => format!("COLUMN {}", nth + 1),
    };
    Some(field(
        &head,
        nth,
        if nth == 0 { width } else { 40.max(width / 3) },
    ))
}

fn feature<'a>(name: &str, lines: &[Vec<&str>], width: usize) -> Option<Vec<Column<'a>>> {
    let value = |cells: &[&str], keys: &[&str]| {
        let all = attributes(get(cells, 8));
        let found = keys
            .iter()
            .find_map(|k| all.iter().find(|(key, v)| key == k && !v.is_empty()));
        found.map(|(_, v)| v.clone()).unwrap_or_default()
    };
    Some(match name {
        "SEQUENCE" => field(name, 0, width),
        "SOURCE" => field(name, 1, 20),
        "TYPE" => field(name, 2, width),
        "START" => field(">START", 3, width),
        "END" => field(">END", 4, width),
        "LENGTH" => column(">LENGTH", |cells| length(get(cells, 3), get(cells, 4), 1)),
        "SCORE" => field(">SCORE", 5, width),
        "STRAND" => field(name, 6, width),
        "PHASE" => field(name, 7, width),
        "NAME" => column(name, move |cells| {
            let keys = [
                "Name",
                "gene_name",
                "gene",
                "ID",
                "transcript_id",
                "gene_id",
                "Parent",
            ];
            clip(&value(cells, &keys), 40)
        }),
        "ATTRIBUTES" => column(name, move |cells| {
            let all = attributes(get(cells, 8));
            let all: Vec<_> = all.iter().map(|(k, v)| format!("{k}={v}")).collect();
            clip(&all.join("; "), width)
        }),
        _ => {
            if !lines
                .iter()
                .any(|cells| attributes(get(cells, 8)).iter().any(|(k, _)| k == name))
            {
                return None;
            }
            let key = name.to_owned();
            column(name, move |cells| clip(&value(cells, &[&key]), width))
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn list(names: &[&str]) -> Vec<String> {
        names.iter().map(|n| (*n).to_owned()).collect()
    }

    fn show(format: Format, line: &str, names: &[&str], meta: &Meta) -> (Vec<String>, Vec<String>) {
        let lines = vec![line.split('\t').collect()];
        let (table, unknown) = table(format, &lines, &list(names), meta, 200);
        (table.lines(200), unknown)
    }

    #[test]
    fn columns_are_replaced_added_and_removed() {
        let start = || list(&["POS", "TLEN"]);
        assert_eq!(choose(start(), "NM, POS"), ["NM", "POS"]);
        assert_eq!(choose(start(), "+NM,-tlen"), ["POS", "NM"]);
        assert_eq!(choose(start(), "NM,+HP,-NM"), ["HP"]);
        assert_eq!(choose(start(), ""), start());
        assert_eq!(choose(list(&["NM", "nm"]), "-nm"), ["NM"]);
    }

    #[test]
    fn the_tag_summary_puts_shared_tags_first_and_marks_long_ones() {
        let tags = [
            "X0:i:2",
            "MD:Z:100",
            "NM:i:1",
            "SA:Z:chr2,5,+,9M,60,0;",
            "ML:B:C,1,2",
            "XY:Z:much too long for this",
        ];
        assert_eq!(tag_summary(&tags), "NM:1 [MD] [SA] [ML] [XY] X0:2");
    }

    #[test]
    fn a_named_tag_shows_its_whole_value_and_tag_case_matters() {
        let line = "r\t0\tc\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\tnm:i:7";
        let meta = Meta::default();
        let (lines, unknown) = show(
            Format::Bam,
            line,
            &["pos", "END", "MD", "NM", "nm", "WHAT"],
            &meta,
        );
        assert_eq!(
            lines[0].split_whitespace().collect::<Vec<_>>(),
            ["POS", "END", "MD", "NM", "nm"]
        );
        assert_eq!(
            lines[1].split_whitespace().collect::<Vec<_>>(),
            ["5", "8", "4", "7"]
        );
        assert_eq!(unknown, ["WHAT"]);
    }

    #[test]
    fn info_format_and_sample_columns_are_told_apart() {
        let mut meta = Meta {
            samples: list(&["Ada", "Bo"]),
            ..Meta::default()
        };
        meta.info.insert("DP".into(), "Depth".into());
        let line = "c\t5\t.\tA\tG\t9\tPASS\tDP=30;DB\tGT:DP\t0/1:12\t1/1:18";
        let names = ["DP", "DB", "FORMAT/DP", "Bo"];
        let (lines, unknown) = show(Format::Vcf, line, &names, &meta);
        assert_eq!(
            lines[0].split_whitespace().collect::<Vec<_>>(),
            ["DP", "DB", "Ada:DP", "Bo:DP", "Bo"]
        );
        assert_eq!(
            lines[1].split_whitespace().collect::<Vec<_>>(),
            ["30", "yes", "12", "18", "1/1"]
        );
        assert!(unknown.is_empty());
    }

    #[test]
    fn default_columns_that_a_file_lacks_are_left_out_quietly() {
        let (lines, unknown) = show(
            Format::Bed,
            "c\t5\t10\tx",
            defaults(Format::Bed),
            &Meta::default(),
        );
        assert_eq!(
            lines[0].split_whitespace().collect::<Vec<_>>(),
            ["CHROM", "START", "END", "LENGTH", "NAME"]
        );
        assert!(unknown.is_empty());
    }

    #[test]
    fn an_attribute_with_the_exact_name_wins_over_a_column() {
        let line = "c\ts\tgene\t5\t10\t.\t+\t.\tID=a;Name=b;score=7";
        let (lines, _) = show(
            Format::Gff,
            line,
            &["Name", "score", "NAME"],
            &Meta::default(),
        );
        assert_eq!(
            lines[0].split_whitespace().collect::<Vec<_>>(),
            ["Name", "score", "NAME"]
        );
        assert_eq!(
            lines[1].split_whitespace().collect::<Vec<_>>(),
            ["b", "7", "b"]
        );
    }

    #[test]
    fn the_tag_key_lists_only_tags_on_the_page_that_have_a_meaning() {
        let line = "r\t0\tc\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:4\tZZ:i:7";
        let lines = vec![line.split('\t').collect()];
        let key = tag_key(&lines, &list(&["TAGS"]), 100);
        assert_eq!(key[0], "Tags: NM edit distance");
        assert!(tag_key(&lines, &list(&["POS"]), 100).is_empty());
    }
}
