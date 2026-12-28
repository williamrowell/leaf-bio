//! Regions such as `chr1:1,000-2,000`. Positions are 1-based and inclusive for
//! every format, including BED.

use std::fmt;

use crate::format::Format;

#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub name: String,
    pub start: u64,
    pub end: Option<u64>,
    /// The text as given, when nothing tells whether `HLA-A*01:01` is a name
    /// or a position. A sequence with this whole name also matches.
    text: Option<String>,
}

impl Region {
    pub fn whole(name: &str) -> Self {
        Self {
            name: name.into(),
            start: 1,
            end: None,
            text: None,
        }
    }

    /// `known` holds the file's sequence names, when it lists them. A name can
    /// hold a colon, so a full match comes before a range.
    pub fn parse(text: &str, known: &[String]) -> Result<Self, String> {
        let text = text.trim();
        if known.iter().any(|name| name == text) {
            return Ok(Self::whole(text));
        }
        let Some((name, range)) = text.rsplit_once(':').filter(|(name, _)| !name.is_empty()) else {
            return Ok(Self::whole(text));
        };
        let number = |s: &str| s.replace(',', "").parse::<u64>().ok();
        let parsed = match range.split_once('-') {
            None => number(range).map(|at| (at, Some(at))),
            Some((start, "")) => number(start).map(|at| (at, None)),
            Some((start, end)) => number(start).zip(number(end)).map(|(s, e)| (s, Some(e))),
        };
        match parsed {
            Some((start, end)) if start > 0 && end.is_none_or(|e| e >= start) => {
                let text = known.is_empty().then(|| text.to_owned());
                Ok(Self {
                    name: name.into(),
                    start,
                    end,
                    text,
                })
            }
            Some(_) => Err(format!(
                "Can't use the region {text}. Positions start at 1 and the end can't come before the start."
            )),
            None => Ok(Self::whole(text)),
        }
    }

    /// The wanted first and last position in the sequence with this name.
    pub fn within(&self, name: &str) -> Option<(u64, u64)> {
        if self.text.as_deref() == Some(name) {
            return Some((1, u64::MAX));
        }
        (name == self.name).then(|| (self.start, self.end.unwrap_or(u64::MAX)))
    }

    pub fn overlaps(&self, (name, start, end): (&str, u64, u64)) -> bool {
        self.within(name)
            .is_some_and(|(first, last)| end >= first && start <= last)
    }
}

impl fmt::Display for Region {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.end {
            None if self.start == 1 => write!(f, "{}", self.name),
            None => write!(f, "{}:{}-", self.name, self.start),
            Some(end) if end == self.start => write!(f, "{}:{end}", self.name),
            Some(end) => write!(f, "{}:{}-{end}", self.name, self.start),
        }
    }
}

/// How many reference bases a CIGAR string covers.
pub fn cigar_span(cigar: &str) -> u64 {
    let mut span = 0;
    let mut n = 0;
    for c in cigar.bytes() {
        match c {
            b'0'..=b'9' => n = n * 10 + u64::from(c - b'0'),
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                span += n;
                n = 0;
            }
            _ => n = 0,
        }
    }
    span
}

/// Splits a record into its columns. BED also allows spaces between them.
pub fn cells(format: Format, line: &str) -> Vec<&str> {
    if format == Format::Bed && !line.contains('\t') {
        return line.split_whitespace().collect();
    }
    line.split('\t').collect()
}

/// Where a text record lies: its sequence, first base and last base.
pub fn locate(format: Format, line: &str) -> Option<(&str, u64, u64)> {
    if format == Format::Bed {
        let cells = cells(format, line);
        let start: u64 = cells.get(1)?.parse().ok()?;
        let end: u64 = cells.get(2)?.parse().ok()?;
        return Some((cells[0], start + 1, end.max(start + 1)));
    }
    let mut cells = line.split('\t');
    if format.is_alignment() {
        let name = cells.nth(2)?;
        let start: u64 = cells.next()?.parse().ok()?;
        let span = cigar_span(cells.nth(1)?).max(1);
        return Some((name, start, start + span - 1));
    }
    let name = cells.next()?;
    if format.is_variant() {
        let start: u64 = cells.next()?.parse().ok()?;
        let reference = cells.nth(1)?;
        let info = cells.nth(3).unwrap_or("");
        let end = info
            .split(';')
            .find_map(|f| f.strip_prefix("END=")?.parse().ok());
        let last = start + (reference.len() as u64).max(1) - 1;
        return Some((name, start, end.unwrap_or(last).max(last)));
    }
    let start = cells.nth(2)?.parse().ok()?;
    Some((name, start, cells.next()?.parse().ok()?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_take_commas_open_ends_and_single_positions() {
        let parse = |s| Region::parse(s, &[]).unwrap();
        assert_eq!(parse("chr1:1,000-2,000").to_string(), "chr1:1000-2000");
        assert_eq!(parse("chr1:5").end, Some(5));
        assert_eq!(parse("chr1:5-").end, None);
        assert_eq!(parse("chr1"), Region::whole("chr1"));
        assert!(Region::parse("chr1:9-5", &[]).is_err());
        assert!(Region::parse("chr1:0-5", &[]).is_err());
    }

    #[test]
    fn a_known_name_with_a_colon_is_not_a_range() {
        let known = ["HLA-A*01:01".to_owned()];
        assert_eq!(
            Region::parse("HLA-A*01:01", &known).unwrap(),
            Region::whole(&known[0])
        );
        assert_eq!(Region::parse("HLA-A*01:01:5-9", &known).unwrap().start, 5);
        let unsure = Region::parse("HLA-A*01:01", &[]).unwrap();
        assert!(unsure.overlaps(("HLA-A*01:01", 700, 800)));
        assert!(unsure.overlaps(("HLA-A*01", 1, 1)) && !unsure.overlaps(("HLA-A*01", 2, 9)));
    }

    #[test]
    fn bed_starts_are_shifted_to_match_the_other_formats() {
        assert_eq!(locate(Format::Bed, "c\t9\t20"), Some(("c", 10, 20)));
        assert_eq!(locate(Format::Bed, "c 9  20 name"), Some(("c", 10, 20)));
        assert_eq!(
            locate(Format::Gff, "c\ts\tgene\t10\t20\t."),
            Some(("c", 10, 20))
        );
        assert_eq!(
            locate(Format::Vcf, "c\t10\t.\tACG\tA\t.\t.\tEND=40"),
            Some(("c", 10, 40))
        );
        assert_eq!(
            locate(Format::Sam, "r\t0\tc\t10\t60\t2S5M3D1I2M\t*"),
            Some(("c", 10, 19))
        );
    }
}
