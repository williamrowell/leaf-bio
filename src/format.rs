//! File formats and compression, told apart by content first and then by name.

use std::path::Path;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Fasta,
    Fastq,
    Sam,
    Bam,
    Cram,
    Vcf,
    Bcf,
    Bed,
    Gff,
    Gtf,
}

impl Format {
    pub const NAMES: &str = "fasta, fastq, sam, bam, cram, vcf, bcf, bed, gff or gtf";

    pub fn named(name: &str) -> Option<Self> {
        Some(match name.to_ascii_lowercase().as_str() {
            "fasta" | "fa" | "fna" | "ffn" | "faa" | "frn" | "fas" | "mfa" => Self::Fasta,
            "fastq" | "fq" => Self::Fastq,
            "sam" => Self::Sam,
            "bam" | "ubam" => Self::Bam,
            "cram" => Self::Cram,
            "vcf" | "gvcf" => Self::Vcf,
            "bcf" => Self::Bcf,
            "bed" | "bed3" | "bed4" | "bed6" | "bed12" | "narrowpeak" | "broadpeak"
            | "gappedpeak" | "bedgraph" | "bdg" => Self::Bed,
            "gff" | "gff3" | "gff2" => Self::Gff,
            "gtf" => Self::Gtf,
            _ => return None,
        })
    }

    /// The format a file name suggests, looking past a compression suffix.
    pub fn of_path(path: &Path) -> Option<Self> {
        let name = path.file_name()?.to_str()?.to_ascii_lowercase();
        let name = ["gz", "bgz", "bgzf", "bz2", "xz", "zst"]
            .iter()
            .find_map(|ext| name.strip_suffix(&format!(".{ext}")))
            .unwrap_or(&name);
        Self::named(name.rsplit_once('.')?.1)
    }

    pub fn title(self) -> &'static str {
        match self {
            Self::Fasta => "FASTA sequences",
            Self::Fastq => "FASTQ reads",
            Self::Sam => "SAM alignments",
            Self::Bam => "BAM alignments",
            Self::Cram => "CRAM alignments",
            Self::Vcf => "VCF variants",
            Self::Bcf => "BCF variants",
            Self::Bed => "BED intervals",
            Self::Gff => "GFF features",
            Self::Gtf => "GTF features",
        }
    }

    pub fn noun(self) -> &'static str {
        match self {
            Self::Fasta => "sequence",
            Self::Fastq => "read",
            Self::Sam | Self::Bam | Self::Cram => "alignment",
            Self::Vcf | Self::Bcf => "variant",
            Self::Bed => "interval",
            Self::Gff | Self::Gtf => "feature",
        }
    }

    pub fn is_alignment(self) -> bool {
        matches!(self, Self::Sam | Self::Bam | Self::Cram)
    }

    pub fn is_variant(self) -> bool {
        matches!(self, Self::Vcf | Self::Bcf)
    }

    /// Whether a text line belongs to the header rather than to a record.
    pub fn is_header(self, line: &str) -> bool {
        match self {
            Self::Sam => {
                let b = line.as_bytes();
                b.first() == Some(&b'@') && b.get(3).is_none_or(|c| *c == b'\t')
            }
            Self::Bed => {
                line.starts_with('#') || line.starts_with("track") || line.starts_with("browser")
            }
            _ => line.starts_with('#'),
        }
    }

    /// Recognizes decompressed content. `path` settles what content can't.
    pub fn sniff(start: &[u8], path: &Path) -> Option<Self> {
        for (magic, format) in [
            (&b"BAM\x01"[..], Self::Bam),
            (b"BCF\x02", Self::Bcf),
            (b"CRAM", Self::Cram),
            (b"##fileformat=VCF", Self::Vcf),
            (b"##gff-version", Self::Gff),
        ] {
            if start.starts_with(magic) {
                // `##gff-version 2` also starts some GTF files.
                return Some(match Self::of_path(path) {
                    Some(Self::Gtf) if format == Self::Gff => Self::Gtf,
                    _ => format,
                });
            }
        }
        if start.contains(&0) {
            return None;
        }
        let text = String::from_utf8_lossy(start);
        let first = text.lines().find(|l| !l.trim().is_empty())?;
        if first.starts_with('>') || first.starts_with(';') {
            return Some(Self::Fasta);
        }
        if first.starts_with('@') {
            let sam = ["@HD\t", "@SQ\t", "@RG\t", "@PG\t", "@CO\t"];
            let sam = sam.iter().any(|tag| first.starts_with(tag));
            return Some(if sam { Self::Sam } else { Self::Fastq });
        }
        let binary = [Self::Bam, Self::Bcf, Self::Cram];
        let named = Self::of_path(path).filter(|f| !binary.contains(f));
        if let Some(format) = named.filter(|f| !matches!(f, Self::Fasta | Self::Fastq)) {
            return Some(format);
        }
        let line = text
            .lines()
            .find(|l| !l.trim().is_empty() && !Self::Bed.is_header(l))?;
        let cells: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| cells.get(i).is_some_and(|c| c.parse::<u64>().is_ok());
        if cells.len() >= 11 && number(1) && number(3) && number(4) {
            Some(Self::Sam)
        } else if cells.len() == 9 && number(3) && number(4) {
            Some(if cells[8].contains(" \"") {
                Self::Gtf
            } else {
                Self::Gff
            })
        } else if cells.len() >= 3 && number(1) && number(2) {
            Some(Self::Bed)
        } else {
            None
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    None,
    Bgzf,
    Gzip,
    Bzip2,
    Xz,
    Zstd,
}

impl Compression {
    pub fn sniff(start: &[u8]) -> Self {
        if start.starts_with(b"\x1f\x8b") {
            // BGZF is gzip with a `BC` extra field that holds the block size.
            let bgzf = start.len() >= 14 && start[3] & 4 != 0 && &start[12..14] == b"BC";
            return if bgzf { Self::Bgzf } else { Self::Gzip };
        }
        if start.starts_with(b"BZh") {
            Self::Bzip2
        } else if start.starts_with(b"\xfd7zXZ\0") {
            Self::Xz
        } else if start.starts_with(b"\x28\xb5\x2f\xfd") {
            Self::Zstd
        } else {
            Self::None
        }
    }

    pub fn title(self) -> Option<&'static str> {
        Some(match self {
            Self::None => return None,
            Self::Bgzf => "BGZF",
            Self::Gzip => "gzip",
            Self::Bzip2 => "bzip2",
            Self::Xz => "xz",
            Self::Zstd => "zstd",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sniff(text: &str, name: &str) -> Option<Format> {
        Format::sniff(text.as_bytes(), Path::new(name))
    }

    #[test]
    fn content_wins_over_a_misleading_name() {
        assert_eq!(sniff("##fileformat=VCFv4.2\n", "x.bed"), Some(Format::Vcf));
        assert_eq!(sniff("@HD\tVN:1.6\n", "x"), Some(Format::Sam));
        assert_eq!(
            sniff("@SQread/1\nACGT\n+\nIIII\n", "x"),
            Some(Format::Fastq)
        );
    }

    #[test]
    fn columns_settle_text_without_a_header_or_a_useful_name() {
        assert_eq!(sniff("chr1\t5\t10\n", "x.txt"), Some(Format::Bed));
        let gene = "1\th\tgene\t5\t10\t.\t+\t.\t";
        assert_eq!(
            sniff(&format!("{gene}gene_id \"g\";\n"), "x"),
            Some(Format::Gtf)
        );
        assert_eq!(sniff(&format!("{gene}ID=g\n"), "x"), Some(Format::Gff));
        assert_eq!(sniff("hello world\n", "x.txt"), None);
    }

    #[test]
    fn a_name_is_read_past_its_compression_suffix() {
        assert_eq!(Format::of_path(Path::new("a.b.FQ.gz")), Some(Format::Fastq));
        assert_eq!(Format::of_path(Path::new("a.gz")), None);
    }
}
