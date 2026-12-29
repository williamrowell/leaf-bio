# Changelog

## Unreleased

- `--columns` picks the columns of a table, including BAM tags, VCF INFO and FORMAT fields and GFF attributes. The settings `bam_columns`, `vcf_columns`, `bed_columns` and `gff_columns` keep a choice.
- `--width` sets the text width for one run, such as for `| less -S`.
- The alignment table shows tags in place of the CIGAR and sequence, and explains the standard ones above it. Its columns have their SAM names. `--columns +CIGAR,+SEQ` brings the old ones back.
- The detail view of variants explains the sample fields once at the top instead of under every variant.
- The detail view of alignments explains all the standard tags.

## 0.1.0

First release.

- View FASTA, FASTQ, SAM, BAM, CRAM, VCF, BCF, BED, GFF and GTF files, plain or compressed.
- Show records, every field, raw text, the header or a summary of the whole file.
- Show a region, with an index or without one.
- List the files in the current folder with `leaf bio`.
