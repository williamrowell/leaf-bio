# leaf bio

A Leaf extension that views sequence, alignment, variant and annotation files in the terminal.

| Files | Region index it uses |
| --- | --- |
| FASTA | `.fai`, with `.gzi` for BGZF |
| FASTQ | none |
| SAM, BAM | `.bai` or `.csi` for BAM, `.tbi` or `.csi` for BGZF SAM |
| CRAM 3.0 and 3.1 | `.crai` |
| VCF, BCF | `.tbi` or `.csi` for BGZF VCF, `.csi` for BCF |
| BED, GFF, GTF | `.tbi` or `.csi` for BGZF |

Text files can be plain or compressed with gzip, BGZF, bzip2, xz or zstd. The content decides the format, then the name. `--format` overrides both.

## Install

Works on macOS and Linux. Building needs Rust 1.91 or later and a C compiler. The program itself needs nothing else, not even samtools.

```sh
git clone https://github.com/williamrowell/leaf-bio
cd leaf-bio
./build.sh
leaf extension install ./extension
```

Run both again after a change. Leaf keeps a copy of the program, not a link.

## Use

```sh
leaf bio                                   # files in this folder, and the options
leaf bio reads.bam                         # a table of the first 100 alignments
leaf bio reads.bam chr1:1,000-2,000        # a region
leaf bio calls.vcf.gz --detail             # every field, with its meaning from the header
leaf bio reads.fastq.gz --stats            # a summary of the whole file
leaf bio reads.cram --reference ref.fa     # CRAM with its bases
leaf bio genes.gff3 --skip 100             # the next page
leaf bio reads.bam --columns +CIGAR,+HP    # more columns
leaf bio calls.vcf.gz --width 300 | less -S   # a wide table that scrolls sideways
```

The views are `records`, `detail`, `raw`, `header` and `stats`. Regions are 1-based and include both ends for every format, BED too. `chr1:500` is one position and `chr1:500-` runs to the end. Without an index a region still works, by reading through the file.

### Columns

`--columns` picks the columns of the `records` table, in order. `+NAME` adds one to the usual columns and `-NAME` drops one, such as `--columns +NM,-TLEN`.

| Files | Usual columns | Also |
| --- | --- | --- |
| SAM, BAM, CRAM | `RNAME POS QNAME FLAGS MAPQ TLEN LEN TAGS` | `FLAG CIGAR RNEXT PNEXT SEQ QUAL END`, and any tag, such as `NM` |
| VCF, BCF | `CHROM POS ID REF ALT QUAL FILTER TYPE SAMPLES INFO` | any INFO field, such as `DP`, any sample by name, and `FORMAT/DP` for each sample |
| BED | `CHROM START END LENGTH NAME SCORE STRAND` and the rest | a column number, such as `7` |
| GFF, GTF | `SEQUENCE TYPE START END LENGTH STRAND NAME SOURCE ATTRIBUTES` | `SCORE PHASE`, and any attribute, such as `gene_name` |

`FLAGS` gives the read, its strand and marks such as `dup`. `TAGS` gives short tags as `NM:1` and only names long ones, as `[MD]`. A tag with a column of its own shows its whole value. `SAMPLES` and `FORMAT/` cover the first 6 samples. `INFO/DP` works too, for an INFO field with the same name as something else.

In Rex, **Leaf: Bio** asks for the file, region and view.

Defaults go in the file `leaf config path` prints:

```toml
[extensions.bio]
view = "records"
records = 100
reference = "~/refs/GRCh38.fa"
width = 0
bam_columns = "+HP,-TLEN"   # and vcf_columns, bed_columns, gff_columns
```

`--columns` with only `+` and `-` changes these saved columns for one run.

## Limits

- Leaf's extension API shows text without color or keys, so paging is a new command. The last line of each page gives it.
- One page holds 64 KiB. Longer values are cut, and the view says so.
- Opening a file by name, as in `leaf reads.bam`, isn't possible for an extension.
- When the output isn't a terminal, Leaf takes only the first snapshot. A `--stats` run that needs more than 4 seconds then gives partial numbers, marked "so far".
- A CRAM file without its reference shows everything except the bases, unless the file holds them. `NM` and `MD` tags that aren't stored in the file aren't computed.
- Quality scores are read as Phred+33. Old Illumina and Solexa files with an offset of 64 show scores that are too high.
- Files are read locally. There is no network access.

Leaf doesn't tell an extension the current folder or the terminal width. This one reads them from its parent process and terminal, on macOS and Linux.

## Test

```sh
cargo test
python3 tests/samples.py extension/leaf-bio FILE...
uv run --no-project --with pysam python tests/against_htslib.py extension/leaf-bio
```

`samples.py` checks the replies for any files against Leaf's rules. `against_htslib.py` generates files in each format and compares records, regions and counts with htslib.

## License

MIT. Releases include `THIRD_PARTY_LICENSES.txt` for the libraries in the program, mainly [noodles](https://github.com/zaeleus/noodles).
