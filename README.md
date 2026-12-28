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
```

The views are `records`, `detail`, `raw`, `header` and `stats`. Regions are 1-based and include both ends for every format, BED too. `chr1:500` is one position and `chr1:500-` runs to the end. Without an index a region still works, by reading through the file.

In Rex, **Leaf: Bio** asks for the file, region and view.

Defaults go in the file `leaf config path` prints:

```toml
[extensions.bio]
view = "records"
records = 100
reference = "~/refs/GRCh38.fa"
width = 0
```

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
