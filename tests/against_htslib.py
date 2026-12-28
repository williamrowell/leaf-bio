#!/usr/bin/env python3
"""Compares leaf-bio with htslib on generated files: every record, regions
with and without an index, and flagstat. Needs pysam.

    uv run --no-project --with pysam python tests/against_htslib.py extension/leaf-bio [SAMPLE...]

Extra BAM, CRAM and BCF files are compared record by record.
"""
import gzip
import os
import random
import re
import shutil
import sys
import tempfile

import pysam

from samples import check, run

CONTIGS = {"chr1": 60000, "chr2": 30000, "HLA-A*01:01": 3000}


def make(folder):
    """Writes one set of reads and variants in every format."""
    rng = random.Random(7)
    genome = {name: "".join(rng.choices("ACGT", k=size)) for name, size in CONTIGS.items()}
    fasta = f"{folder}/ref.fa"
    with open(fasta, "w") as out:
        for name, bases in genome.items():
            out.write(f">{name} made up\n" + re.sub("(.{70})", r"\1\n", bases).rstrip("\n") + "\n")
    pysam.faidx(fasta)

    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": s} for n, s in CONTIGS.items()],
              "RG": [{"ID": "rg1", "SM": "Ada"}]}
    reads = []
    names = list(CONTIGS)
    for i in range(12000):
        which = rng.choices([0, 1, 2], [6, 3, 1])[0]
        start = rng.randrange(CONTIGS[names[which]] - 150)
        read = pysam.AlignedSegment()
        read.query_name = f"read{i}"
        ref = genome[names[which]]
        style = rng.randrange(5)
        if style == 0:
            bases, cigar = ref[start:start + 40] + "ACG" + ref[start + 40:start + 97], "40M3I57M"
        elif style == 1:
            bases, cigar = ref[start:start + 50] + ref[start + 60:start + 110], "50M10D50M"
        elif style == 2:
            bases, cigar = "TTTTT" + ref[start:start + 95], "5S95M"
        else:
            bases, cigar = ref[start:start + 100], "100M"
        bases = "".join(rng.choice("ACGTN") if rng.random() < .01 else b for b in bases)
        read.query_sequence = bases
        read.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + rng.randrange(2, 41)) for _ in bases))
        read.flag = rng.choice([99, 147, 83, 163, 0, 16, 256, 2048, 1024, 73, 97])
        read.reference_id, read.reference_start = which, start
        read.mapping_quality, read.cigarstring = rng.randrange(61), cigar
        if read.flag & 1:
            read.next_reference_id = which if rng.random() < .9 else (which + 1) % 3
            read.next_reference_start, read.template_length = start + 50, 150
        read.set_tag("RG", "rg1")
        read.set_tag("AS", rng.randrange(-5, 300))
        read.set_tag("XF", 1.5, "f")
        read.set_tag("XB", rng.choice([[1, 2, 300], [-1, 5]]))
        reads.append(read)
    reads.sort(key=lambda r: (r.reference_id, r.reference_start))
    for i in range(300):
        read = pysam.AlignedSegment()
        read.query_name, read.flag, read.query_sequence = f"lost{i}", 4, "ACGTN" * 20
        reads.append(read)
    files = {}
    options = {"bam": ("wb", {}), "sam": ("w", {}), "cram": ("wc", {}),
               "multi.cram": ("wc", {"format_options": [b"slices_per_container=4", b"seqs_per_slice=200", b"multi_seq_per_slice=1"]}),
               "slices.cram": ("wc", {"format_options": [b"slices_per_container=5", b"seqs_per_slice=100"]}),
               "embed.cram": ("wc", {"format_options": [b"embed_ref=1"]}),
               "noref.cram": ("wc", {"format_options": [b"no_ref=1"]}),
               "small.cram": ("wc", {"format_options": [b"version=3.1", b"small=1"]})}
    for name, (mode, extra) in options.items():
        path = files[name] = f"{folder}/reads.{name}"
        with pysam.AlignmentFile(path, mode, header=header, reference_filename=fasta, **extra) as out:
            for read in reads:
                out.write(read)
        if name != "sam":
            pysam.index(path)

    vcf = pysam.VariantHeader()
    for name, size in CONTIGS.items():
        vcf.contigs.add(name, size)
    vcf.info.add("DP", 1, "Integer", "Depth")
    vcf.info.add("AF", "A", "Float", "Allele frequency")
    vcf.info.add("END", 1, "Integer", "End")
    vcf.info.add("DB", 0, "Flag", "Known")
    vcf.filters.add("q10", None, None, "Low quality")
    vcf.formats.add("GT", 1, "String", "Genotype")
    vcf.formats.add("AD", "R", "Integer", "Depths")
    vcf.add_sample("Ada")
    vcf.add_sample("Bo")
    path = f"{folder}/calls.vcf.gz"
    with pysam.VariantFile(path, "wz", header=vcf) as out:
        for name, size in CONTIGS.items():
            for start in sorted(rng.sample(range(size - 60), size // 40)):
                ref = genome[name][start:start + rng.choice([1, 1, 1, 3])]
                alts = [rng.choice([a for a in "ACGT" if a != ref]), ref + "TT"][:rng.choice([1, 2])]
                record = out.new_record(contig=name, start=start, alleles=[ref, *alts], qual=rng.randrange(99),
                                        filter=rng.choice(["PASS", "q10"]))
                record.info["DP"], record.info["AF"] = rng.randrange(400), [0.25] * len(alts)
                if rng.random() < .3:
                    record.info["DB"] = True
                for sample in ("Ada", "Bo"):
                    record.samples[sample]["GT"] = rng.choice([(0, 0), (0, 1), (1, 1), (None, None)])
                    record.samples[sample]["AD"] = [rng.randrange(90) for _ in record.alleles]
                out.write(record)
    pysam.tabix_index(path, preset="vcf")
    files["vcf.gz"] = path
    files["bcf"] = f"{folder}/calls.bcf"
    with pysam.VariantFile(path) as src, pysam.VariantFile(files["bcf"], "wb", header=src.header) as out:
        for record in src:
            out.write(record)
    pysam.tabix_index(files["bcf"], preset="bcf")

    path = f"{folder}/spans.bed"
    with open(path, "w") as out:
        for name, size in CONTIGS.items():
            for i, start in enumerate(sorted(rng.sample(range(size - 500), size // 30))):
                out.write(f"{name}\t{start}\t{start + rng.randrange(1, 500)}\ts{i}\t{i}\t+\n")
    files["bed.gz"] = pysam.tabix_index(path, preset="bed", keep_original=True)
    shutil.copy(fasta, f"{folder}/zipped.fa")
    pysam.tabix_compress(fasta, f"{folder}/zipped.fa.gz")
    pysam.faidx(f"{folder}/zipped.fa.gz")
    return fasta, files, genome


def lines(program, path, *args, limit=10**9):
    """All the records of the raw view, page by page."""
    out, skip = [], 0
    while len(out) < limit:
        reply = check(run(program, path, "--raw", "-n", "1000", "--skip", str(skip), *args)[0])
        assert "text" in reply, reply
        assert "Stopped" not in reply["text"], reply["text"][-300:]
        page = [l for l in reply["text"].split("\n") if l.count("\t") > 1]
        out += page
        skip += len(page)
        if "For more:" not in reply["text"]:
            break
    return out


def tidy(line, hide=False, numbers=False):
    """Hides differences that don't matter: tag order, float digits, hidden bases."""
    cells = line.split("\t")
    if numbers:
        return [re.sub(r"\d+\.\d+(e-?\d+)?", lambda m: f"{float(m[0]):.4g}", c) for c in cells]
    tags = [t for t in cells[11:] if t[:2] not in ("MD", "NM")]
    tags = [f"{t[:5]}{float(t[5:]):.4g}" if t[3:5] == "f:" else t for t in tags]
    if hide and not int(cells[1]) & 4:
        cells[9] = "*"
    return cells[:11] + sorted(tags)


def same(what, ours, theirs):
    assert len(ours) == len(theirs), f"{what}: {len(ours)} records, htslib has {len(theirs)}"
    for a, b in zip(ours, theirs):
        assert a == b, f"{what}:\n  ours   {a}\n  htslib {b}"
    print(f"ok  {what}: {len(ours)} records")


def main():
    program, *samples = map(os.path.abspath, sys.argv[1:])
    start = os.getcwd()
    with tempfile.TemporaryDirectory() as folder:
        fasta, files, genome = make(folder)
        # Leaf doesn't pass on the current folder, so this is found out.
        os.chdir(folder)
        for args in (["reads.bam"], []):
            text = check(run(program, *args)[0])["text"]
            assert "reads.bam" in text, text
        os.chdir(start)
        print("ok  relative path and folder listing")
        regions = ["chr1:20,000-21,000", "chr2", "HLA-A*01:01", "HLA-A*01:01:100-400", "chr2:29000-", "chr1:5000"]
        spans = [("chr1", 19999, 21000), ("chr2", 0, 30000), ("HLA-A*01:01", 0, 3000), ("HLA-A*01:01", 99, 400),
                 ("chr2", 28999, 30000), ("chr1", 4999, 5000)]
        for kind in [k for k in files if k.endswith(("am"))]:
            with pysam.AlignmentFile(files[kind], reference_filename=fasta) as src:
                theirs = [r.to_string() for r in src]
            modes = [("", [])]
            if kind.endswith("cram"):
                modes = [(" with reference", ["--reference", fasta]), (" without reference", [])]
            for label, args in modes:
                hide = label == " without reference" and kind not in ("embed.cram", "noref.cram")
                same(kind + label, [tidy(l) for l in lines(program, files[kind], *args)], [tidy(l, hide) for l in theirs])
            if kind == "sam":
                continue
            with pysam.AlignmentFile(files[kind], reference_filename=fasta) as src:
                for region, span in zip(regions, spans):
                    hits = [tidy(r.to_string()) for r in src.fetch(*span)]
                    ours = [tidy(l) for l in lines(program, files[kind], region, "--reference", fasta)]
                    same(f"{kind} {region}", ours, hits)
        for kind in ("vcf.gz", "bcf"):
            with pysam.VariantFile(files[kind]) as src:
                same(kind, [tidy(l, numbers=True) for l in lines(program, files[kind])],
                     [tidy(str(r).rstrip(), numbers=True) for r in src])
                for region, span in zip(regions, spans):
                    hits = [tidy(str(r).rstrip(), numbers=True) for r in src.fetch(*span)]
                    same(f"{kind} {region}", [tidy(l, numbers=True) for l in lines(program, files[kind], region)], hits)
        with pysam.TabixFile(files["bed.gz"]) as src:
            for region, span in zip(regions, spans):
                same(f"bed.gz {region}", lines(program, files["bed.gz"], region), list(src.fetch(*span)))
                same(f"bed {region}, no index", lines(program, f"{folder}/spans.bed", region), list(src.fetch(*span)))
        plain = f"{folder}/plain.fa.gz"
        with open(fasta, "rb") as src, gzip.open(plain, "wb") as out:
            out.write(src.read())
        for path in (fasta, f"{folder}/zipped.fa.gz", plain, f"{folder}/zipped.fa"):
            for region, (name, start, end) in zip(regions, spans):
                text = check(run(program, path, region, "--raw")[0])["text"]
                bases = "".join(l for l in text.split("\n") if re.fullmatch("[ACGT]+", l))
                assert bases == genome[name][start:end][:12000], (path, region, text[:300])
            print("ok ", os.path.basename(path), "regions")
        for kind in ("bam", "sam", "cram"):
            text = check(run(program, files[kind], "--stats")[0])["text"]
            stat = {}
            for line in pysam.flagstat(files[kind]).splitlines():
                n, name = re.match(r"(\d+) \+ \d+ (.+?)(?: \(|$)", line).groups()
                stat.setdefault(name, int(n))
            ours = dict(re.findall(r"^  (\S.*?)  +([\d,]+)", text, re.M))
            for a, b in [("primary", "primary"), ("secondary", "secondary"), ("supplementary", "supplementary"),
                         ("mapped", "mapped"), ("primary mapped", "primary mapped"), ("primary duplicates", "primary duplicates"),
                         ("paired", "paired in sequencing"), ("properly paired", "properly paired"),
                         ("both mates mapped", "with itself and mate mapped"), ("mate unmapped", "singletons"),
                         ("mate on another reference", "with mate mapped to a different chr")]:
                assert int(ours[a].replace(",", "")) == stat[b], (kind, a, ours[a], stat[b])
            print("ok ", kind, "flagstat")
    for path in samples:
        try:
            if path.endswith("bcf"):
                with pysam.VariantFile(path) as src:
                    theirs = [tidy(str(r).rstrip(), numbers=True) for r in src]
                ours = [tidy(l, numbers=True) for l in lines(program, path)]
            else:
                with pysam.AlignmentFile(path, check_sq=False) as src:
                    theirs = [tidy(r.to_string()) for r in src]
                ours = [tidy(l) for l in lines(program, path)]
        except (OSError, ValueError) as problem:
            print("--  htslib can't read", os.path.basename(path), problem)
            continue
        same(os.path.basename(path), ours, theirs)


if __name__ == "__main__":
    main()
