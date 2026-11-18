"""Stress equal placements using unchanged reads and repeated supplied FASTA sequence."""
import argparse
import gzip
from pathlib import Path

from long_fixture import load_reference


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", type=Path)
    p.add_argument("sam", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--copies", type=int, default=128)
    p.add_argument("--bases", type=int, default=260000)
    args = p.parse_args()
    refs = load_reference(args.dataset / "ref.fa")
    chrom = max(refs, key=lambda name: len(refs[name]))
    start, end = len(refs[chrom]) // 4, len(refs[chrom]) // 4 + args.bases
    sample = refs[chrom][start:end]
    args.directory.mkdir(parents=True, exist_ok=True)
    with (args.directory / "ref.fa").open("w") as fasta:
        for i in range(args.copies):
            fasta.write(f">ctg{i + 1}\n{sample}\n")
    keep = {}
    with args.sam.open() as sam:
        for row in sam:
            if row.startswith("@"):
                continue
            name, flag, contig, pos, *rest = row.split("\t", 5)
            if contig == chrom and start + 20 < int(pos) < end - 200 and int(flag) & 2:
                keep[name] = keep.get(name, 0) + 1
    for mate in [1, 2]:
        name = f"reads_{mate}.fastq.gz"
        with gzip.open(args.dataset / name, "rt") as src, gzip.open(args.directory / name, "wt") as out:
            for label in src:
                lines = [next(src) for _ in range(3)]
                if keep.get(label.strip()[1:-2]) == 2:
                    out.write(label)
                    out.writelines(lines)
    (args.directory / "manifest.tsv").write_text("sample\ttech\tfiles\n"
        "repeat\tillumina\treads_1.fastq.gz,reads_2.fastq.gz\n")
    print(sum(v == 2 for v in keep.values()), "pairs")


if __name__ == "__main__":
    main()
