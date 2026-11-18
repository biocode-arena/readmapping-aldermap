"""Create deterministic long-read smoke inputs by resampling a supplied FASTA."""
import argparse
import gzip
import random
from pathlib import Path


def load_reference(path):
    entries = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                entries[name] = []
            else:
                entries[name].append(line.strip())
    return {name: "".join(lines) for name, lines in entries.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--count", type=int, default=160)
    parser.add_argument("--shared-snp", type=float, default=0.0,
                        help="substitution probability for the template shared by all reads")
    parser.add_argument("--phred", type=int, choices=range(0,94), default=40,
                        metavar="0..93", help="constant FASTQ quality used for the check")
    args = parser.parse_args()
    refs = load_reference(args.reference)
    donor = refs.copy()
    if args.shared_snp:
        variants = random.Random(4051)
        for name, seq in refs.items():
            donor[name] = "".join(variants.choice("ACGT".replace(base, ""))
                if base in "ACGT" and variants.random() < args.shared_snp else base for base in seq)
    for tech, rate in [("ont", 0.044), ("hifi", 0.008)]:
        rng = random.Random(2131)
        directory = args.directory / tech
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "manifest.tsv").write_text(
            f"sample\ttech\tfiles\ncheck\t{tech}\treads.fastq.gz\n"
        )
        with gzip.open(directory / "reads.fastq.gz", "wt", compresslevel=1) as reads, (
            directory / "truth.tsv"
        ).open("w") as expected:
            expected.write("pair\tmate\tcontig\tstart0\tend0\tstrand\teligible\n")
            for index in range(1, args.count + 1):
                length = [500, 800, 12000, 3000, 95000, 17000][(index - 1) % 6]
                chrom = rng.choice([name for name, seq in refs.items() if len(seq) >= length])
                start = rng.randrange(len(refs[chrom]) - length + 1)
                if index % 13 == 0:
                    start = 0 if index % 2 else len(refs[chrom]) - length
                seq = donor[chrom][start : start + length]
                rev = index % 2 == 0
                if rev:
                    seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                edited = []
                for base in seq:
                    e = rng.random()
                    if e < rate * 0.32:
                        continue
                    if e < rate * 0.72:
                        edited.append(rng.choice("ACGT"))
                    elif e < rate:
                        base = rng.choice("ACGT".replace(base, ""))
                    edited.append(base)
                observed = "".join(edited)
                reads.write(f"@r{index}\n{observed}\n+\n{chr(33+args.phred) * len(observed)}\n")
                expected.write(f"{index}\t1\t{chrom}\t{start}\t{start + length}\t"
                               f"{'-' if rev else '+'}\t{int('N' not in seq)}\n")


if __name__ == "__main__":
    main()
