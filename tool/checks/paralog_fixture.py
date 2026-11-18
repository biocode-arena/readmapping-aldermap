"""Generate a paired-read check with similar copies of a supplied reference segment."""
import argparse
import gzip
import random
from pathlib import Path

from long_fixture import load_reference


def mutate(seq, rate, rng):
    return "".join(rng.choice("ACGT".replace(base, "")) if base in "ACGT" and
                   rng.random() < rate else base for base in seq)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--copies", type=int, default=24)
    p.add_argument("--length", type=int, default=100000)
    p.add_argument("--pairs", type=int, default=75000)
    p.add_argument("--read-length", type=int, choices=(100, 150), default=100)
    p.add_argument("--donor-snp", type=float, default=0.020)
    args = p.parse_args()
    dest = args.directory
    dest.mkdir(parents=True, exist_ok=True)
    rng = random.Random(84932)
    seq = max(load_reference(args.reference).values(), key=len)
    origin = len(seq) // 3
    template = seq[origin:origin+args.length]
    refs, donors = [], []
    with (dest / "ref.fa").open("w") as fasta:
        for i in range(args.copies):
            # Every fourth block comes from a distinct piece of the same yeast chromosome.
            blocks = []
            for j in range(0, len(template), 3000):
                size = min(3000, len(template) - j)
                start = rng.randrange(len(seq)-size) if j // 3000 % 4 == 0 else origin+j
                blocks.append(seq[start:start+size])
            reference = mutate("".join(blocks), 0.004, rng)
            refs.append(reference)
            donors.append(mutate(reference, args.donor_snp, rng))
            fasta.write(f">ctg{i+1}\n{reference}\n")
    (dest / "manifest.tsv").write_text("sample\ttech\tfiles\n"
        "copies\tillumina\treads_1.fastq.gz,reads_2.fastq.gz\n")
    complement = str.maketrans("ACGT", "TGCA")
    with gzip.open(dest / "reads_1.fastq.gz", "wt", compresslevel=1) as one, (
        gzip.open(dest / "reads_2.fastq.gz", "wt", compresslevel=1)
    ) as two, (dest / "truth.tsv").open("w") as truth:
        truth.write("pair\tmate\tcontig\tstart0\tend0\tstrand\teligible\n")
        for i in range(1, args.pairs+1):
            c = rng.randrange(args.copies)
            frag = max(180, min(670, int(rng.gauss(370, 65))))
            start = rng.randrange(len(donors[c])-frag+1)
            flip = rng.randrange(2)
            for m, out in enumerate((one, two)):
                rev = m ^ flip
                gap = rng.choice((-2, -1, 1, 2)) if rng.random() < .14 else 0
                span = args.read_length + gap
                r = start+frag-span if rev else start
                region = donors[c][r:r+span]
                query = region.translate(complement)[::-1] if rev else region
                pos = rng.randrange(8, args.read_length - 12)
                if gap > 0:
                    query = query[:pos]+query[pos+gap:]
                if gap < 0:
                    query = query[:pos]+''.join(rng.choices("ACGT", k=-gap))+query[pos:]
                query = mutate(query, .015, rng)
                out.write(f"@r{i}/{m+1}\n{query}\n+\n{'?'*len(query)}\n")
                truth.write(f"{i}\t{m+1}\tctg{c+1}\t{r}\t{r+span}\t"
                            f"{'-' if rev else '+'}\t{int('N' not in refs[c][r:r+span])}\n")


if __name__ == "__main__":
    main()
