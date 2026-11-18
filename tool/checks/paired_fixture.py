"""Exercise 150-base pairing, indels and seed-poor mate rescue on a supplied reference."""
import argparse
import gzip
import random
from pathlib import Path

from long_fixture import load_reference


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    dna = load_reference(args.reference)
    rng = random.Random(1937)
    dest = args.directory
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "manifest.tsv").write_text(
        "sample\ttech\tfiles\nwide\tillumina\ta.fq.gz,b.fq.gz\n"
    )
    with gzip.open(dest / "a.fq.gz", "wt") as a, gzip.open(dest / "b.fq.gz", "wt") as b, (
        dest / "truth.tsv"
    ).open("w") as truth:
        truth.write("pair\tmate\tcontig\tstart0\tend0\tstrand\teligible\n")
        for i in range(1, 1025):
            contig = rng.choice([c for c, seq in dna.items() if len(seq) > 2000])
            fragment = max(190, min(750, int(rng.gauss(400, 70))))
            begin = rng.randrange(len(dna[contig]) - fragment)
            swap = rng.randrange(2)
            for m, out in enumerate((a, b)):
                rev = bool(m ^ swap)
                span = 148 if (i+m) % 3 == 0 else 153
                at = begin + fragment - span if rev else begin
                ref = dna[contig][at:at+span]
                seq = ref.translate(str.maketrans("ACGT", "TGCA"))[::-1] if rev else ref
                gap = rng.randrange(12, 130)
                seq = seq[:gap] + ("GA" + seq[gap:] if span == 148 else seq[gap+3:])
                seq = list(seq)
                if (m == 1 and i % 3 == 0) or i % 29 == 0:
                    changes = range(rng.randrange(10), 150, 11)
                else:
                    changes = rng.sample(range(150), 3)
                for j in changes:
                    seq[j] = rng.choice("ACGT".replace(seq[j], ""))
                out.write(f"@r{i}/{m+1}\n{''.join(seq)}\n+\n{'I'*150}\n")
                truth.write(f"{i}\t{m+1}\t{contig}\t{at}\t{at+span}\t"
                            f"{'-' if rev else '+'}\t{int('N' not in ref)}\n")


if __name__ == "__main__":
    main()
