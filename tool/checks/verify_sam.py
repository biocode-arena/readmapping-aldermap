"""Replay a primary SAM against its FASTQ and FASTA, including omitted SEQ fields."""
import argparse
import gzip
import re
from pathlib import Path

from long_fixture import load_reference


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("manifest", type=Path)
    p.add_argument("sam", type=Path)
    args = p.parse_args()
    ref = load_reference(args.reference)
    tech, paths = args.manifest.read_text().splitlines()[1].split("\t")[1:]
    paired = tech == "illumina"
    sequences = {}
    for mate, path in enumerate(paths.split(",")):
        with gzip.open(args.manifest.parent / path, "rt") as fastq:
            for header in fastq:
                name = header[1:].split()[0]
                if paired:
                    name = name.rsplit("/", 1)[0]
                seq = next(fastq).strip()
                next(fastq)
                next(fastq)
                sequences[name, mate] = seq
    total = len(sequences)
    mapped = errors = bases = 0
    with args.sam.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            name, flag, chrom, pos, _, cigar = f[:6]
            flag = int(flag)
            assert len(f) >= 11 and not flag & (0x100 | 0x800)
            if paired:
                name = name.rsplit("/", 1)[0]
                assert bool(flag & 64) != bool(flag & 128)
            else:
                assert not flag & (64 | 128)
            query = sequences.pop((name, int(bool(flag & 128))))
            if flag & 4:
                continue
            mapped += 1
            if flag & 16:
                query = query.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            target = ref[chrom]
            q, r = 0, int(pos) - 1
            assert r >= 0 and re.fullmatch(r"(?:[1-9][0-9]*[MIDS])+", cigar)
            for amount, op in re.findall(r"([0-9]+)([MIDS])", cigar):
                length = int(amount)
                if op == "M":
                    end = q + length
                    assert end <= len(query)
                    errors += sum(a != b for a, b in zip(query[q:end], target[r:r+length], strict=True))
                    q, r = end, r + length
                elif op == "D":
                    r += length
                    errors += length
                else:
                    q += length
                    errors += length
            assert q == len(query) and r <= len(target)
            bases += q
    assert not sequences, f"{len(sequences)} missing primary records"
    print(f"{total} primary records, {mapped} mapped, {bases} mapped-read bases, "
          f"{errors} substitutions, gap bases and clipped bases combined")


if __name__ == "__main__":
    main()
