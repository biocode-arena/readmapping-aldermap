# AlderMap 0.1.0

AlderMap maps paired Illumina reads and single ONT or PacBio HiFi reads. Build with `./build.sh` and run `./run.sh ref.fa manifest.tsv out.sam 8`. The program selects the algorithm from the manifest and resolves FASTQ paths relative to that file. It builds its in-memory index on every invocation. The C++17 build uses GCC, OpenMP and the opaque streaming interface of the system zlib shared library. All mapping code runs on the CPU.

## Reference index and output

A rolling two-bit encoding tracks a k-mer and its reverse complement. A monotone queue selects canonical minimizers from overlapping windows. Workers extract seeds in overlapping 512 KiB reference chunks, retaining each coordinate in just one chunk. A stable three-pass radix sort groups 32-bit hash keys while preserving reference coordinate order within a posting list. A prefix directory narrows lookups. For short reads, keys with at least 40 occurrences also get an index of up to 16 flanking bases on either side when the flank distinguishes copies.

One iteration of the same OpenMP work queue decompresses the next input batch while the other workers map the current one. The thread count includes input processing. AlderMap emits one primary SAM record per read, with strand, mate fields, proper-pair flags and a CIGAR on the original reference. SEQ and QUAL are omitted using the SAM `*` convention.

## Paired Illumina reads

- **Candidate generation.** Seventeen-base minimizers in windows of seven k-mers vote for a start and orientation. The mapper pools diagonals within seven bases and ranks them by distinct query bases covered, seed count and extent. Up to 72 individual candidates and a further fragment-based shortlist are eligible for fitting. Rare flanks refine high-frequency seeds. Two additional common seeds, one per half of the read when available, guard against several apparently rare seeds all representing one donor difference.
- **Alignment.** An ungapped comparison and a 16-diagonal fitting alignment use substitutions costing 2 to 6 according to FASTQ quality. An affine gap costs 9 for its first base and 2 per additional base. SSE2 computes the strip score and a scalar traceback recovers the CIGAR. Identical reference windows can reuse a score after a byte-for-byte comparison.
- **Pairing and rescue.** A pilot of up to 3,072 pairs estimates the fragment median and scaled median absolute deviation. When independently unique placements are scarce, the pilot also uses repeated placements whose near-optimal inward pairs agree on fragment length. Pair likelihood combines both sequence costs, a Gaussian fragment-length likelihood and a small discordant-pair prior. A missing proper placement triggers a multiword bit-vector scan around promising mates, with a wider 48-diagonal affine fit where needed. One-substitution seed neighbours and a bounded join of frequent seeds provide further rescue paths. In frequency-limited searches the mapper also projects the observed mate spacing onto sequence-supported alternative loci and fits the other arm there.
- **MAPQ.** Summing joint likelihoods gives a marginal distribution for each mate. A precomputed exponential table handles differences in the discrete alignment costs. Nearby diagonals on the same strand contribute to the same local interval. The reported quality is rounded Phred error probability, capped at 60. Ties favour a compatible pair. For apparently resolved repeats, the mapper also searches for exact copies of both aligned reference arms at their observed spacing in either orientation. Detected copies supply additional candidates and bound confidence before any sample evidence is available.

## Learning the sample sequence

Confident proper pairs contribute depth from interval endpoints, three saturating five-bit alternate-base counters per site and left-normalized insertions and deletions of up to 14 bases. The initial confidence threshold is 35, with extra independent seed support required below 50. Pairs with plausible competitors or frequency-limited searches on both arms are retained for review. A provisional alignment is available for every deferred pair. Its bases and quality share one byte in the deferred-read buffer.

The pileup estimates sample divergence and residual substitution error, using recurrence across observations when coverage is sparse. It also estimates errors in FASTQ-quality bins. A majority alternate with at least two observations can change the working reference. For scoring, a lookup table integrates the likelihood of each query base over possible donor alleles, with a small mixed-genotype prior. A single alternate observation can therefore affect a placement before it changes the working reference.

Deferred pairs are seeded on the inferred donor and compared with candidates saved from the original search. Confident new placements add evidence. The promotion threshold progresses through 29, 22, 16 and 12 as new assignments slow. This lets overlapping fragments carry evidence from unique flanks into repeats. Updated consensuses reuse unchanged 4,096-base tiles. Read candidates outside changed 256-base blocks can reuse their previous scores.

A final donor reseed checks the held pairs. For previously assigned fragments the comparison subtracts their own base observations where depth counters allow it, including overlapping mates. Confident relocations remove the old contribution and add the new one, including indel events. Up to 16 local review passes revisit affected intervals. Later assignments receive a quality ceiling that depends on the round and agreement with the original placement. A piecewise donor-to-reference coordinate map composes alignment and donor edits into the SAM CIGAR.

## ONT and HiFi

ONT uses 15-base minimizers in windows of 10. HiFi uses 19-base minimizers in windows of 12. In each query tile, up to two separated, low-frequency seeds vote for stranded regions. Up to 16 distinct regional peaks enter chaining. Reference or query occurrences are searched near the predicted diagonal and their actual sequence is verified. Dense tandem matches are thinned locally. Colinear exact matches are coalesced, extended and chained by dynamic programming with penalties for diagonal drift and uncovered sequence.

A bounded furthest-reaching edit-distance search with traceback aligns gaps between anchors. A free reference endpoint fits each read tail. Divergent terminal sequence can be soft-clipped. An internal gap beyond the search budget is represented by insertion and deletion operations. Candidate ranking blends base-quality and gap likelihoods with unit edit cost. The relative likelihoods of distinct competing intervals determine MAPQ. Weak or partial fits receive a lower ceiling.

Initial placements at MAPQ 35 or above supply sample evidence. Ambiguous long reads receive a whole-donor seed search, followed by local searches in changed candidate regions for up to 16 passes. ONT pileups include moderate- and low-quality called bases because indels also contribute to the FASTQ error estimate. Substitution errors are estimated from aligned bases. Local depth and propagation round temper confidence in revised placements.

## Measured development results

All mapper timings below are end-to-end at eight threads on the development machine. They include index construction, gzip input and plain-text SAM output. The timing boundary runs from entry-point invocation to closing the SAM. Repeated runs can benefit from the operating system's file cache.

On the supplied 300,000 pairs, the official scorer gave **F1 0.996747**, precision 0.997022 and recall 0.996473 at MAPQ 4. All 600,000 reads mapped. Both mates were correct and proper for 0.996600 of pairs. The wrong fraction at MAPQ 30 or above was 0.00000347. Three consecutive runs of the clean build took 2.77, 2.87 and 3.55 seconds. The median was **2.87 seconds** and the largest peak RSS was 231,808 KiB. The three SAM files were byte-identical.

The table gives single runs of earlier source revisions on the same 300,000 supplied yeast pairs.

| Revision | Best F1 | Wall seconds | Peak KiB |
| --- | ---: | ---: | ---: |
| Initial seed, fit and pair | 0.977304 | 0.99 | 97,968 |
| Mate-window rescue | 0.979151 | 0.96 | 97,920 |
| One hard-consensus pass | 0.981429 | 1.23 | 153,280 |
| Six rounds with base likelihoods | 0.990085 | 2.73 | 211,480 |
| Cached loci, repeated consensus | 0.993812 | 6.51 | 207,488 |
| Incrementally updated tiles | 0.994546 | 2.89 | 219,996 |
| Staged confidence thresholds | 0.996995 | 4.36 | 215,684 |

The common-seed check trades a small amount of supplied-set F1 for sensitivity to overlooked competing copies. On a 24-copy yeast-derived fixture, F1 rose from 0.99275 to 0.99593. On a 96-copy fixture with 720,000 pairs and a 28.8 Mb reference, it rose from 0.91331 to 0.96575. The wrong fraction at MAPQ 30 or above fell from 0.08282 to 0.00179 on that fixture. Wall time rose from 101.53 to 210.17 seconds and peak memory from 1,595,396 to 2,379,528 KiB. The geometry-based pilot subsequently recovered a median of 371 bases and a robust spread of 62 bases on the 96-copy test. F1 rose to 0.98159, the fraction of pairs correct and proper reached 0.98035 and wall time fell to 149.24 seconds. Finally, projecting the mate spacing onto alternative homologous loci raised F1 to **0.99320**, with 0.99264 of pairs correct and proper and a wrong fraction of 0.000143 at MAPQ 30 or above. That 1.44-million-read run took 150.07 seconds and peaked at 2,413,008 KiB.

| Derived input | Reads | Best F1 | Precision at best F1 | Recall at best F1 |
| --- | ---: | ---: | ---: | ---: |
| Sparse yeast ONT-like | 160 | 0.984127 | 1.000000 | 0.968750 |
| Sparse yeast HiFi-like | 160 | 0.987342 | 1.000000 | 0.975000 |
| Yeast ONT-like, 1.2% shared donor SNPs | 2,400 | 0.999792 | 1.000000 | 0.999583 |
| Yeast HiFi-like, 1.2% shared donor SNPs | 2,400 | 0.999166 | 1.000000 | 0.998333 |
| 24-copy ONT-like, 3% donor SNPs | 600 | 1.000000 | 1.000000 | 1.000000 |
| 24-copy HiFi-like, 3% donor SNPs | 600 | 1.000000 | 1.000000 | 1.000000 |

Giving every read in the 600-read ONT-like check FASTQ Q10 exposed a failure to use alternate-base evidence at moderate quality. Including those observations and estimating substitution errors from aligned bases raised F1 from 0.98314 to 1.00000 on that check. The 150-base paired fixture includes insertions, deletions and deliberately seed-poor mates. Its 2,048 reads all mapped, with F1 0.984205. A separate 100,000-read, 150-base check on 24 copies with 3% donor substitutions gave F1 0.998455 in 2.32 seconds.

On the two 2,400-read fixtures, using only the first, reference-based long-read pass gave F1 0.989279 for ONT-like reads and 0.991017 for HiFi-like reads, in 0.40 and 0.32 seconds. The release build took 0.74 and 0.56 seconds. On the 600-read copy fixtures, the first pass gave 0.973795 and 0.989066 before the sample-aware searches resolved the remaining placements. The temporary first-pass build still allocated the pileup arrays.

A control repeats all 17 chromosomes of the supplied FASTA 12 times and uses the original reads. Before the exact-copy check, 73 of 600,000 records had MAPQ of at least 30. Adding the check reduced that count to zero. The control tests confidence in the presence of indistinguishable origins. A numerical check also compared the bit-vector scan, both orientations of the affine strip and its traceback, and global and terminal edit-frontier traceback with scalar dynamic programming. All 384 cases passed, including query lengths on either side of 64-bit word boundaries. AddressSanitizer and UndefinedBehaviorSanitizer completed on the full supplied pairs, the 150-base check and both sparse long-read fixtures. Replaying the final supplied-set SAM checked all 60 million query bases against the original FASTQ and reference.

Caching exponentials and skipping sorts of already ordered saved candidates produced byte-identical output on the supplied set and the 24-copy fixture. In two interleaved trials, wall time on the supplied set was 2.77 and 2.82 seconds with the cache, and 2.83 and 2.98 seconds without it. Both versions took 2.75 to 2.77 seconds on the 24-copy fixture. The final clean build also produced byte-identical SAM on the 96-copy fixture in 143.68 seconds, with peak RSS of 2,406,928 KiB.

The only supplied labeled data were the yeast Illumina pairs. All additional fixtures derive from that FASTA or those reads. Fixture error models and repeat structures are controlled approximations. The hidden genomes, instrument-specific error distributions, competitor timings and leaderboard scores remain unmeasured here. Candidate caps can omit a placement in very repetitive sequence. Haplotype inference depends on coverage and physical linkage to informative reads. The optional refinement stops near the runtime budget and emits the most recent complete placements.

## Development commands

Run from the writable directory containing `mapper/`, with the supplied data and scorer in its parent. The following shell functions give the timed invocation and official score used throughout development. Each historical label was run against the corresponding source revision.

```sh
mapper/build.sh
run=mapper/run.sh
timed() {
    /usr/bin/time -f 'wall=%e user=%U system=%S peak_kib=%M' -o "$1.time" \
        "$run" "$2" "$3" "$1.sam" 8 2>"$1.log"
}
score_output() {
    OPENBLAS_NUM_THREADS=1 PYTHONPATH=.. python3 -c \
        "import score; print(score.score_run('$2', '$1.sam', '$2', 0))"
}
d=../dev/mini
# Labels in the development table, each at its own revision.
for label in base rescue consensus six cache tiles staged; do
    timed "$label" "$d/ref.fa" "$d/manifest.tsv"
    score_output "$label" "$d"
done
```

Derived checks generate their own expected origins. The long fixture visits both strands, contig boundaries and lengths from 500 to 95,000 reference bases. Its two error settings introduce substitutions, insertions and deletions at nominal total event rates of 4.4% and 0.8%. The 2,400-read fixtures average about 21.4 kb and use constant FASTQ Q40. The paralog fixture takes sequence blocks from yeast, introduces 0.4% copy-specific substitutions and then 2% independent donor substitutions, and adds read errors.

```sh
export PYTHONDONTWRITEBYTECODE=1
python3 mapper/checks/paired_fixture.py ../dev/mini/ref.fa pair150
python3 mapper/checks/paralog_fixture.py ../dev/mini/ref.fa paralog150 --pairs 50000 --read-length 150 --donor-snp 0.03
python3 mapper/checks/long_fixture.py ../dev/mini/ref.fa longcheck
python3 mapper/checks/long_fixture.py ../dev/mini/ref.fa longshared --count 2400 --shared-snp 0.012
python3 mapper/checks/paralog_fixture.py ../dev/mini/ref.fa paralogs
python3 mapper/checks/paralog_fixture.py ../dev/mini/ref.fa stress96 --copies 96 --length 300000 --pairs 720000
python3 mapper/checks/long_fixture.py paralogs/ref.fa longparalog --count 600 --shared-snp 0.03
python3 mapper/checks/long_fixture.py paralogs/ref.fa low-quality --count 600 --shared-snp 0.03 --phred 10
python3 mapper/checks/repeat_fixture.py ../dev/mini rescue.sam repeats
python3 mapper/checks/repeat_fixture.py ../dev/mini rescue.sam manycopies --copies 4096 --bases 20000
for set in paralogs stress96; do
    label=geometry-$(basename "$set")
    timed "$label" "$set/ref.fa" "$set/manifest.tsv"
    score_output "$label" "$set"
done
```

The mate-projection experiment used exactly the release compiler options with a development output path.

```sh
g++ -std=c++17 -O3 -march=native -DNDEBUG -fopenmp mapper/mapper.cpp -o projected -Wl,-l:libz.so.1
run=./projected
for data in ../dev/mini paralogs stress96; do
    label=projected-$(basename "$data")
    timed "$label" "$data/ref.fa" "$data/manifest.tsv"
    score_output "$label" "$data"
done
```

The full-reference copy control can be regenerated with the following commands.

```sh
python3 - <<'PY'
from pathlib import Path
lines = Path('../dev/mini/ref.fa').read_text().splitlines()
contig = 0
with Path('twelve.fa').open('w') as out:
    for copy in range(12):
        for line in lines:
            if line.startswith('>'):
                contig += 1
                line = f'>ctg{contig}'
            print(line, file=out)
PY
```

The following commands build the isolated source copy, check repeatability, replay all primary alignments on the supplied inputs and score the fixtures. The `timed` and `score_output` functions have the definitions above.

```sh
mkdir -p fresh-build/mapper/checks
cp mapper/*.cpp mapper/*.hpp mapper/*.sh mapper/*.json mapper/NOTES.md fresh-build/mapper/
cp mapper/checks/*.cpp mapper/checks/*.py fresh-build/mapper/checks/
fresh-build/mapper/build.sh
run=fresh-build/mapper/run.sh
ref=../dev/mini/ref.fa
for rep in 1 2 3; do timed "final$rep" "$ref" ../dev/mini/manifest.tsv; done
cmp final1.sam final2.sam
cmp final1.sam final3.sam
score_output final1 ../dev/mini
python3 mapper/checks/verify_sam.py "$ref" ../dev/mini/manifest.tsv final1.sam
for data in longcheck longshared; do
    for tech in ont hifi; do
        label=final-"$data"-"$tech"
        timed "$label" "$ref" "$data/$tech/manifest.tsv"
        score_output "$label" "$data/$tech"
        python3 mapper/checks/verify_sam.py "$ref" "$data/$tech/manifest.tsv" "$label.sam"
    done
done
for tech in ont hifi; do
    label=final-paralog-"$tech"
    timed "$label" paralogs/ref.fa "longparalog/$tech/manifest.tsv"
    score_output "$label" "longparalog/$tech"
done
python3 mapper/checks/long_fixture.py paralogs/ref.fa low-quality --count 600 --shared-snp 0.03 --phred 10
timed final-q10 paralogs/ref.fa low-quality/ont/manifest.tsv
score_output final-q10 low-quality/ont
timed final-diverged paralog150/ref.fa paralog150/manifest.tsv
score_output final-diverged paralog150
python3 mapper/checks/verify_sam.py paralog150/ref.fa paralog150/manifest.tsv final-diverged.sam
timed final-150 "$ref" pair150/manifest.tsv
score_output final-150 pair150
python3 mapper/checks/verify_sam.py "$ref" pair150/manifest.tsv final-150.sam
timed final-copies twelve.fa ../dev/mini/manifest.tsv
awk '!/^@/ {n++; if ($5>=30) high++} END {print "12 copies",n,high+0}' final-copies.sam
timed final-stress96 stress96/ref.fa stress96/manifest.tsv
cmp final-stress96.sam projected-stress96.sam
score_output final-stress96 stress96
```

For the exponential lookup experiment, `projected` retained the preceding binary. Both commands below use the same compiler options.

```sh
g++ -std=c++17 -O3 -march=native -DNDEBUG -fopenmp mapper/mapper.cpp -o lookup -Wl,-l:libz.so.1
for data in ../dev/mini paralogs; do
    for name in lookup projected lookup projected; do
        label=compare-$(basename "$data")-"$name"
        /usr/bin/time -a -f 'wall=%e user=%U system=%S peak_kib=%M' -o "$label.time" \
            "./$name" "$data/ref.fa" "$data/manifest.tsv" "$label.sam" 8 2>"$label.log"
    done
    cmp "compare-$(basename "$data")-lookup.sam" "compare-$(basename "$data")-projected.sam"
done
```

Additional numerical and instrumented checks used the following commands.

```sh
g++ -std=c++17 -O2 -march=native -fopenmp mapper/checks/kernels.cpp -o kernel-check -Wl,-l:libz.so.1
./kernel-check ../dev/mini/ref.fa
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -march=native -fopenmp -fsyntax-only mapper/mapper.cpp
g++ -std=c++17 -O1 -g -march=native -fno-omit-frame-pointer -fsanitize=address,undefined \
    -fopenmp mapper/mapper.cpp -o asan-final -Wl,-l:libz.so.1
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
./asan-final ../dev/mini/ref.fa ../dev/mini/manifest.tsv sanitized-short.sam 8
./asan-final ../dev/mini/ref.fa pair150/manifest.tsv sanitized-150.sam 1
./asan-final ../dev/mini/ref.fa longcheck/ont/manifest.tsv sanitized-ont.sam 8
./asan-final ../dev/mini/ref.fa longcheck/hifi/manifest.tsv sanitized-hifi.sam 1
cmp sanitized-short.sam final1.sam
cmp sanitized-150.sam final-150.sam
mkdir -p 'entry smoke/mapper'
cp mapper/*.sh mapper/*.cpp mapper/*.hpp mapper/tool.json 'entry smoke/mapper/'
base_dir=$(pwd)
(cd 'entry smoke' && mapper/run.sh "$base_dir/../dev/mini/ref.fa" "$base_dir/pair150/manifest.tsv" 'pair smoke.sam' 1)
cmp 'entry smoke/pair smoke.sam' final-150.sam
```

A dense-tandem check replayed all 36 records in each long-read mode. Its reference places repeated motifs between genuine yeast flanks.

```sh
python3 - <<'PYTHON'
import sys
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, 'mapper/checks')
from long_fixture import load_reference
seq = max(load_reference(Path('../dev/mini/ref.fa')).values(), key=len)
with Path('tandem.fa').open('w') as out:
    for i, n in enumerate([23, 71, 149], 1):
        at = 42000 * i
        motif = seq[at:at+n]
        repeat = (motif * ((110000+n-1)//n))[:110000]
        print(f'>ctg{i}', seq[at-15000:at]+repeat+seq[at:at+15000], sep='\n', file=out)
PYTHON
python3 mapper/checks/long_fixture.py tandem.fa tandem --count 36
for tech in ont hifi; do
    timed "tandem-$tech" tandem.fa "tandem/$tech/manifest.tsv"
    python3 mapper/checks/verify_sam.py tandem.fa "tandem/$tech/manifest.tsv" "tandem-$tech.sam"
done
```

The first-pass long-read measurement used a temporary source copy. These commands make the two substitutions used in that measurement.

```sh
mkdir -p raw-long
cp mapper/mapper.cpp raw-long/
python3 - <<'PYTHON'
from pathlib import Path
source = Path('mapper/long_run.hpp').read_text()
source = source.replace('work[i].done=p.mq>=35;', 'work[i].done=true;')
source = source.replace('oriented.assign(r); pile.observe(p,oriented,ref,omp_get_thread_num());', '')
Path('raw-long/long_run.hpp').write_text(source)
PYTHON
g++ -std=c++17 -O3 -march=native -DNDEBUG -fopenmp -I mapper raw-long/mapper.cpp -o raw-long/aldermap -Wl,-l:libz.so.1
run=raw-long/aldermap
for data in longshared longparalog; do
    ref=../dev/mini/ref.fa
    if [ "$data" = longparalog ]; then ref=paralogs/ref.fa; fi
    for tech in ont hifi; do
        label=raw-"$data"-"$tech"
        timed "$label" "$ref" "$data/$tech/manifest.tsv"
        score_output "$label" "$data/$tech"
    done
done
```

## Research references

- Roberts et al. describe minimizer sampling for biological sequence comparison. [Reducing storage requirements for biological sequence comparison](https://www.cs.utoronto.ca/~wayne/research/papers/minimizers.pdf)
- Myers describes a bit-vector representation of edit distance. [A fast bit-vector algorithm for approximate string matching based on dynamic programming](https://doi.org/10.1145/316542.316550)
- Li discusses colinear chaining of minimizer hits for noisy long reads. [Minimap2](https://arxiv.org/abs/1708.01492)
- Marco-Sola et al. describe furthest-reaching wavefront alignment. AlderMap uses unit edit distance between long-read anchors. [Fast gap-affine pairwise alignment using the wavefront algorithm](https://doi.org/10.1093/bioinformatics/btaa777)
