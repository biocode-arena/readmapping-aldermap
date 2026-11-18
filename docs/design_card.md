# Design card: AlderMap (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.363 | 0.298 |
| strobealign | 0.528 | 0.456 |
| minimap2 | 0.393 | 0.349 |
| snap-aligner | 0.593 | 0.460 |
| bwa-mem2 | 0.298 | 0.294 |
| lra | 0.345 | 0.238 |
| nextgenmap | 0.300 | 0.214 |
| dragmap | 0.505 | 0.433 |
| ngmlr | 0.289 | 0.214 |
| bowtie2 | 0.216 | 0.155 |

snap-aligner explains the largest share of this tool's components alone (0.460).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 8 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.355.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| seeding | After proper pairing fails, the mapper tries every single substitution of regularly sampled short-read words by direct lookup in the existing index. | The bounded_backtracking method requires traversal by backtracking. Direct enumeration of altered hash keys has no listed method, and exact regular-interval seeding would omit the substitution search. |
| candidate_selection | The long-read search chooses the rarest nonoverlapping words per query tile and samples their posting lists by stride. | A per-tile rarity ranking can retain and sample a frequent word. No listed frequency-control method describes this selection rule. |
| candidate_selection | Confident placements train an alternate linear donor sequence, and deferred reads use donor-derived seeds together with prior or locally revisited candidate regions. | Revising the search sequence from other reads changes the candidate set. Neither denser seeding between anchors nor pooling confident substrings of the query describes this refinement. |
| paired_end_handling | Mate likelihoods and a fragment-length kernel supply joint weights, which are summed over possible partners to obtain each mate's marginal weight. | A single joint weight has an additive log representation, but the decision marginalizes over partners. The listed additive_pair_score method compares the best joint pair with the best single placements. |
| paired_end_handling | A recovered proper pair can project its observed spacing to other guide loci, and a repeat check can discover alternative copies with identical reference arms at that spacing. | These checks seek competing placements for an already placed pair. Neither missing-mate window alignment nor intersection of two independently generated candidate lists describes the search. |
| alignment_selection | Each short-read mate gets one primary placement by marginal weight, with a joint-pair tie rule and a neighborhood-mass comparison when support is dispersed. | The choice is deterministic and based on probability mass over nearby starts. None of the listed primary or secondary reporting methods uses that rule. |
| alignment_selection | Long-read fits are ranked by a blend of edit cost and CIGAR-based loss, and donor-trained base likelihoods can revise deferred short- or long-read placements. | These losses compare completed placements. No alignment-selection method covers this rescoring, and assigning its indel loss to the alignment DP would misstate the fitting objective. |
| mapping_quality | The mapper caps posterior confidence using evidence about sampled postings, equivalent fragment copies, fit quality and donor-refinement support. | These evidence-dependent ceilings modify the posterior estimate. The codebook has no separate method for such confidence caps. |

Slots in which the mapping found no component: split_and_structural_alignment.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 107 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
