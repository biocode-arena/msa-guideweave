# Design card: guideweave (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.494 | 0.429 |
| famsa | 0.500 | 0.500 |
| mafft | 0.857 | 1.000 |
| clustalo | 0.343 | 0.429 |
| kalign | 0.500 | 0.500 |

mafft explains the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.125.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| iterative_refinement | For inputs with at least four sequences, selected internal clades are realigned against their complements in a scheduled sweep, with each result replacing the current alignment unconditionally. | No method fits literally: bipartition_realignment/tree_edge_cut matches the split source, but its parent method requires retaining the result if the score improves, whereas this code has no improvement test. The family sequence_set_realignment fits, but has no alternative method for unconditional replacement; unlisted cannot remove a method-level requirement. |
| iterative_refinement | After the clade sweep, individual sequences are realigned to the remaining profile in input order or decreasing fixed sequence-weight order, with unconditional replacement of each result. | No method fits literally: single_sequence_removal describes the partition, but belongs to bipartition_realignment, whose score-improvement acceptance requirement is absent. The schedule is deterministic, not stochastic search, and the tree, weights and library are not re-estimated. |

Slots in which the mapping found no component: iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 291 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
