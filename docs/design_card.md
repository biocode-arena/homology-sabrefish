# Design card: sabrefish (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.370 | 0.333 |
| diamond-ultra | 0.392 | 0.452 |
| mmseqs | 0.353 | 0.405 |
| mmseqs-s75 | 0.445 | 0.548 |
| last | 0.308 | 0.262 |
| diamond-fast | 0.464 | 0.524 |
| blastp | 0.343 | 0.381 |

mmseqs-s75 explains the largest share of this tool's components alone (0.548).

## Outside the library

RUS is 0.286: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.250; counting them as unexplained gives 0.458.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.286, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| scoring_system | `scoring_system/profile_scoring/position_specific_score_matrix/iterated_alignment_pssm` | published_in_field | PSI-BLAST combines significant alignments into a position-specific score matrix (abstract), Gribskov et al. introduced profile analysis (abstract), MMseqs2 and MMseqs2-GPU build and align with profiles, and CS-BLAST derives context-specific profiles from a window around each query residue (abstract). | src/main.cpp:1039-1050; src/main.cpp:1081-1089; src/main.cpp:1125-1137; src/main.cpp:1151-1168; src/main.cpp:1181-1181; src/main.cpp:1008-1012; src/main.cpp:1121-1137; src/main.cpp:1146-1168 |
| statistics | `statistics/extreme_value_parameters/empirical_null_fit/shuffled_or_random_sequences` | published_in_field | HMMER3 fits the Gumbel location to scores of about 200 random sequences, and FASTA estimates E-values by regression on the scores of library sequences, from shuffled sequences for small libraries (guide), with the 1988 and 1998 papers (abstracts) using shuffling (RDF2) and the scores of unrelated sequences. | src/main.cpp:884-889; src/main.cpp:904-929; src/main.cpp:1394-1394; src/main.cpp:1213-1242; src/main.cpp:916-930; src/main.cpp:1214-1242 |
| search_strategy | `search_strategy/pass_structure/iterative_profile_search/unlisted` | published_in_field | PSI-BLAST, JackHMMER and HHblits iterate profile searches (abstracts), MMseqs2 iterates with profiles built from earlier results (full text), and a review covers profile-profile methods (abstract). | src/main.cpp:1204-1208; src/main.cpp:1245-1263; src/main.cpp:1415-1416; src/main.cpp:1423-1430; src/main.cpp:1206-1210 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | A query-side table stores spaced reduced-word fingerprints and query positions, then a database scan probes it without neighbourhood-word expansion or full-word verification. | No method fits literally: query_word_table is the nearest node but expressly includes neighbourhood words, which this extraction does not generate; database_word_table indexes the opposite side and double_indexing requires seed structures on both sides. This candidate-producing seed table is not merely a result-preserving lookup acceleration, so it is recorded rather than silently excluded. |
| prefilter | After sorting seed hits by query and diagonal, hits near the preceding retained diagonal for that query are suppressed before ungapped extension. | No family/method fits this diagonal-redundancy suppression: it does not require two supporting hits on one diagonal, score and combine runs, rank targets by word sums, or chain ungapped segments. |
| prefilter | Once a query's retained hit list is full, a length-normalized ungapped score with fixed slack is compared with its current worst stored gapped score to decide whether a new target receives gapped scoring. | No method fits this evolving score-estimate pruning rule: ranked_candidate_cutoff requires ranking by prefilter score and aligning a limited number, whereas this rule can align more targets than the retained-list capacity and its threshold comes from already scored hits; it is neither fixed-count prefilter selection nor adaptive chunks, and the estimate is not a proven gapped-score bound. |

Slots in which the mapping found no component: index.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 185 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
