# Sabrefish — protein homology search

`run.sh <queries.faa> <db.faa> <out.tsv> <threads>`; `build.sh` compiles the
single translation unit `src/main.cpp` with `g++ -O3 -msse4.2` into
`bin/sabrefish`. No external libraries, no GPU (none was allocated for this
run), CPU only, SSE4.2 intrinsics.

## Shape of the algorithm

The databases are large (up to 30 M proteins) while the query sets are small
(200 … 15 000 sequences, ≤ ~3 M residues). Sabrefish therefore **indexes the
queries** and streams the database past that index exactly once: memory stays
in the low GB range and the database never has to be written to disk in another
format, which also keeps the timed "database build" cost at zero.

1. **Query index.** Queries are mapped onto a 10-letter reduced alphabet
   (Murphy-style groups `LVIM C A G ST P FYW EDNQ KR H`). For every query
   position and every one of 16 **spaced seed shapes** the sampled reduced
   letters are packed into a 4-bit-per-letter key, hashed (splitmix64, mixed
   with a per-shape salt) and inserted into one open-addressing table of
   8-byte slots (32-bit fingerprint + 32-bit global query position, linear
   probing, load factor 0.5, `MADV_HUGEPAGE`). Duplicate keys simply occupy
   neighbouring slots, so a lookup walks from the home slot to the first empty
   slot and collects every match.
2. **Seed weight is chosen from the data.** The expected number of random
   seed hits is `|Q| · |D| · (Σ p_i²)^w · nshapes` where `p` is the measured
   reduced-letter distribution. The weight `w` (7 … 13, one shape family per
   weight) is the smallest one whose expected hit count fits a budget
   (2 · 10⁹ by default). Small all-against-all sets get very sensitive
   weight-7/8 seeds, the 30 M-protein set gets weight 9–10.
3. **Streaming scan.** The database is `mmap`ed and split into ~512 chunks
   that worker threads claim with an atomic counter (one `run.sh` process, no
   temporary files). Each record is encoded once, low-complexity windows are
   masked (see below), then every position of every shape probes the table.
4. **Diagonal grouping + ungapped extension.** Hits are grouped by
   (query, diagonal); neighbouring diagonals collapse into one candidate. Each
   survivor is extended ungapped in both directions with the substitution
   matrix and an X-drop of 16. Candidates below the ungapped cutoff (28) are
   dropped, and only the best candidate per (query, target) pair survives — so
   a query/target pair is aligned at most once and can never be emitted twice.
5. **Gapped Smith–Waterman.** Striped (Farrar-style) SSE Smith–Waterman,
   score only, no traceback: 16 lanes of saturating `epu8` with a bias, lazy-F
   loop, automatic re-run in 8 lanes of `epi16` when the byte lanes saturate.
   The striped query profiles are built once for all queries up front, so the
   inner loop is `segLen × target length` vector operations.
   Default matrix BLOSUM45 with gap costs 13/2 (open/extend); BLOSUM62 11/1 is
   available via `SF_MATRIX=62`.
6. **Statistics.** λ and K are **fitted at run time**, not taken from a table:
   ~400 database records and ~200 queries are shuffled (composition preserved),
   truncated to the mean database length, and ~6000 shuffled pairs are aligned
   with the very same Smith–Waterman routine. λ comes from the Gumbel moment
   relation λ = π/(σ√6) and K from the fitted mode. This makes the e-values
   correct for whatever matrix/gap combination is in use, and it adapts to the
   composition of the actual database. (Sanity check: for BLOSUM62 11/1 the fit
   returns λ = 0.272, K = 0.053 against the published 0.267/0.041; for
   BLOSUM45 14/2 it returns λ = 0.197 against the published 0.199.)
   Reported scores use per-pair statistics with the BLAST length adjustment:
   `E = N_seq · K · m' · n' · e^(−λS)` with `m' = m − ℓ`, `n' = n − ℓ`, and the
   reported bit score is the same quantity expressed as
   `λS/ln2 − log2(m'n') + log2(L_avg²/K)`, i.e. a bit score normalised for
   target length (equal to the ordinary bit score for an average-length
   target). Ranking by this quantity instead of by the raw score corrects for
   long targets that collect high scores by chance.
7. **Low-complexity masking.** A sliding 14-residue window entropy over the
   reduced alphabet marks low-complexity stretches in queries and in database
   records; masked positions start no seed. This removes most of the
   compositionally driven spurious hits (it cut the development set's probe
   hit fraction a lot) while leaving the alignment itself unmasked.
8. **Profile (PSSM) second pass — the single biggest win.** The diagnostic
   below shows the seed stage loses nothing, so the second pass spends the
   remaining time budget on *scoring* instead of on finding more candidates.
   For every query, its own first-pass hit list (kept with the looser cutoff
   `E ≤ 1000`) is turned into a position-specific score matrix:
   * every included target is re-aligned to the query with a full
     Smith–Waterman **with traceback** (scalar, score + direction matrix) to
     get one aligned residue per query column;
   * inclusion needs `E ≤ 10⁻²` (a loose cutoff is dangerous: `E ≤ 1` collapses
     AUC1 family to 0.37 because the profiles get polluted), at most 40
     sequences, the query itself always the master sequence;
   * **Henikoff position-based sequence weights** (1/(r·n) per column) damp
     over-represented near-identical hits;
   * pseudocounts come from the matrix itself: the conditional target
     frequencies `q(a|b) = p_a e^(λ_u s_ab)/Σ…` are derived from BLOSUM and the
     background, and the column estimate is
     `Q_i(a) = (α f_i(a) + β g_i(a))/(α+β)` with `α` = (distinct residues in
     column − 1) and `β = 30`; the score is `log(Q_i(a)/p_a)/λ_u`, i.e. in the
     same units as the matrix;
   * the finished PSSM is **rescaled so that its own ungapped λ equals the
     matrix's** (the λ of the PSSM is found by bisection on
     `Σ_i Σ_a p_a e^{λ·pssm_ia} / L = 1`), which keeps the byte-lane range and
     the gap costs meaningful;
   * each query's PSSM is then **calibrated individually** against the same
     pool of shuffled database sequences (300 alignments, Gumbel moments), so
     per-query λ and K — and therefore the e-values and the bit scores that the
     pooled FDR metric sorts on — stay comparable across queries;
   * finally the first-pass candidate list is rescored with the PSSM (the
     target sequences are read back from the mmaped FASTA by record offset — no
     second database scan) and re-ranked. Two iterations by default.

   On the development set this takes AUC1 family from 0.452 to 0.523,
   superfamily 0.282 → 0.338, fold 0.184 → 0.223 and sens@1%FDR
   0.237 → 0.277.
9. **Reporting.** Per query a bounded top-K (4000) min-heap keeps the best
   hits; its current K-th score is published as an atomic threshold so other
   threads can skip insertion work. Hits with `E > 10` are dropped: on the
   development set AUC1 is already saturated at `E = 10` while the probe hit
   fraction falls from 0.98 (E = 1000) to 0.18. Output is written query by
   query, sorted by the reported bit score (so the per-query order is
   non-increasing), with the target name read back from the mmaped FASTA.

## Environment knobs (all optional, defaults are what the benchmark uses)

`SF_MATRIX` (45|62), `SF_GAPO`, `SF_GAPE`, `SF_WEIGHT` (0 = auto),
`SF_SHAPES` (≤16), `SF_RED` (8|10|11|13|15), `SF_UNG`, `SF_XDROP`,
`SF_EVALUE`, `SF_TOPK`, `SF_MASK`, `SF_MASKENT`, `SF_MASKWIN`, `SF_BUDGET`,
`SF_CALIB`, `SF_SCORE`, `SF_CBS`, `SF_VERBOSE`, `SF_UNGSLACK`, `SF_ALLPAIRS`
(diagnostic: align every pair, bypassing the seed stage), and for the profile
pass `SF_PROFILE`, `SF_PITER`, `SF_PINCL`, `SF_PMAX`, `SF_PBETA`,
`SF_PRESCORE`, `SF_PCALIB`, `SF_PCALIBN`, `SF_EVALUE1`.

## Development measurements (`../dev/mini`, 200 queries × 15 177 domains, 8 threads)

Scored with the supplied `score.py`.

| configuration | AUC1 family | sf | fold | sens@1%FDR | probe | wall |
|---|---|---|---|---|---|---|
| BLOSUM62 11/1, db-wide e-value, no calibration | 0.432 | 0.279 | 0.183 | 0.237 | 0.18 | 0.94 s |
| BLOSUM45 14/2, calibrated | 0.433 | 0.276 | 0.180 | 0.240 | 0.20 | 1.6 s |
| BLOSUM45 12/2, calibrated | 0.448 | 0.281 | 0.184 | 0.230 | 0.22 | 1.6 s |
| BLOSUM45 13/2, calibrated (pass 1 only) | 0.452 | 0.282 | 0.184 | 0.237 | 0.18 | 1.6 s |
| + PSSM pass, 1 iteration | 0.513 | 0.331 | 0.219 | 0.315 | 0.18 | 2.5 s |
| **+ PSSM pass, 2 iterations (default)** | **0.523** | **0.338** | **0.223** | **0.277** | 0.22 | 3.1 s |
| + PSSM pass, 3 iterations | 0.524 | 0.339 | 0.224 | 0.290 | 0.22 | 3.5 s |

Diagnostic: `SF_ALLPAIRS=1` (Smith–Waterman on all 200 × 15 177 pairs, no
seeding at all) scores AUC1 family 0.426 with the BLOSUM62 settings versus
0.432 for the seeded pipeline, i.e. **the seed stage loses essentially nothing**
— on this benchmark the score and its statistics, not the seeding, decide the
result. That measurement is why the effort went into run-time λ/K calibration,
target-length normalisation and matrix/gap choice rather than into more seeds.

Also measured and rejected: composition-based score rescaling (`SF_CBS=1`,
λ' solved per pair from the two amino-acid compositions, score scaled by
λ'/λ_background). It lowered AUC1 family to 0.415 on the development set —
whole-domain compositions are too noisy at this sequence length — so it is off
by default.

## Scale, run time and memory

The e-value cutoff for reporting is `E ≤ 10` (`SF_EVALUE`). On the development
set AUC1 is identical for every cutoff from 10 to 10⁹ while the probe hit
fraction climbs from 0.22 to 1.0, so a tight cutoff is free sensitivity-wise
and keeps spurious probe hits down; at `E ≤ 1` AUC1 family drops to 0.518.

Work is bounded in three places, which is what keeps the large sets inside
their caps: the seed weight is picked from the expected random hit count
(budget 10⁹), only the best candidate per (query, target) is ever aligned, and
once a query's 4000-hit list is full an upper bound derived from the ungapped
score (`score + 20`, length-normalised) skips the gapped alignment outright.

Measured on synthetic stress databases built from the development domains
(see `mkbig.py` / `mkrnd.py` in the work directory, not part of the tool):
6400 queries against 156 400 shuffled records (28.9 M letters) take 10.7 s at
8 threads, of which the scan itself is ~8 s; peak RSS is ~0.9 GB for that
query set and ~1.9 GB for a 6.7 M-record database (512 MB of that is the seed
table, 1 GB at 30 M targets). Per-letter scan cost is essentially constant, so
a 2 G-letter database is roughly 10 min of scanning plus the gapped alignments
that survive the filters, and the profile pass adds ~2 × (hits per query)
alignments per query. Note that a database made of *duplicated* sequences (my
first stress test repeated every domain 440 times) is far slower than real
data, because every record then has hundreds of genuine high-scoring hits.

## Commands used

```sh
sh search/build.sh
./search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa out.tsv 8
python - <<'PY'   # scoring, from work/
import runpy; from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("out.tsv"), dev, None))
PY
# scale test: a synthetic 6.7 M-record database (dev domains repeated, every
# other copy reversed as a decoy) with 6400 queries, see "Scale" below
python3 -I mkbig.py 6700000 big_db.faa big_q.faa 6400
./search/run.sh big_q.faa big_db.faa big_out.tsv 8
```

## References consulted

* Farrar, *Striped Smith-Waterman speeds database searches six times over
  other SIMD implementations*, Bioinformatics 2007 — the striped SW layout and
  the lazy-F loop.
* Altschul & Gish, *Local alignment statistics*, Meth. Enzymol. 1996; and the
  NCBI BLAST length-adjustment / α,β formulation — e-value model.
* Murphy, Wallqvist & Levy, *Simplified amino acid alphabets for protein fold
  recognition*, Protein Eng. 2000 — the reduced alphabet used for seeding.
* Ma, Tromp & Li, *PatternHunter*, Bioinformatics 2002 — spaced seeds.
* Karlin & Altschul 1990 — λ as the positive root of Σ p_a q_b e^{λ s_ab} = 1
  (used for the ungapped reference λ and the composition experiment).

No existing search program or library was called, linked, vendored or
transcribed; everything above is implemented in `src/main.cpp`.
