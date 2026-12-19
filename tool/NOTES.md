# Ortholoom

Ortholoom (version 0.1.0) infers root-level orthogroups from a flat tar archive of
protein FASTA files, one proteome per member. Every input protein is written exactly
once as `group_id<TAB>protein_id`; proteins without accepted relationships become
singleton groups. Everything (archive parsing, alignment, graph construction,
clustering) is implemented from scratch in one C++17 source file. No external
programs or libraries are called, and there are no fitted models or embedded data
apart from the public BLOSUM62 substitution matrix and the published Karlin-Altschul
constants for it.

## Algorithm

### 1. Homology search

* **Scoring:** local Smith-Waterman alignment with BLOSUM62, affine gaps (open 11,
  extend 1, BLAST convention), score only. Bit scores use the published gapped
  Karlin-Altschul parameters for BLOSUM62 11/1 (lambda = 0.267, K = 0.041). A pair
  is a hit if `E = max(len_a, len_b) * total_residues * 2^-bits <= 1e-3`. Alignment
  scores are symmetric, so each unordered pair is aligned once.
* **Kernel:** Farrar's striped SIMD algorithm with 16-bit saturating lanes, written
  twice (SSE2 with 8 lanes and AVX2 with 16 lanes). The AVX2 version is selected at
  run time with `__builtin_cpu_supports`, so the binary also runs on CPUs without
  AVX2. When a score saturates (>= 32000), the pair is re-aligned with a scalar
  32-bit Gotoh implementation. The three kernels give identical scores (checked on
  the development set, see Development results).
* **Exhaustive or prefiltered:** if the estimated exhaustive cost
  (`0.5 * total_residues^2` DP cells) fits in about 20 s at a conservative
  per-thread throughput, all pairs are aligned. At most 16 threads are counted, so
  exhaustive mode is never used above about 2.3 M residues (AVX2). Otherwise a seed
  prefilter selects candidates:
  * Two spaced seed shapes over a 10-letter reduced alphabet (LVIM, C, A, G, ST, P,
    FYW, EDNQ, KR, H).
  * The seed weight (5-8) is the smallest one for which the expected number of
    random seed matches per query stays at or below 300,000. The estimate is
    `2 shapes * mean_length * total_residues * f2^w`, where `f2` is the
    reduced-alphabet match probability measured on the input. At mean length 500 and
    f2 = 0.154 (dev value), this gives weight 5 up to about 3.5 M residues, weight 6
    up to about 22 M, and weight 7 above that. Shapes: 1101101/10110011 (w5),
    11101011/1100101011 (w6), 111011011/11010011011 (w7),
    11101101011/101101001111 (w8).
  * Code spaces above 2^24 are hashed into 2^24 buckets. Each shape has a CSR index.
    Over-represented seeds (more than max(200, 60 x mean) occurrences, mostly
    low-complexity regions) are skipped.
  * Per query, pass 1 walks the seed hits in query-position order (both shapes
    interleaved) and keeps the two most recent diagonals per target. A target is
    flagged when a hit lands within +-3 diagonals of either one (BLAST-style two-hit
    test with indel tolerance).
  * Pass 2 collects (target, diagonal) keys of flagged targets only, so random
    single hits are never sorted. A flagged target is a candidate if, after sorting,
    it has 2 or more hits within +-3 diagonals and its best-diagonal ungapped
    BLOSUM62 segment score reaches the cutoff (22 at weight 5; 32 at weight 6 or
    more, where candidate volume, not the cutoff, limits cost and the dev
    sensitivity was the same at 22-40).
  * At most 400 candidates per query are kept, ranked by ungapped score. The union of
    both directions is then aligned with the SIMD kernel.

### 2. Similarity normalisation

Every protein is aligned to itself to get a self bit score. Two similarities are used:

* `nsim(a,b) = bits / sqrt(self_a * self_b)`, a length- and composition-normalised
  similarity in [0,1], used for the orthology graph.
* `csim(a,b) = bits / min(self_a, self_b)`, a containment similarity that is robust to
  fragments, used for cluster merging.

### 3. Orthology graph: reciprocal near-best hits and root-level thresholds

* For every protein `a` and every other species `S`, record the best `nsim` from `a`
  to any protein of `S`.
* A pair (a,b) from different species is a **reciprocal near-best hit (RBNH)** if each
  is within a factor 0.9 of the other's best hit in its species. The tolerance lets
  co-orthologs, such as both ohnologs of a whole-genome duplication (WGD), pair with
  their single-copy ortholog.
* Each protein gets a threshold `thr(a)`, the minimum `nsim` over its RBNHs. This is
  the similarity of its most divergent ortholog, a proxy for divergence at the root.
  Proteins without any RBNH use their best hit's similarity.
* An edge (a,b) is kept if it is an RBNH or if `nsim(a,b) >= thr(a)` and
  `nsim(a,b) >= thr(b)`. This adds in-paralogs and co-orthologs that are more similar
  than the most divergent ortholog of *both* genes. Requiring both genes, rather than
  either, was decisive for precision on the development data (see results).
* Edge weights are `nsim` divided by the median RBNH similarity of the species pair.
  This keeps distant species pairs from being down-weighted in clustering. Same-species
  pairs use the largest factor of that species.

### 4. Clustering

The Markov Cluster algorithm (MCL; expansion 2, inflation 1.5, self-loops set to the
column maximum, pruning below 1e-5, at most 300 entries per column (fewer, down to
50, for components above about 11,000 nodes), up to 200
iterations) runs on each connected component with 3 or more nodes. Clusters are the
connected components of the converged matrix's non-zero pattern.

### 5. Splitting fused paralogous families (duplication-aware check)

Each species gets a duplication propensity: the fraction of multi-species clusters in
which it has two or more members. A species is duplication-rich if its propensity is
at least max(0.03, 0.25 x the highest propensity). Post-WGD species are
duplication-rich; on dev they score 0.18-0.20 versus 0.00 for the others.

A cluster of 4 or more proteins in which at least 2 non-duplication-rich species carry
two or more copies looks like a fusion of paralogous families, since a root-level
family rarely has independent duplicates in several such lineages. It is re-clustered
with MCL at inflation 2.5, 4 and 7, and, if all fail, by connected components of the
strict reciprocal best hits inside the cluster. The first split that at least halves
the number of duplicated non-duplication-rich species is accepted. On the default dev
run no cluster qualifies. Its value was measured with deliberately loosened graph
settings that create fusions (see Development results).

### 6. Absorbing lineage-restricted clusters (root-level parsimony step)

Faster-evolving duplicate copies, typically one ohnolog of each post-WGD species,
often form their own small cluster. Their similarity to the single-copy orthologs is
much lower than that of the sister copy, so the reciprocal-hit logic cannot attach
them. In the development data this was the dominant error. A cluster C2 is merged
into cluster C1 when all of these hold:

1. C1 covers more species than C2. Prototype versions required C2's species set to be
   a strict subset of C1's. This was relaxed (`--merge-subset=0`, no change on dev)
   so that a species whose only surviving copy went with the faster-evolving cluster,
   which happens with reciprocal ohnolog loss, does not block the merge.
2. C1 is the best external target of C2: summed per-member best `csim`, beating the
   runner-up cluster by a factor of 2 or more. On dev the 13 accepted merges had
   margins of 3.5, 5.2, 6.9, 29.7, or no competing cluster at all.
3. The mean best `csim` of C2's members to C1 is at least 0.5 times the median
   cross-species `csim` within C1. C2 must be about as close to C1 as C1's own
   orthologs are to each other.
4. Every species in C2 often carries in-cluster duplicates in the clustering after
   MCL and the fusion check: its duplication propensity is at least max(0.03, 0.25 x
   the highest propensity of any species). Merges therefore only add genes from
   duplication-rich lineages, such as post-WGD species, which the tool detects from
   the data. This is the parsimony argument: such a cluster is explained by
   duplications after the root rather than by an older duplication plus losses in all
   other lineages.
5. An outgroup exists: at least one species is not duplication-rich, among species
   that appear in at least 10% as many multi-species clusters as the
   best-represented species. Such a species places the duplications after the
   root. If every species is duplication-rich, for example when all input species
   descend from the same WGD, the duplications may predate the root, so nothing is
   merged. `--merge-outgroup=0` turns this guard off.

Merges are computed on the clustering after the fusion check and applied together
with union-find. The number of species strictly grows along a merge chain (condition
1), so no cycles are possible.

### 7. Output and determinism

Groups are numbered `OG0000001...` in order of their first member. Members follow the
archive order (members sorted by name) and then the FASTA order. Every parallel stage
writes into per-item slots, and ties are broken by protein index. The output is
therefore identical for any thread count and for either SIMD kernel (verified, see
below).

## Workflow

* **Inputs:** `run.sh <proteomes.tar> <out.tsv> <threads>`. The tar archive must be
  flat and uncompressed (ustar, GNU and PAX headers are read; GNU long names are
  supported). Every regular member whose base name does not start with `.` is read as
  one proteome (FASTA). Protein IDs are the first whitespace-delimited token after
  `>`.
* **Source files:**
  * `src/ortholoom.cpp`: the whole tool, in stages: `load_input` (tar + FASTA),
    `run_search` (self scores, exhaustive or `build_index` + `prefilter_candidates`,
    then SIMD Smith-Waterman via `Aligner`), `infer_groups` (normalisation, RBNH,
    thresholds, graph, `mcl_component`), `split_fused_clusters`,
    `merge_subclusters`, and `write_output`.
  * `build.sh`: compiles `src/ortholoom.cpp` with
    `-O3 -std=c++17 -pthread -static-libstdc++ -static-libgcc` into `build/ortholoom`.
    Compilers are tried in order: `$CXX` if set, then `/opt/nbb-agent-env/bin/g++`,
    `g++`, `c++` and `clang++`. The first that compiles wins, falling back to dynamic
    linking if static linking fails. The system GCC 8.5 here has no C++ headers, which
    is why fallbacks exist. Static libstdc++ means the binary does not need the
    toolchain's `LD_LIBRARY_PATH` at run time (verified). No `-march` flag: baseline
    x86-64 code, with the AVX2 kernel chosen at run time.
  * `run.sh`: POSIX `sh` entry point. It creates the output file's directory if
    needed, builds on first use if the binary is missing, then execs
    `build/ortholoom <tar> <out> <threads>`. Tested via `sh`, `bash` and direct
    execution, with absolute and relative paths.
  * `tool.json`: name, version, execution profile (cpu, protein).
* **Stages at run time:** read archive → encode sequences → self alignments → hit
  search → orthology graph → MCL per component → fusion split
  (`split_fused_clusters`) → lineage-restricted merge (`merge_subclusters`) → write
  TSV. A progress log goes to stderr.
* **Output:** headerless TSV `group_id<TAB>protein_id`, one line per input protein.
* **Optional developer flags** (not used by `run.sh`): `--key=value` after the thread
  count, e.g. `--tol`, `--inflation`, `--merge=0`, `--merge-outgroup=0`,
  `--force-prefilter=1`, `--simd=0|1|2`, `--dump=<hits.tsv>`, `--verbose=0`.

## References

* Smith TF, Waterman MS (1981) Identification of common molecular subsequences.
  J Mol Biol 147:195-197.
* Gotoh O (1982) An improved algorithm for matching biological sequences. J Mol Biol
  162:705-708.
* Farrar M (2007) Striped Smith-Waterman speeds database searches six times over other
  SIMD implementations. Bioinformatics 23:156-161.
* Henikoff S, Henikoff JG (1992) Amino acid substitution matrices from protein blocks.
  PNAS 89:10915-10919 (BLOSUM62).
* Altschul SF, Gish W (1996) Local alignment statistics. Methods Enzymol 266:460-480
  (gapped lambda/K for BLOSUM62 11/1).
* Murphy LR, Wallqvist A, Levy RM (2000) Simplified amino acid alphabets for protein
  fold recognition and implications for folding. Protein Eng 13:149-152 (10-letter
  reduced alphabet).
* Ma B, Tromp J, Li M (2002) PatternHunter: faster and more sensitive homology search.
  Bioinformatics 18:440-445 (spaced seeds).
* Steinegger M, Söding J (2017) MMseqs2 enables sensitive protein sequence searching
  for the analysis of massive data sets. Nat Biotechnol 35:1026-1028 (idea of
  k-mer double-hit prefiltering followed by ungapped scoring; no code used).
* van Dongen S (2000) Graph clustering by flow simulation. PhD thesis, University of
  Utrecht (MCL).
* Emms DM, Kelly S (2015) OrthoFinder: solving fundamental biases in whole genome
  comparisons dramatically improves orthogroup inference accuracy. Genome Biol 16:157
  (idea of reciprocal best normalised hits defining per-gene thresholds before MCL; no
  code used).
* Remm M, Storm CEV, Sonnhammer ELL (2001) Automatic clustering of orthologs and
  in-paralogs from pairwise species comparisons. J Mol Biol 314:1041-1052
  (in-paralog concept).
* Byrne KP, Wolfe KH (2005) The Yeast Gene Order Browser: combining curated homology
  and syntenic context reveals gene fate in polyploid species. Genome Res 15:1456-1461
  (background on WGD ohnolog structure, which motivated the merge step; no data used).

## Development results

All measurements used only the supplied development set `../dev/mini/` (6 proteomes,
626 proteins, 100 reference families of sizes 4-8, closed-world scoring), or subsets
of its taxa. Machine: AMD EPYC 7543 (AVX2), 8 threads allotted.

### Commands

```
cp -r orthologs /tmp/olfresh && bash /tmp/olfresh/build.sh   # fresh copy, from work/
/tmp/olfresh/run.sh ../dev/mini/proteomes.tar scratch/results/out.tsv 8
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv scratch/results/out.tsv
```

The final default output (MD5 f2277eed5afd2613861328951f479cbc), its stderr log and
the scorer's JSON are kept in `work/scratch/results/`, outside the tool directory.

Parameter variants were run directly as `build/ortholoom <tar> <out> 8 --key=value`.
Taxon-subset sets were made by repacking subsets of the dev tar members, with
`ids.txt` and `truth.tsv` restricted to the retained proteins. Family subsets were
made the same way, keeping only the proteins of randomly chosen families. The
helpers are in `work/scratch/` and are not part of the submitted tool:
`mksubsets.py` and `mkfamsubsets.py` build the subsets; `sweep.sh "<flags>" ...` runs
and scores dev; `subeval.sh` and `fameval.sh` run and score all subsets.
`score.sh` wraps `../score.py` and prints F1, precision, recall and family
exact/split/fused counts. All comparisons were run under bash.

### Quality (weighted pair F1 from `score.py`, dev/mini, 8 threads)

All rows were re-measured with the final binary. Flags are given explicitly.

| configuration (flags) | F1 | precision | recall | groups | exact / split / fused families |
|---|---|---|---|---|---|
| final default (no flags) | **1.0000** | 1.0000 | 1.0000 | 100 | 100 / 0 / 0 |
| prefilter forced, automatic weight 5 (`--force-prefilter=1`) | 1.0000 | 1.0000 | 1.0000 | 100 | 100 / 0 / 0 |
| prefilter forced, weight 6 (`--force-prefilter=1 --seed-weight=6`) | 0.9956 | 1.0000 | 0.9913 | 102 | 98 / 2 / 0 |
| prefilter forced, weight 7 | 0.9940 | 1.0000 | 0.9881 | 103 | 97 / 3 / 0 |
| prefilter forced, weight 8 | 0.9860 | 1.0000 | 0.9724 | 107 | 94 / 6 / 0 |
| no merge step (`--merge=0`) | 0.9644 | 1.0000 | 0.9312 | 113 | 87 / 13 / 0 |
| no merge, connected components instead of MCL (`--merge=0 --cluster=0`) | 0.9673 | 1.0000 | 0.9367 | 112 | 88 / 12 / 0 |
| no merge, strict reciprocal best (`--merge=0 --tol=1.0`) | 0.9293 | 1.0000 | 0.8679 | 125 | 75 / 25 / 0 |
| no merge, edge if above *either* threshold, no split (`--merge=0 --edge-mode=2 --split=0`) | 0.9221 | 0.8999 | 0.9454 | 108 | 86 / 10 / 4 |
| same with the split step (`--merge=0 --edge-mode=2`) | 0.9719 | 1.0000 | 0.9454 | 110 | 90 / 10 / 0 |
| first merge prototype: no duplication or outgroup guard, no ratio, strict subset (`--merge-min-dup=0 --merge-rel-dup=0 --merge-outgroup=0 --merge-ratio=0 --merge-subset=1`) | 0.9139 | 0.8414 | 1.0000 | 96 | 92 / 0 / 8 |
| merge ratio 0.4 without duplication or outgroup guard (`--merge-min-dup=0 --merge-rel-dup=0 --merge-outgroup=0 --merge-ratio=0.4`) | 0.9762 | 0.9536 | 1.0000 | 99 | 98 / 0 / 2 |

The 13 splits without the merge step were all of one kind: one ohnolog of each
post-WGD species (taxa 05 and 06, the only taxa with in-family duplicates) evolved
faster and formed its own 2-member cluster (once a 73-residue fragment). In the
merge-candidate analysis, correct merges had ratio 0.54-0.97 (containment similarity
to target / target internal median) and wrong candidates 0.03-0.42. The threshold
0.5 was set between these, so it is tuned on this small set.

A wider check (`--merge-ratio=0 --log-merges=1`) pooled the full dev set, the 12 taxon
subsets and the 9 family subsets. These overlap, so the cases are not independent.
189 merge candidates passed the duplication and margin guards: 186 correct (lowest
ratios 0.382, 0.436, 0.454, 0.515) and 3 wrong (ratios 0.066, 0.090 and 0.378, all in
the 2-taxon subset, where post-WGD-only families really exist).

| ratio threshold | correct merges accepted | wrong merges accepted |
|---|---|---|
| 0.35 | 186 | 1 |
| 0.40 | 185 | 0 |
| 0.45 | 184 | 0 |
| **0.50 (default)** | 183 | 0 |
| 0.55 | 177 | 0 |

0.5 was kept. A wrong merge of a small family costs far more weighted false
positives than a missed merge costs recall.

### Stress test of the fusion split (deliberately loosened graph settings)

To check the split step on real paralog fusions, the graph was loosened so that the
closest paralogous families in dev (e.g. Anc_1.211/Anc_3.249, Anc_2.164/Anc_8.614)
fuse. Each fused cluster had 2 copies in all four non-WGD taxa.

| setting | full dev F1, split off | full dev F1, split on | 12-subset mean, split off | 12-subset mean, split on |
|---|---|---|---|---|
| edge if above either threshold (`--edge-mode=2`) | 0.9500 (4 fused) | 1.0000 | 0.9640 | 0.9954 |
| same, without merge step | 0.9221 | 0.9719 | - | - |
| tolerance 0.6 (`--tol=0.6`) | 0.9744 (2 fused) | 0.9968 | 0.9689 | 0.9898 |
| tolerance 0.6 + either threshold | 0.9500 (4 fused) | 0.9968 (0 fused) | 0.9438 | 0.9884 |
| threshold scale 0.7 (`--thr-scale=0.7`) | 0.9744 (2 fused) | 1.0000 | 0.9891 | 0.9981 |

Before the strict-RBH fallback was added, MCL-only splitting left one fusion
(Anc_1.211 + Anc_3.249, cross-family nsim 0.60) at tolerance 0.6 + either threshold
(full dev F1 0.9744; subset means 0.9798 at tolerance 0.6 and 0.9758 combined).

### Stress test of the merge step (deliberately tightened settings)

Tightened settings that create extra splits; in all cases precision stayed 1.0000
with the merge step on:

| setting | full dev F1, merge off | full dev F1, merge on | 12-subset mean, merge off | 12-subset mean, merge on |
|---|---|---|---|---|
| strict reciprocal best (`--tol=1.0`) | 0.9293 | 0.9984 | 0.9287 | 0.9968 |
| inflation 4 (`--inflation=4`) | - | 1.0000 | 0.9532 | 0.9964 |
| threshold scale 1.3 (`--thr-scale=1.3`) | 0.9644 | 1.0000 | 0.9580 | 0.9981 |
| E-value 1e-10 (`--evalue=1e-10`) | 0.9597 | 0.9912 | 0.9541 | 0.9927 |

### Taxon-subset robustness (12 subsets of the 6 dev taxa, 2-5 taxa each)

Mean F1 with the final default: **0.9981** (min 0.9953). With `--merge=0`: 0.9583.
Varying single parameters across the subsets (tolerance 0.8-1.0, inflation 1.2-3.0,
connected components instead of MCL, E-value 1e-5 to 1e-2, merge margin 1.5, merge
ratio 0.4-0.6) changed the mean only between 0.9950 and 0.9986 (re-checked with the
final binary: tolerance 0.8/0.95/1.0 gave 0.9981/0.9977/0.9968; inflation 1.2/2/3 and
connected components 0.9981; merge ratio 0.4/0.6 gave 0.9986/0.9950). The remaining
errors are one ohnolog pair just below the merge ratio and one 2-member family.

### Family-subset robustness (random 10, 25 and 50 of the 100 dev families, 3 seeds each)

Proteins outside the chosen families were removed. Final default: F1 1.0000 on all 9
subsets. With `--merge=0`: mean 0.9700 (0.9578-0.9774). Even with only 10 families,
the post-WGD taxa had duplication propensity 0.09-0.20 and the others 0.00, so the
duplication guard stayed clear-cut.

### Post-WGD-only subset (taxa 05 and 06) and the outgroup guard

The outgroup guard (merge condition 5) was added last. This subset was used to check
it: the two post-WGD taxa repacked alone, 263 proteins. The LCA of these two species
is younger than the WGD, so under the task's definition ohnologs belong to different
groups. The labels inherited from the dev truth still put both ohnologs in one
family, so **this subset has no valid truth**. The inherited-label F1 values below
only show what changed; they are not quality estimates.

| run | merges | groups | inherited-label F1 | exact / split / fused |
|---|---|---|---|---|
| guard off (`--merge-outgroup=0`) | 3 | 126 | 0.8346 | 70 / 28 / 0 |
| default (guard on; same as `--merge=0`) | 0 (skipped) | 129 | 0.8189 | 67 / 31 / 0 |

* Both taxa had duplication propensity 0.03, exactly at the threshold, so both counted
  as duplication-rich. Without the guard, three single proteins were merged into
  two-member ortholog clusters.
* MCL already separated most ohnolog pairs into ortholog pairs. Splits against the
  inherited labels are what the LCA definition asks for here, but the correct pairing
  of ohnologs across the two species could not be checked.
* The guard did not change any dev or subset result: the default dev output MD5 is
  the same as before (f2277eed...). Every row of the quality table and both stress
  tables were re-measured with the final binary and gave the values shown, and the
  12 taxon-subset and 9 family-subset means are unchanged (0.9981 and 1.0000). Every
  dev-derived subset with a pre-WGD taxon had pre-WGD propensities of 0.00, so the
  guard never triggered there.

### Speed and memory (dev/mini, 313,880 residues)

* Fresh build (`build.sh`, static libstdc++): 5.4 s wall.
* `run.sh` end-to-end (final version, exhaustive mode): 5.61 s with 1 thread, 2.81 s
  with 2, 1.40 s with 4, 0.70 s with 8, 0.71 s with 16 (8 cores allotted). Peak RSS
  3.5-8.0 MB.
* Alignment kernels on the 195,625 exhaustive pairs (4.9e10 DP cells, 8 threads):
  scalar 10.9 s, SSE2 1.08 s, AVX2 0.71 s total run time. All three gave byte-identical
  hit tables.
### Prefilter sensitivity

* Prefilter sensitivity on dev (forced prefilter, compared with the 2,676 exhaustive
  hits, of which 1,724 are within-family). The first rows are earlier prototypes with
  a sort-based double-hit test; the last block is the final two-pass version:

  | variant | seed weight | candidate pairs | hits missed (all) | within-family missed | dev F1 |
  |---|---|---|---|---|---|
  | 1 shape, sort-based | 5 | 64,241 | 64 | 3 | 1.0000 |
  | 1 shape, sort-based | 6 | 17,919 | 182 | 16 | 0.9940 |
  | 1 shape, sort-based | 7 | 4,293 | 289 | 61 | 0.9869 |
  | 1 shape, sort-based | 8 | 2,179 | 643 | 89 | 0.9797 |
  | 2 shapes, sort-based | 5 | 91,510 | 35 | 2 | 1.0000 |
  | 2 shapes, sort-based | 6 | 40,789 | 96 | 3 | 0.9973 |
  | 2 shapes, sort-based | 7 | 9,681 | 199 | 32 | 0.9940 |
  | 2 shapes, sort-based | 8 | 2,904 | 561 | 63 | 0.9860 |
  | 2 shapes, two-pass, 1-slot diagonal memory | 6 | 17,629 | 171 | 12 | 0.9940 |
  | **final**: 2 shapes, two-pass, 2-slot memory, cutoff 22 | 5 | 87,027 | 35 | 2 | 1.0000 |
  | same, cutoff 28 | 5 | 37,681 | 78 | 6 | 1.0000 |
  | same, cutoff 34 | 5 | 13,531 | 130 | 8 | 0.9984 |
  | same, cutoff 22 | 6 | 32,547 | 126 | 5 | 0.9956 |
  | same, cutoff 34 | 6 | 7,471 | 195 | 5 | 0.9956 |
  | same, cutoff 40 | 6 | 3,955 | 215 | 5 | 0.9956 |
  | **final** (automatic cutoff 32 at w>=6) | 6 | 9,706 | 186 | 5 | 0.9956 |
  | **final** (automatic cutoff 32 at w>=6) | 7 | 4,492 | 223 | 33 | 0.9940 |
  | final mechanics, cutoff 22 | 7 | 8,784 | 206 | 32 | 0.9940 |
  | final mechanics, cutoff 22 | 8 | 2,835 | 566 | 64 | 0.9860 |

  On dev the automatic choice is weight 5. Prefilter run time on dev (8 threads):
  index 0.03 s, prefilter 0.13 s, alignment of 87,027 pairs 0.40 s.
  Taxon subsets with forced prefilter: mean F1 0.9977 (exhaustive: 0.9981).

### Determinism

Final version: outputs for 1, 2, 4, 8 and 16 threads, forced prefilter (1 and 8
threads), the SSE2 kernel (1 and 8 threads), and GNU/PAX/system-tar repacks of the
archive all had the same MD5 (12 files). On dev the exhaustive and automatic-prefilter
modes give identical output. Earlier checks also covered 3 threads and forced
weight-7 prefiltering, which gives a different output that is still identical across
1, 3 and 8 threads.

Order invariance: the dev archive was repacked with member names reversed in sort
order and proteins reversed within every file. The resulting partition was identical
to the original's in default mode, with forced prefilter, and under the stressed
settings `--tol=1.0`, `--edge-mode=2` and `--tol=0.6 --edge-mode=2`. Group numbering
differs, as expected.

Memory safety: the final source was built with `-fsanitize=address,undefined` and run
on dev in exhaustive, forced-prefilter (weight 8), scalar-kernel and stressed-setting
modes, and on single-proteome and single-protein subsets, with no reports.

Virtual-memory limits: with `ulimit -v` at 400, 200, 100 and 60 MB, 8 requested
threads ran to completion with identical output (16 threads in prefilter mode at
200 MB as well). Before this was hardened, the run aborted at 400 MB because
each helper thread reserves a stack and a 64 MB malloc arena. The tool now caps malloc
arenas (`mallopt(M_ARENA_MAX, 2)`), runs work on the calling thread too, and continues
with fewer threads if a thread cannot be created. Peak RSS on dev is 3.5-8 MB.

### Not measured

* Runtime and memory on inputs larger than dev/mini: not measured, because only
  dev/mini is supplied and generating larger test sets is not allowed. By design the
  prefilter stores 6 bytes per indexed residue per shape (2 shapes) plus an offset
  table per shape (0.4 MB at weight 5, 4 MB at weight 6, 40 MB at weight 7, 67 MB at
  weight 8, where codes are hashed).
  Per-thread prefilter state is 9 bytes per protein (two recent diagonals and a flag).
  Candidate lists hold at most 400 targets per query. Hits and best-hit lists are
  stored sparsely. The exhaustive/prefilter switch assumes 8e9 (AVX2) or 5e9 (SSE2)
  DP cells/s per thread and counts at most 16 threads. Measured AVX2 throughput on
  dev was about 9-10e9 cells/s per thread.
* Accuracy with many paralogous families, more species (e.g. reciprocal ohnolog loss
  across many post-WGD species), or background (non-family) proteins was not
  measured. Dev/mini has none of these apart from one small group of five
  paralogous families (cross-family similarity up to 0.60 nsim), which the default
  keeps separate. Dev F1 = 1.0 after tuning on a set this small should not be read as
  an estimate of accuracy on harder sets.

## Limits

* **Profiles:** CPU only, protein sequences only (`tool.json` declares
  `{"device": "cpu", "sequence_type": "protein"}`). SIMD kernels exist only for
  x86/x86-64 (SSE2 baseline, AVX2 when available). On other architectures the source
  compiles with the portable scalar kernel, which is about 10x slower; it gave identical
  dev output in a simulated non-x86 build. That build was not run on real non-x86
  hardware.
* **Sequence evidence only:** no gene order or synteny, no gene trees, no species
  tree. Orthology versus paralogy is decided from alignment-score heuristics. Old
  paralogs that are as similar as the most divergent orthologs can be joined, and very
  fast-evolving orthologs can be split off.
* **Root placement is implicit.** The merge step assumes that lineages rich in
  in-cluster duplicates (e.g. post-WGD species) duplicated *after* the root. It is
  skipped when no outgroup species without frequent duplicates exists, which is
  expected when every input species shares the duplication. If the root is younger
  than the WGD but some input species still look duplication-poor (e.g. because MCL
  separated most of their ohnologs, or they lost most duplicates), the merge step can
  wrongly join ohnolog groups that the reference splits. `--merge=0` disables the
  step.
* **Fusion split assumption:** a cluster where two or more non-duplication-rich
  species carry duplicates is treated as a fusion of paralogous families and
  re-clustered. A true family with duplications shared by several such lineages after
  the root would then be split. The split is only accepted if it halves the
  duplicated-species count, and it never triggered on the default dev run.
* **Tuned on a tiny set:** the merge ratio (0.5), duplication guards (0.03, 0.25),
  near-best tolerance (0.9) and inflation (1.5) were chosen or checked on dev/mini
  (626 proteins) and its taxon subsets only.
* **Large inputs:** the seed prefilter loses sensitivity at the higher seed weights
  used for big inputs (on dev, weight 7 missed 33 of 1,724 within-family hits; weight
  5 missed 2). At most 400 candidates per query are aligned, so in prefilter mode a
  very large family (more than 400 homologues of one protein) can lose distant
  members. Runtime and memory beyond dev size were not measured.
* **Low-complexity regions:** over-represented seeds are skipped by the prefilter, but
  alignments are not masked. Compositionally biased regions (e.g. Q/N-rich) can add
  spurious weak hits; the reciprocal-hit thresholds usually keep them out of the graph.
* **Fragments and partial genes** are rescued only by the merge step, and only in
  duplication-rich species. Elsewhere a fragment may stay a singleton.
* **Seeding** covers only the first 65,535 residues of a protein; alignment always
  uses the full sequence.
* **Inputs:** a single-proteome archive still groups close within-species paralogs.
  Duplicate protein IDs in the input are not detected and would make the output
  invalid (the task guarantees unique IDs).
* The E-value cutoff scales with the total residue count of the input, so the same
  pair can pass in a small dataset and fail in a very large one.
