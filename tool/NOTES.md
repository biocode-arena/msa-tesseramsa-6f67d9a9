# TesseraMSA

A multiple sequence aligner for protein families: one input FASTA per family,
one aligned FASTA per family. Everything runs on the CPU with OpenMP; no GPU
code is used (this run has none), and no third-party alignment code, library or
program is called, linked or vendored - numpy/scipy are not used at all.

* Software name: `TesseraMSA` (see `tool.json`), version 0.6.0.
* Entry point: `align/run.sh <in.fasta> <out.afa> <threads>`.
* Build: `align/build.sh` compiles `align/src/*.cpp` into `align/tessera`.

## Algorithm

TesseraMSA is a consistency-driven progressive aligner with a probabilistic
pairwise model and two nested optimisation loops. The design goal is accuracy
below 30 % pairwise identity, where a plain substitution matrix misaligns: the
substitution score is used only to build pairwise evidence, and the multiple
alignment is assembled from residue-pair evidence instead.

### 1. Alphabet and substitution model

Residues are mapped to the 20 standard amino acids plus `X` (everything
unknown, including `B`, `Z`, `U`, `*`, digits). The scoring matrix is BLOSUM62
(Henikoff & Henikoff 1992) with its standard background frequencies; the
original input letters are kept alongside the encoded residues so the output
contains exactly the input characters.

### 2. Pairwise evidence: a pair hidden Markov model

For every pair of sequences that enters the library, a forward/backward pass
over a three-state (match, gap in A, gap in B) pair HMM is run:

* match emission `w(a,b) = 2^(BLOSUM62(a,b) / ftemp)`,
* gap opening and extension weights `2^(-gopen/ftemp)`, `2(-gext/ftemp)` from
  the same BLOSUM62 scale used by the argmax dynamic programme,
* an alignment may start and end in any cell, i.e. end gaps are free.

Forward and backward values are scaled row by row (the log scale factors are
carried along), which keeps everything in double range for any realistic
sequence length. The product of the two gives, for every residue pair, the
posterior pairing probability

    pp(i,j) = P(x_i is aligned with y_j | x, y, model).

Two things are extracted from this ensemble:

* **distances**: `d(x,y) = 1 - (sum of pp) / mean(len_x, len_y)`, i.e. one minus
  the expected aligned fraction (an expected-accuracy distance);
* **the residue-pair library**: all pairs with `pp >= ppmin`, each carrying the
  weight `pp^sharp` (scaled to int8) multiplied by the entry weight. Unlike an
  argmax pairwise alignment, this records *how certain* each pairing is: in an
  unalignable loop the posterior mass is spread thinly over many alternatives
  and contributes little, while a conserved block yields a few strong pairs.

A memory guard bounds the library: if a pair of long, weakly related sequences
would report more than 24 pairs per residue, only locally dominant alternatives
(`pp` within a factor of the best partner of both residues) are kept.

When the number of sequences is too large for all pairs (or the time budget too
small), the library is restricted to the `k` nearest neighbours of each sequence
under a fast 4-mer distance over a 7-letter reduced alphabet (histogram
intersection); distances for never-computed pairs are an affine calibration of
the k-mer distance onto the computed ones. `k` itself is chosen from the cost
estimate so the pass fits the time budget.

### 3. Guide tree

UPGMA (average-linkage, Sokal & Michener 1958) on the posterior expected-accuracy
distance matrix. The tree is rebuilt from scratch in every consistency pass, so
the topology always reflects the current, better pairwise evidence.

### 4. Progressive alignment with consistency

Groups are merged bottom-up in tree-generation order (merges of the same depth
run in parallel). A group keeps its rows (residue index or gap per column), its
per-column residue frequencies `f_c(a)`, its weighted occupancy and a per-column
**gap propensity** `gp[c] = occupancy * (0.5 + 0.5 * dominant-residue fraction)`
clamped to `[0.2, 1]`.

The profile-profile cell score for column `i` of group A against column `j` of
group B is

    S(i,j) = bw * sum_ab fA_i(a) fB_j(b) BLOSUM62(a,b)       (substitution term)
           + lam * (K(i,j) - cen * rho * M(i,j)) / (M(i,j) + kap)   (consistency)

with

    K(i,j) = weight of library pairs that put a residue of column i together
             with a residue of column j,
    M(i,j) = A[i] * occB[j], the weight of library pairs that *could* (each
             side has a residue there), estimated factorised so it costs O(1)
             per cell instead of a cross product,
    rho    = the average linkage fraction over the whole matrix, so `cen`
             subtracts the background level of chance co-location.

`K` is accumulated by walking only the library entries that cross the current
cut, using residue-to-column maps built for the two groups; the cost per merge
is proportional to the number of crossing library pairs, not to |A|x|B|.

Gaps are affine. Opening a gap in A opposite column `j` of B costs
`-go * (1 + gamma * (gpB[j] - 1))`, i.e. gaps are most expensive opposite
conserved, fully occupied columns and cheapest in insert regions; a gap that
spans the whole other profile (a new column for one group) pays the full
`-go`. `freeEnds` selects whether terminal gaps of the merged alignment are
free (Smith-Waterman-style recursion) or penalised.

If the consistency matrix would be larger than a fixed cell cap, the merge is
done with a banded DP (band around the proportional diagonal) whose cell scores
are computed on the fly; then only the substitution term is used.

### 5. Consistency passes (pinned profiles)

A single sequence-sequence alignment is the weak link at remote homology. After
a first alignment exists, every residue is re-represented by the **pinned
profile** of the column it sits in - the residue distribution of that column
computed with both partners of the comparison removed (leave-one-out, so a
sequence never reinforces itself), optionally smoothed with
`psm * background(a)`. Pairs of pinned profiles are then compared with the same
pair HMM forward/backward machinery, which yields a new, much less noisy
posterior library and new distances; the tree, the progressive step and the
refinement are re-run with them. The pass repeats until the new alignment
reproduces more than 99.9 % of the previous consistency signal (converged) or
the time budget says stop; the number of passes adapts to the family size.

### 6. Iterative refinement

Every move is accepted only if it strictly increases the weighted consistency
objective (the total posterior library weight that the alignment reproduces),
which is recomputed exactly at the end of each round:

* **subtree split moves**: for an internal node, the clade below it and the rest
  of the family keep their internal layouts, are re-extracted as two profiles and
  re-merged with the profile-profile DP of section 4 (including consistency); the
  move is kept if the crossing library weight improves.
* **sequence vs profile moves**: each sequence is re-aligned against the profile
  of all others (its own contribution removed column-wise) with the same scoring
  function. These run in parallel batches; accepted moves are applied together,
  which is exact because such a move only inserts new columns and never reorders
  existing ones.
* **projection moves** (implemented, off by default): place all residues of a
  sequence into existing columns by an exact monotone-injection dynamic
  programme that maximises the library weight directly. On the development set
  this slightly reduced TC/SP, so the default is off.

Rounds stop when no move improves or the relative gain falls below 1e-4.

### 7. Time and memory control

`run.sh` passes the thread count; the aligner works with an internal wall-clock
budget (auto: 150 s for families up to 40 sequences, 300 s for medium families,
220 s for 500+ sequences; overridable with `--budget`). Every stage checks the
deadline: the initial pair pass may shrink its neighbourhood, consistency passes
may be skipped, and refinement rounds stop early, so a family always finishes
well inside the benchmark's per-family limit. Memory is bounded by the library
cap, by caps on the size of consistency matrices, and by the banded DP for
pathologically long inputs. Before writing, the alignment is validated
(same sequence set, residues in the original order and count, all rows equal
length); if validation ever failed the tool falls back to a padded but valid
alignment rather than emitting an invalid file.

## Workflow

Inputs, stages, outputs and the source file that implements each stage. The
only required input is one unaligned protein FASTA per family; the only output
is one aligned FASTA (`-` gaps, 60-character lines, original sequence names).

```
align/run.sh <in.fasta> <out.afa> <threads>
```

| # | stage | source file | output |
|---|-------|-------------|--------|
| 1 | FASTA parsing, alphabet encoding, retention of the original letters | `src/io.cpp` | `Seqs` |
| 2 | k-mer distances (4-mer, 7-letter reduced alphabet, histogram intersection) used for candidate selection and as the distance fallback | `src/dist.cpp` | dense distance matrix |
| 3 | pair HMM forward/backward (posterior pairing probabilities, expected-accuracy distances), pairwise residue-pair library | `src/post.cpp`, `src/lib.cpp` | `Library` + distances |
| 4 | cost model: decides all-pairs vs `k`-nearest-neighbour pairs and posterior vs argmax pairwise evidence from the estimated flop count and the time left | `src/main.cpp` | mode, `k` |
| 5 | UPGMA guide tree | `src/dist.cpp` | `left[]`, `right[]` node lists |
| 6 | progressive profile-profile alignment with consistency and position-specific gap penalties, merges parallelised per tree generation | `src/prog.cpp`, `src/dp.cpp` (DP kernel), `src/dpband.h` (banded variant) | alignment rows |
| 7 | refinement: subtree split moves + sequence-vs-profile moves, accepted only on objective improvement | `src/refine.cpp` | refined alignment |
| 8 | consistency passes: pinned profiles from the current alignment, re-derived library and distances, then 5-7 again, until the signal is reproduced at >=99.9% or the budget ends | `src/iter.cpp` | final alignment |
| 9 | validation (same sequence set, residue order and count, equal row lengths), trimming of all-gap columns, FASTA writing | `src/main.cpp`, `src/io.cpp` | `out.afa` |
| 10 | safety net (also creates the output directory if needed): if the compiled binary is missing or fails, `run.sh` runs the Python implementation `fallback.py` (k-mer UPGMA + progressive profile alignment, padded output for oversized inputs) | `run.sh`, `fallback.py` | `out.afa` |

Build: `align/build.sh` compiles the nine translation units in `src/` with
`g++ -O3 -std=c++17 -fopenmp -funroll-loops -march=x86-64-v2 -mtune=generic`
into `align/tessera` (a second attempt without `-march` is made if the
toolchain rejects it). No prebuilt binary is shipped. Threads come from the
third argument (`omp_set_num_threads`).

Exact commands used for the development measurements (from `work/`):

```sh
# build
sh align/build.sh

# align and self-score the supplied development collection
python3 devscore2.py ../dev/mini dev-output 8

# the same through the official scorer module, as in the task description
python3 - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("dev-output"), dev, None))
PY

# parameter sweeps / ablations (one --set string per configuration)
python3 sweep.py "" "rounds=0" "iterLib=1" "useCons=0,rounds=0,iterLib=1" \
                 "libmode=0,rounds=0,iterLib=1"
python3 search.py "go,ge,lam,kap,bw,ftemp,gopair,gepair,sharp,psm,iterLib,rounds,gmode" 300

# diagnostics used to steer the design
python3 libdiag.py ../dev/mini/BB11005         # library precision/recall
python3 fsacompare.py ../dev/mini/BB11007 dev-output/BB11007/out.afa
python3 errprof.py ../dev/mini/BB11007/ref.fasta dev-output/BB11007/out.afa
python3 riskobj.py ../dev/mini/BB11003 dev-output/BB11003/out.afa
TES_LIB=/tmp/lib.txt ./align/tessera <in> <out> 8   # dump the residue-pair library

# scale checks on families simulated from the development alignments
python3 simdev.py ../dev/mini sim34 34 8 31 qt
python3 simdev.py ../dev/mini sim142 142 6 41 qt
python3 simdev.py ../dev/mini sim-qt 400 4 21 qt
python3 simdev.py ../dev/mini sim1000 1000 3 51 qt
python3 bench.py sim1000 8            # per-family time, memory, TC, SP
```

## References

No external resource, paper, repository or dataset was consulted during this
development session (the scored build and run are offline and this session had
no research network access), and no alignment program or library was called,
linked, vendored or copied - every routine in `src/` was written for this tool.
The items below are the standard published ideas that the design follows,
recalled from background knowledge and cited so that a reader can locate the
origin of each component; none of their text or code was available here.

* Sokal R.R., Michener C.D. (1958), "A statistical method for evaluating
  systematic relationships", *University of Kansas Science Bulletin* 38:1409 -
  UPGMA, the clustering used for the guide tree.
* Altschul S.F., Gish W., Miller W., Myers E.W., Lipman D.J. (1990), "Basic
  local alignment search tool", *J. Mol. Biol.* 215:403, and Altschul S.F. et
  al. (1997), "Gapped BLAST and PSI-BLAST", *Nucleic Acids Res.* 25:3389 -
  local alignment, position-specific score matrices, profile pseudo-counts and
  position-specific gap costs.
* Henikoff S., Henikoff J.G. (1992), "Amino acid substitution matrices from
  protein blocks", *PNAS* 89:10915 - BLOSUM62 and its background frequencies,
  used as the substitution model; Henikoff J.G., Henikoff S. (1996),
  "Position-specific gap penalties and sufficient block sizes for protein
  profile comparisons", *J. Mol. Biol.* 262:245 - column-based sequence weights
  and per-column gap propensity (implemented here as `gp[c]`, selectable with
  `gmode=2`; the volume and page of this one were not verified offline).
* Durbin R., Eddy S.R., Krogh A., Mitchison G.J. (1998), *Biological Sequence
  Analysis: Probabilistic Models of Proteins and Nucleic Acids*, Cambridge
  University Press - pair hidden Markov models, the forward/backward algorithm
  and posterior decoding, which are the basis of the residue-pair weights in
  `src/post.cpp`.
* Notredame C., Higgins D.G., Heringa J. (2000), "T-Coffee: a novel method for
  fast and accurate multiple sequence alignment", *J. Mol. Biol.* 302:205 -
  the residue-pair library and consistency-based scoring.
* Do C.B. et al. (2005), "ProbCons: probabilistic-consistency based multiple
  sequence alignment" - posterior pairing
  probabilities from profile comparisons, weighted consistency, and iterative
  alignment from that evidence; this is the closest published method to the
  combination of sections 2, 4 and 5 above.
* Edgar R.C. (2004), "MUSCLE: multiple sequence alignment with high accuracy
  and high throughput", *Nucleic Acids Res.* 32:1792 - progressive alignment
  followed by iterative refinement using the current alignment as the target.
* Katoh K., Misawa K., Kuma K.-I., Miyata T. (2002), "MAFFT: a novel method for
  rapid multiple sequence alignment based on fast Fourier transform",
  *Nucleic Acids Res.* 30:3059, and Katoh K., Standley D.M. (2013), "MAFFT
  multiple sequence alignment software version 7", *Mol. Biol. Evol.* 30:772 -
  k-tuple distances for guide trees of large families and the
  consistency/iterative-refinement family of strategies (L-INS-i, G-INS-i,
  FFT-NS-2) that the two-regime design here imitates.
* Sievers F., Wilm A., Dineen D. et al. (2011), "Fast, scalable generation of
  multiple protein sequence alignments using Clustal Omega", *Mol. Syst. Biol.*
  7:539 - profile-profile scoring with size-dependent gap costs and guide trees
  from profile Hidden Markov model matches for very large sets.
* Deorowicz S. et al. (2016), "FAMSA: faster multiple sequence alignment of
  huge protein families", *Scientific Reports* 6 - windowed profile distances
  for guide trees at thousands of sequences.
* Lassmann T., Sonnhammer E.L.L. (2005), "Kalign - a fast and accurate sequence
  alignment program", *BMC Bioinformatics* - k-tuple distance guide trees.
* Thompson J.D., Plewniak F., Thierry A., Poch O. (1997), "BAliBASE: a database
  of structure-based protein multiple alignments", *Nucleic Acids Res.* 25:246
  (and later releases) - the type of reference alignment, with core and
  insert columns, that the development set supplied with this task follows.
* The evaluation itself follows the semantics documented in the supplied
  `score.py` (a port of the FastQ routine of R.C. Edgar's `qscore`): TC counts
  reference core columns reproduced exactly, SP counts reference core residue
  pairs placed in a common column.

Citations are given by author(s), year and title as recalled; volumes and pages
are included only where I was sure of them, and none of these works was
available in this session, so a reader should treat the bibliographic details
as pointers rather than as verified references.

### Variants that were measured and rejected

Recorded because they were tried in good faith and did not survive measurement
on the development set (TC / SP, 8 families, everything else at the shipped
defaults):

| variant | TC | SP | verdict |
|---|---|---|---|
| shipped defaults | 0.5427 | 0.7377 | - |
| exact consistency-projection move (`projMoves=1`) | 0.5098 | 0.7157 | off by default |
| same with an occupancy penalty (`projMoves=1,pmu=0.02`) | 0.5315 | 0.7216 | off |
| sharper acceptance objective (`objexp=2`, pair weight squared) | 0.5169 | 0.7203 | rejected |
| library restricted to locally dominant pairs (`dom=0.5`) | 0.4732 | 0.6971 | rejected (raises library precision 0.09 -> 0.14 yet lowers TC: the diffuse posterior mass acts as a soft vote) |
| ensemble of two pairwise models averaged (`ens=0.7,ensT=1.3`) | 0.4499 | 0.6686 | rejected |
| alternative scoring settings per sequence move (`altScore=3`) | 0.5337 | 0.7332 | rejected |
| profile pseudo-counts (`pc=1`) | 0.2810 | 0.4759 | rejected |
| consistency-support (triplet) guide tree (`tree=1`) | 0.2927 | 0.5262 | rejected |
| k-mer guide tree instead of posterior distances (`tree=2`) | 0.3347 | 0.5455 | rejected (only used when the family is too large for all pairs) |
| subtree-split moves up to 1200 sequences | +0.008 TC on simulated 400-sequence families, 3x wall time | - | kept at 300 |

## Development results

All numbers below are from the supplied development set `../dev/mini`
(8 protein families, 4-14 sequences, 832 scored reference core columns), using
the official scorer `../score.py::score_run` at 8 threads on an Intel Xeon Gold
6330 (Ice Lake) session limited to 8 cores. Mean TC / mean SP over the 8
families:

All rows are the same binary, run over the 8 development families at 8 threads
on an otherwise idle machine; `wall` is the total for the 8 families.

| configuration | TC | SP | wall (8 families) |
|---|---|---|---|
| **TesseraMSA, shipped defaults** | **0.5427** | **0.7377** | 2.90 s |
| progressive only (no refinement, no consistency passes) | 0.5293 | 0.7071 | 0.30 s |
| refinement, but no consistency passes | 0.5462 | 0.7295 | 0.69 s |
| consistency passes, but no refinement | 0.4927 | 0.6876 | 0.96 s |
| consistency scoring off (profile BLOSUM only), no refinement/passes | 0.3772 | 0.6131 | 0.24 s |
| argmax pairwise library instead of pair HMM posteriors, no refinement/passes | 0.2955 | 0.4861 | 0.18 s |

Per family with the shipped defaults:

| family | sequences | scored core columns | TC | SP |
|---|---|---|---|---|
| BB11001 | 4 | 57 | 1.000 | 1.000 |
| BB11002 | 8 | 17 | 0.000 | 0.536 |
| BB11003 | 4 | 247 | 0.615 | 0.757 |
| BB11004 | 4 | 184 | 0.592 | 0.696 |
| BB11005 | 14 | 88 | 0.295 | 0.648 |
| BB11006 | 8 | 48 | 0.583 | 0.724 |
| BB11007 | 9 | 142 | 0.704 | 0.857 |
| BB11008 | 4 | 49 | 0.551 | 0.684 |

BB11002 is a known hard failure: six of the eight globins are aligned
identically to the reference but the two orphans (`1ihv_A`, `1ov3_A`) sit in
another register, and this TC definition scores a column all-or-nothing, so all
17 core columns fail. Diagnostics (`fsacompare.py`) show that our own
consistency objective prefers that wrong placement (score 518.7 for our
alignment vs 394.0 for the reference), i.e. the pairwise evidence, not the
search, is at fault there - the residue-pair library puts about a third of its
mass on pairs that the reference does not align.

Quality of the residue-pair library (weighted precision = share of the posterior
mass that the reference really aligns; `libdiag.py`):

| family | library pairs | weighted precision | recall of reference core-pair mass |
|---|---|---|---|
| BB11001 | 449 | 0.748 | 0.656 |
| BB11002 | 7119 | 0.161 | 0.327 |
| BB11005 | ~200k | 0.090 | 0.222 |
| BB11007 | 79562 | 0.223 | 0.454 |

Scaling and robustness checks. Because the hidden collections are not
available, families of the sizes described in the task were *simulated from the
development alignments* with `simdev.py` (substitutions, column deletions,
insert segments and terminal extensions; a column is core if at least 60 % of
the sequences keep a residue in it). These are synthetic data, so the absolute
TC/SP values are not comparable with the real benchmark - they are reported only
as evidence that the pipeline behaves sanibly and in time at these sizes:

| simulated collection | families | sequences | mean s/family (8 threads) | max s | peak RSS | TC | SP |
|---|---|---|---|---|---|---|---|
| sim34 | 8 | 34 | 2.1 | 5.5 | 0.11 GB | 0.205 | 0.593 |
| sim142 | 6 | 142 | 28.1 | 64.3 | 1.04 GB | 0.244 | 0.525 |
| sim-qt | 4 | 400 | 37.4 | 94.0 | 1.80 GB | 0.140 | 0.576 |
| sim1000 | 3 | 1000 | 49.4 | 116.3 | 2.94 GB | 0.306 | 0.701 |

The build itself (`sh align/build.sh`, 7 translation units, -O3) takes about
20 s with 8 cores.

Peak resident memory measured with `/usr/bin/time -M`: 0.05 GB over the
development families, 2.9 GB for the 1000-sequence simulated families
(internally capped; the development session had 224 GB, the scored run has
64 GB). The internal wall-clock budget is 150 s for families up to 40
sequences, 300 s for medium families and 220 s for 500+ sequences, i.e. at most
a quarter of the 10 min per-family limit; every stage degrades gracefully when
the deadline arrives (fewer neighbour pairs, fewer consistency passes, fewer
refinement rounds) and always writes a complete alignment.

Edge cases verified to produce valid output (checked with `check.py`, which
re-implements the scorer's integrity rules): single sequence, two identical
sequences, sequences of length 1, a 4000-residue sequence against 50- and
3904-residue sequences, names containing spaces/commas (truncated at the first
space or comma as the scorer does), input with `-`/`.` gap characters, and
input containing `B`, `Z`, `U`, `X`, `*` and digits (echoed back unchanged).
Correctness of the rarely used banded code path was verified by forcing it on a
development family (`--set cellcap=300000`): output stayed valid and, for bands
wide enough to cover the true path, identical to the unbanded result
(`BB11003` tc/sp 0.615/0.758 both ways). Runs are deterministic at a fixed
thread count (three identical 8-thread runs of BB11005 gave the same MD5).
Results are not bit-identical across different thread counts, because the
deadline-bounded library pass completes a slightly different set of pairs.

Comparisons against MAFFT, MUSCLE, Clustal Omega, FAMSA and Kalign were **not
measured** in this session: none of them is installed, nothing could be
downloaded (the build and scored environments are offline and the development
network is API-only), and the rules forbid invoking them. The statements about
their behaviour in this report are design motivation, not measurements.

## Limits

* Protein sequences only (`sequence_type: protein`, `device: cpu` in
  `tool.json`). DNA/RNA input is silently mapped to the `X` alphabet and must
  not be expected to align sensibly; no nucleotide mode is declared.
* No GPU code exists: this run class provides no GPU, so nothing was
  implemented or measured for one.
* Accuracy on the hardest development family (BB11002, two orphans) is 0 TC
  because the pairwise posterior evidence is wrong there; consistency methods
  inherit that failure mode. Expected-accuracy-based distances plus the pinned
  profile passes reduce it but do not remove it.
* Very divergent single sequences in a large family can be pushed into their own
  columns; the strict all-or-nothing TC definition makes such a sequence cost
  every core column it belongs to.
* The tool is time-budgeted. Below a few tens of seconds of budget the library
  degenerates to a small nearest-neighbour set, so TC drops; the internal budget
  is deliberately far below the benchmark limits, which trades wall time for a
  safety margin on slower evaluation hardware.
* Peak memory grows with the number of sequences in all-pairs mode; above 260
  sequences the library is restricted to nearest neighbours, and huge merges fall
  back to a banded DP, so pathological inputs (very long sequences in large
  families) are aligned approximately rather than exactly.
* Quality was tuned on 8 real development families, so parameter choices carry
  some over-fitting risk; the simulated collections were used only as a
  sanity/timing check, not for tuning.
* The Python `fallback.py` path is far less accurate (no consistency, no
  posterior model) and switches to a padded alignment for inputs larger than
  60 sequences; it exists only so that `run.sh` still produces a valid file if
  the C++ binary cannot be built or run.
