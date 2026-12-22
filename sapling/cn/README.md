# Sapling-CN: notes for continuing the prototype

Sapling-CN infers a clone tree from bulk read counts of several samples together with copy-number calls.
It grows the tree one clone at a time, as Sapling does, and scores every candidate tree with fastppm-CN.
This note explains how to build and run it, what the code does, what we have seen so far, and what to do next.

## Setup

Sapling-CN needs fastppm-CN, the `cn-beta-binomial` branch of `elkebir-group/fastppm` (PR #6 into `copy-number`), with the warm-start options `initial_usages`, `initial_state` and `return_state` of `CopyNumberADMM::Options` and `Instance::row_snvs`.
Its scoring core is a C++ extension built against the fastppm-CN sources.

```bash
git clone -b cn-beta-binomial git@github.com:elkebir-group/fastppm.git fastppm-cn
cmake -S cpp -B build -DFASTPPM_CN_DIR=<fastppm-cn> -DPython_EXECUTABLE=<python>
cmake --build build -j8
```

This writes `sapling/cn/_core.cpython-<version>-<platform>.so`.
The build sets `SPDLOG_USE_STD_FORMAT`, since recent Apple clang fails to compile the copy of fmt bundled with spdlog.
`grow.py` also imports the Python module of fastppm-CN, for the reference scoring in Python.
Build it in the fastppm-cn checkout as below and put `build-std/src` on `PYTHONPATH`, with the same Python version.

```bash
cd fastppm-cn && mkdir build-std && cd build-std
cmake .. -DCMAKE_BUILD_TYPE=Release -DSPDLOG_USE_STD_FORMAT=ON
make -j8 fastppm
```

`pip install` builds neither of the two; the core is found where the build writes it, so run Sapling-CN from a checkout (or `pip install -e .`).
Without one of them `sapling.cn.grow` stops with an ImportError that says which is missing; the core and `fastppm` must be built for the Python that runs them.

Python needs numpy and scipy, and graphviz (`dot`) draws the trees.

## Input

An instance is a directory with three files, as written by `generatebulk` of clonesim (branch `bounded-sampling`).

| file | columns |
|---|---|
| `snvs.tsv` | snv, sample, segment, variant reads, total reads |
| `cn.tsv` | segment, sample, x, y, fraction of cells in state (x, y) |
| `clusters.tsv` | snv, cluster |
| `noise.json` (optional) | `error_rate`: the read-error rate ν of the SNV reads, measured beforehand (for HG008, `scripts/hg008_noise.py` from the heterozygous germline SNPs) |

A cluster is the set of SNVs introduced on one edge of the true tree.
For evaluation, the directory also holds the clonesim output (`tree.tsv`, `node.tsv`, `proportions.tsv`).
The test instances were made with

```bash
simulate -r -S <cnatrees> -purity .99 -minProp 0.01/l -threshold 0.2/max(k,l) -kk 2 -f -s <seed> -l {10,20} -k {20,40} -n {2000,4000} -m 3
generatebulk -in_dir <dir> -depth 100 -s <seed>
```

## Running

From the root of this repository:

```bash
PYTHONPATH=<fastppm-cn>/build-std/src:. python -m sapling.cn.grow <instance> --clones true --beam 10 --json out.json
python -m sapling.cn.viz truth <instance> out/truth
python -m sapling.cn.viz run <instance> out.json out/found
```

| option of `grow` | meaning |
|---|---|
| `--clones k` | number of clones, the normal clone included; `true` takes the count of the true tree |
| `--beam` | beam width (default 10) |
| `--workers` | threads of the scoring core (default 8) |
| `--screen` | the best `screen` × beam candidates of a step are scored fully (default 3) |
| `--kappa`, `--eps` | penalty scale and duality-gap tolerance of fastppm-CN (default: kappa computed from each instance, and a gap of 1) |
| `--prior` | `transition` (default without `--budget`): multiplicities by MAP with the prior on mutated copy numbers, and −log P of the copy-number changes and doublings of the tree under a transition matrix whose parameters are re-estimated at every growth step (`transition.py`; no budget); `copy` (default with `--budget`): the prior on mutated copy numbers alone, under which copy-number events cost nothing unless a budget limits them; `none`: best fit alone |
| `--polish-reuse` | `on` (default): polishing keeps the screened loss of every move across sweeps and re-screens only part of them (see Search); `off`: every sweep screens every move (the earlier behavior) |
| `--reuse-scope` | with reuse: re-screen the moves that involve a clone the last move changed (`direct`, default) or also any ancestor of one (`ancestors`) |
| `--reuse-top` | with reuse: also re-screen the best `reuse-top` × screen × 5 of the other moves by their kept loss (default 3) |
| `--polish-merge` | `on` (default): a polish in growth stops when it reaches a tree that an earlier polish of the same step went through (it would end on a tree the beam already has); `off` |
| `--polish-growth` | polishing inside growth: `all` (default, every kept tree at every step), `best` (the best kept tree only; the others stay unpolished, ranked by their full scores), `every:m` (all kept trees every m steps and at the last step), `none` |
| `--beam-refill` | `off` (default); `polished` or `unpolished`: when a step's beam has fewer than `--beam` distinct trees after polishing, refill it from the step's next extensions (by full score, then screen rank), polished (at most screen × beam tried) or unpolished |
| `--final-polish` | `best` (default): polish the best tree at the end; `beam`: polish every tree of the final beam and keep the best |
| `--move-filter` | frequency filter on polishing moves (`filter.py`): `off` (default), `shadow` (computed and recorded, every move screened), `on` |
| `--merge-rows` | `on` (default): after every choice of multiplicities, the SNVs of one segment with the same multiplicities are one row of fastppm-CN with their reads summed (the same loss as a function of the frequencies, since fastppm-CN leaves out the binomial coefficients) (default); `off`: one row per SNV |
| `--screen-iterations` | iterations of fastppm-CN per sample in a screen (default 10) |
| `--warm-state` | `on` (default): every solve of a tree after its first starts from the full ADMM state of the previous one (frequencies, multipliers, y-update starts; rows matched by segment and multiplicities), and the full score of a screened candidate starts from its screen's state, not only its usages; `off` |
| `--kappa-reuse` | `on` (default): screens take the penalty factor kappa of every sample from the tree they come from (its last full score) instead of predicting it; full scores always predict it; `off` |
| `--read-error` | read-error rate ν of the SNV row loss: a number in [0, 1/2), or `auto` (default): `error_rate` of the instance's `noise.json` if present, else 0 (the binomial loss). With ν > 0 a read shows the variant with probability ν + (1 − 2ν) VAF and −log is continued below ν by its tangent (fastppm-CN's `Instance::error_rate`), so every SNV row has a finite loss, also at VAF 1 with reference reads; the multiplicity choice uses the same loss. Losses under different ν are not comparable |
| `--vaf-cap` | `on` (default): with ν > 0, the variant-read term of the SNV row loss is held at its value at VAF 1 above it (fastppm-CN's `Instance::vaf_cap`), in the multiplicity choice and in the solves; `off`: it keeps falling. The VAF's denominator is the measured mean copy number, so a tree that gives a segment more copies than measured has VAFs above 1, and without the cap every doubling of an SNV's mutated copies gains log 2 per variant read on SNVs without reference reads: doublings are then placed above samples that are not doubled. No effect with ν = 0 |
| `--batch-accept` | `on`: after a polishing sweep's move, its other fully scored moves below the lower bound of the tree the sweep started from are applied too, in order of loss, if they involve other clones and events, each confirmed by a full score below the current lower bound; `off` (default) |
| `--doubling` | `on` (default): growth may add a clone whose edge carries only a new whole-genome doubling, and polishing moves, adds and drops doublings like copy-number events (see Model); `off`: no doubling is added |
| `--move-repair` | `on` (default): a clone move, or a dropped doubling, that leaves copy-number events without effect (the event sets the state its clone has anyway) loses those events; `off`: such a move is left out. A move is left out in both cases if a clone would be left without events, a lost allele would come back, or two doublings would lie on one path |
| `--doubling-search` | with `--doubling on`: `polish` (default): when a sweep of every move finds none, polishing tries a doubling step (see Search); `off`: doublings move only like single events |
| `--doubling-top`, `--doubling-except` | doubling step: how many candidates get the fixed-usage steps, by predicted loss (default 3), and how many more that take one subtree out of a doubling (default 3) |
| `--doubling-lookahead`, `--doubling-lookahead-kind` | doubling step in the final polish: how many candidates are polished before they are judged (default 2), and how many more of each compound kind (default 1) |
| `--trunk` | start tree: `majority` (default): the tumor clone carries every cluster and, for every segment, a copy-number event to its majority state, the state most samples call dominant (one vote per sample, its state of largest μ), unless that is (1,1) (ties: the lower state by a+b, then a); `normal`: the tumor clone carries every cluster and no copy-number event (the earlier start) |
| `--growth-events` | `prescreen` (default): every extension whose new clone carries an SNV cluster or a doubling (moved or new), and of those whose new clone carries a lone copy-number event (s, B) the best `--prescreen-keep` per beam tree by their gain in the segment loss L_s at fixed usages (no other segment's loss changes at those usages); `all`: every extension (the earlier growth); `clusters`: clusters and doublings only |
| `--prescreen-keep` | copy-number extensions per beam tree passed to the screen by `--growth-events prescreen` (default 250; < 0: all, with their pre-screen ranks recorded) |
| `--prescreen-usage` | `grid` (default): the pre-screen gain is the best over the new clone's share (0, 1/4, 1/2, 3/4, 1) of its parent's usage, and the screen starts there; `expand`: at the usages the extension starts from (a leaf half of its parent's usage, a clone splitting an edge 0) |
| `--prescreen-clusters` | with `--growth-events prescreen`: `on`: of the extensions whose new clone carries a moved SNV cluster c, only the best `--prescreen-cluster-keep` (default 50) per beam tree by their gain in the cluster loss L_c at fixed usages (only L_c changes there; usages as `--prescreen-usage`) are screened; `off` (default) |
| `--option-cache` | `on` (default): the core caches the multiplicity option tables of the groups (cluster, segment) by the states, doubling flags and shape of the subtree of the cluster's clone and the state of its parent (the same losses bit for bit); `off` |
| `--segment-step` | `on` (default): copy-number events are placed per segment at fixed usages: for every segment s independently (C++ core, parallel over segments), the best move of an event of s (move to another clone, drop, change of state, add a called state) is applied while the segment loss L_s at u falls (the loss at u is the sum of L_s); the changes of all segments are applied together and the tree is scored fully, kept if its loss falls (else segment by segment in order of gain); passes repeat until none changes the tree. Polishing alternates this step to convergence with one sweep of the structural moves (clone moves; moves of clusters and doublings), without single copy-number event moves; kept trees of a growth step that are not polished get the segment step alone. `off`: copy-number events move one at a time in polishing |
| `--cluster-step` | `on` (default): SNV clusters are placed at fixed usages: every cluster c to its best other clone by the loss L_c of its SNVs at u (rows and prior; C++ core, parallel over clusters), if its clone keeps another event; the moves of all clusters are applied together and the tree is scored fully, kept if its loss falls (else cluster by cluster in order of gain). Polishing alternates the segment and cluster steps to convergence before each sweep of structural moves; `off` |
| `--cluster-sweep` | with `--cluster-step on`: single-cluster moves stay in the polishing sweeps (`on`, default) or leave them (`off`) |
| `--json` | output: the tree (with `doubling`, the clones whose edge is a doubling), its usages and multiplicities, the best tree of every step (`history`), and timings and counts (`stats`, with `trunk` and `doubling`) |

The run prints the loss of the true tree (with the true multiplicities) and of the inferred tree, and the agreement between them.
Agreement is the fraction of ordered pairs of events whose ancestor relation is the same in both trees, over all pairs and split into cluster pairs (`cc`), copy-number pairs (`ss`) and mixed pairs (`cs`).

In a drawing, green events have the same ancestor events as in the true tree.
Each copy-number line on an edge with clusters reads `s9: (1,1) [C6 12] →[C6 5] (2,2) [C6 3]`.
The brackets count the SNVs of each cluster of the edge on that segment that arose before the change, that cannot be classified, and that arose after it.
Counts of 0 are left out.

`run.py`, `place.py` and `fixtopo.py` are earlier experiments: one sample with reads drawn from the clonesim proportions, and placement of events on a fixed topology.

### Scripts for HG008

The scripts in `scripts/` prepare and check the HG008 instances; `--help` lists the arguments of each.
Instances and work directories are required arguments.
The two input directories are arguments with an environment variable as their default, and it is an error to give neither:

| argument | default | directory | used by |
|---|---|---|---|
| `--decifer2` | `$DECIFER2_DIR` | checkout of decifer2 with its `data/HG008` | `hg008_instance.py`, `hg008_noise.py`, `hg008_copy_numbers.py` |
| `--hg008` | `$HG008_DIR` | HG008 data directory (read files, `ref/`, `ascat/bins/`) | `hg008_artifact_reads.py`, `hg008_copy_numbers.py` |

`hg008_decifer_run.py`, `hg008_decifer_elbow.py`, `hg008_pattern_clusters.py` and `hg008_recluster_validate.py` were run in a conda environment with DeCiFer; `hg008_artifact_reads.py` needs pysam.

## Model

The tree has the normal clone as its root, in state (1,1) on every segment.
Every other edge carries SNV clusters (any number), copy-number events or a whole-genome doubling, and at least one event.
A copy-number event (s, B) sets segment s to state B, with at most one event per segment on an edge.
The state of a clone on s is set by the nearest event on s at or above it.
A doubling on the edge into w sets every segment from (a, b) at the parent to (2a, 2b) at w (decifer2's `docs/methods/whole-genome-doubling.md`).
At most one doubling lies on any path from the root (doublings on different branches are independent), and a doubling edge carries no copy-number event (it may carry clusters).
Each copy-number event (s, B) is placed on one edge only (no homoplasy) within each region: above every doubling, and below each doubling.
So the same (s, B) may be placed once above the doublings and once below each, e.g. (1,1) → (1,0) on the trunk and (2,0) → (1,0) below a doubling.
States reached by a doubling are not acquisitions, and an allele with zero copies cannot come back (2 · 0 = 0).
In the code a node carries the doubling's id (`Tree.dbl`), a doubling is the event `("d", id)`, and a copy-number event below doubling d is `("s", s, B, d)` (above every doubling `("s", s, B)` as before), so move descriptors name clones by their events also with doublings; `Tree.key` leaves out doubling ids and region tags.
The number and placement of doublings are inferred, not preset.
A copy-number event may be missing from a tree, and its call then counts as unexplained.

Each SNV is gained once, on the edge of its cluster, on one copy of one allele.
If that edge also changes the segment, the SNV may arise before or after the change.
Below it, an amplification of the mutated allele adds between 0 and all of the new copies, and a deletion keeps any feasible number of mutated copies.
Across a doubling every count doubles exactly (k → 2k with probability 1; an SNV is never lost there).
An SNV of a cluster on a doubling edge has the two SNV birth positions of an edge with a change: before the doubling (in the parent's state, m(w, i) = 2) and after it (m(w, i) = 1), weighted by ω like any other change; a segment in state (0,0) at the parent has no change.
`tree.snv_option_kinds` lists the resulting multiplicity vectors, each marked as coming from an SNV before or after the change.

## Scoring a tree

The loss sums over the samples the binomial negative log-likelihood of all SNVs (with `--read-error` ν > 0, fastppm-CN's read-error loss of every SNV row) plus w_{p,s} times the squared error of the state fractions of every segment.
The squared error runs over the called states and every state the tree gives the segment (μ = 0 for a state the caller did not report, such as one reached by a doubling): fastppm-CN has a row for every state of the tree, and a called state that no clone has adds w_{p,s} μ².
w_{p,s} is the total read depth of the SNVs on segment s in sample p.
The denominator of each VAF is the mean copy number from the calls, as in fastppm-CN.

Given the usages, every SNV takes the allowed multiplicities that fit its reads in all samples best.
With `--prior transition` (the default) or `copy` "best" is the MAP: the binomial negative log-likelihood minus the log prior of the multiplicity vector.
The prior is that of decifer2's `docs/methods/prior-on-mutated-copy-numbers.md`: the hit allele with probability its copies over all copies, then a hypergeometric draw at every loss below and a Pólya urn at every gain.
An SNV on an edge that changes its segment has two SNV birth positions, before the change (born in the parent's state, the change acts on it) and after it (m = 1 at the clone), and the prior of a vector is `ω_before P(vector | before) + ω_after P(vector | after)` (`tree.snv_option_table`), divided by `ω_before (1 − P(lost | before)) + ω_after`: an observed SNV is present, and an SNV born before the change can lose every mutated copy at the clone (`tree.p_lost`).
The SNV birth weights ω of every (cluster, segment) with a change on its edge start uniform and, after every choice of multiplicities, take a step that lowers `−Σ_i log prior(M_i) − α Σ log ω` (α = 1) given the choice: minorize-maximize iterations on ω_before, with the responsibilities of the two positions and a tangent of the log normalizer (`grow.omega_step`).
The loss then adds `−Σ_i log prior(M_i) − α Σ log ω`.
Given the multiplicities, fastppm-CN solves for the usages of each sample, warm-started from the current usages.
Scoring alternates the two, at most 3 rounds.
This is coordinate descent, so the result is a local optimum.

`grow.score` does this in Python, and the C++ core (`cpp/core.cpp`) does the same for a batch of trees on several threads.
The two agree to the last digit, and the search uses the core.

## Search

1. Start from the normal clone and one tumor clone that carries every SNV cluster (`--trunk normal`) and, with `--trunk majority` (default), for every segment a copy-number event to its majority state (one vote per sample for its dominant state) unless (1,1).
   Growth and polishing may move or drop these events like any other (a drop needs another event on the same edge, as for every drop).
2. To go from k to k+1 clones, add one clone as a new leaf or by splitting an edge, and give it one event.
   The event is moved from another edge, or it is a copy-number event not yet in the tree (in a region where it is not), or a new doubling (`--doubling on`), when the tree stays valid.
   All candidates are screened with one round of alternation and at most `--screen-iterations` (10) iterations of fastppm-CN per sample.
   The best `screen` × beam are scored fully, and the best `--beam` are kept.
3. Each kept tree is polished (`--polish-growth all`; or only the best kept tree, all of them every m steps, or none).
   A polishing step tries every move that keeps the number of clones, and applies the best one.
   The moves reattach a clone with its subtree, move everything on a clone's edge to a new clone, swap everything on two edges, and move a single event (a doubling counts as one event: it is moved, added on an edge or dropped like a copy-number event).
   A move is accepted only when its loss is below the lower bound of the current tree, so it lowers the minimum for the chosen multiplicities.
   Each sweep screens the moves and scores the best screen × 5 of the screened ones fully.
   With `--polish-reuse on`, every move has a descriptor that names clones by their events (`moves.py`), so it survives the renumbering of clones.
   The first sweep screens every move and keeps each move's screened loss minus the loss of the current tree.
   After a move is applied, the next sweep screens the moves not seen before, the moves that involve a clone the applied move changed (a new set of events, or a new parent, children or states; with `--reuse-scope ancestors` also the ancestors of those clones), and the best `reuse-top` × screen × 5 of the others by their kept difference.
   A sweep of part of the moves that finds nothing is followed by a sweep of every move, so polishing still stops only at a local optimum for all moves.
   Within one polish a tree scored before with the same settings comes from a cache, and the final polish is skipped when it would repeat the last sweep of the best tree's polish in growth.
   With `--polish-merge on`, a polish in growth stops as soon as it reaches a tree that an earlier polish of the same step went through.
   With `--move-filter on`, moves whose tree contradicts the cellular prevalences of the clusters estimated from the reads (Bonferroni confidence limits, `filter.py`) are not screened, when the current tree itself passes the checks.
   When a sweep of every move finds none, a doubling step (`--doubling-search polish`; in growth for the best kept tree only) changes the doublings of the tree: a new doubling on a clone, or one moved, dropped or pushed down to every child of its clone; doublings on the children of a clone in place of its copy-number events that set a segment to twice its parent's state; or one subtree taken out of the doubling above it.
   A doubling changes the state every copy-number event below it starts from, so the loss of the changed tree as it is says little.
   Every candidate is scored fully, and its loss after the segment step is predicted from one pass at its usages; the segment and cluster steps are then run for the best few, and the best result is taken if it is below the lower bound of the current tree.
   In the final polish the best few are also polished first, since a doubling may pay off only once the clones below it have moved.
   How many candidates are followed up limits the running time and is not derived from the model, so a step that finds nothing does not show that no change of the doublings lowers the loss.
   The final polish is not skipped when it would include a doubling step.
   On l10s45 (beam 5) reuse with the direct scope cuts the time by 13–14% and merging by 20–25%, both at the same final loss; together by about 30%.
   In shadow mode the filter drops 22–25% of the moves and none that the search accepted, but some it would have scored fully, so it stays off.
4. Stop at the requested number of clones, and polish the best tree once more, to convergence (`--final-polish beam`: every tree of the final beam).

## Results

All instances have 3 samples at depth 100, and every run uses `--clones true`.
The loss of the true tree is given with refitted multiplicities, scored exactly as the search scores trees.

| instance | clones | beam | loss found − loss of true tree | agreement (all pairs) | time |
|---|---|---|---|---|---|
| l10s41 | 14 | 5 | −0.6 | 0.995 | 92 s |
| l10s45 | 16 | 10 | −11.5 | 0.932 | 160 s |

On both instances the inferred tree fits at least as well as the true tree, so the remaining differences come from the model and the data, not from the search.
On l10s45 the differences are the order of two-step changes ((1,1) to (1,2) to (2,2) inferred as (1,1) to (2,2) to (1,2)), a leaf cluster placed at the bottom of another chain, and a subtree attached one level off.
The gain of the inferred tree comes entirely from SNVs with several allowed multiplicities.
Misplacing C1 below C4 and C5 gives their SNVs on s19 an extra option, which they use to fit noise.

An l20 tree (28 clones) takes about 8 minutes at beam 5 with the earlier absorb step instead of polishing.

## Known problems

- Without the prior (`--prior none`), each SNV picks its own best multiplicities, and trees that give SNVs more options gain from it.
  With the prior, each SNV still picks one vector (MAP), not a sum over them.
  The prior is not renormalized when the cap truncates the options.
- The number of clones is given.
  The loss keeps falling as clones are added, so it cannot choose it.
  The marginal likelihood with the usages integrated out (Laplace approximation with a correction for usages at 0) peaks at 14 clones on l10s45, against 16 in the true tree.
- The copy-number term is a weighted squared error, not a likelihood, and its weight sets how much an extra clone is penalized in the marginal likelihood.
- A copy-number event may set an allele to at most 30 copies: the prior on mutated copy numbers is computed with exact 128-bit products, which larger numbers overflow (the gains of the transition matrix stop at 30 copies too).
  A tree with an event to more copies, on the edge of an SNV cluster with SNVs on the segment or below it, has infinite loss, like an invalid tree, with every `--prior` (`none` included: the multiplicities come from the same tables); the other trees of the batch are scored as usual.
  With `--prior none` and `copy` such an event has a finite loss where no SNV passes it (above or beside every cluster with SNVs on the segment); with `transition` a gain above 30 copies has infinite loss anywhere.
  A doubling may lead above 30 copies (every mutated copy number doubles exactly), and an event below it may lower them, but not to a number still above 30.
  An event that starts from more than 200 copies is beyond the limit too.
  If the start tree has such an event (`--trunk majority` with a majority state above 30 copies), the search stops at once and names the segment and the state.
- The multiplicity options are capped at 256 per cluster and segment, which could matter in deep subtrees.
- SNV clusters come from the simulation.
  Placing single SNVs on the true tree puts only 55–93% on their true edge, so inferring clusters needs to pool SNVs.

## Next steps

1. Read how clonesim generates multiplicities, and define the prior over multiplicities from it.
2. Score the trees of a run (the true tree and the best tree of every step) with the marginal likelihood on all l10 instances, before changing the search.
3. Reduce the candidates per growth step for the l20 trees, for example by adding new clones only as leaves and letting polishing move them.
