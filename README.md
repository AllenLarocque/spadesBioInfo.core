# spadesBioInfo.core

Shared foundation for the spades_bioinformatics workbench: the phyloseq input
contract validator, the tidy **result contract** (coefficients + glance) and its
validator, the `designSpec` study-design type, and `saveResult()` — the single
helper every analysis module uses to write model objects, tidy tables, and plots
into one consistent layout.

Deliberately small and stable: contracts and thin helpers only, nothing analytical.
A module may override a core standard when the science requires it; the override
must be explicit and documented in that module.

## Install

Published as a public GitHub package and consumed from `main` with a version floor. In the
project's `setupProject(packages=)` and in each consuming module's `reqdPkgs`:

    "AllenLarocque/spadesBioInfo.core@main (>= <version>)"

`Require` installs it from GitHub. To release a change: bump `Version:` in `DESCRIPTION`, run
`scripts/publish-standalone.sh spadesBioInfo.core AllenLarocque/spadesBioInfo.core`, which opens
a `release/v<version>` PR on the standalone repo (since 2026-10-12, PR #76; it no longer pushes to
`main`), merge that PR, and raise the floors repo-wide. NAMESPACE is hand-maintained: add an
`export()` line for every new exported function. See `docs/ARCHITECTURE.md`.

<!-- cost-scaling:start -->
## Cost & Scaling

### Steps

| Step | Backend | Memory | Time | Why | Setting | Source | Confidence |
|---|---|---|---|---|---|---|---|
| `core/buildPdistBig` | all | - | grows with taxa² | Builds the full taxa x taxa phylogenetic distance as a file-backed bigmemory matrix, so disk is 8 x taxa^2 bytes (code); time grows with taxa^2 because every pair is summed over its two root paths (derived). It slows sharply when the file is larger than free memory or sits on a network file system. Measured on the 16S probe (2026-08-11, 48-sample tree, two points, 14,832 and 44,497 tips): time O(n^2.23), memory O(n^2.00); at 44,497 tips the build took 47.7 min with a 15.85 GB matrix and a 48.9 GB process peak (measured; that probe used decimal GB). Scope is the distance build of the 8 matrix-bound metrics (mpd, mntd and their ses and abundance-weighted forms); Faith's PD (faith_pd, ses_faith_pd) needs the tree only, O(n) memory (code). | put cachePath on local disk (the distance work dir lives under it) | iCAMP 1.9.1.9001 (AllenLarocque/iCAMP@b27bb7b) pdist.big(): big.matrix(nrow = tip.num, ncol = tip.num, type = "double") line 189, pairwise fill line 208 of deparse(iCAMP::pdist.big); called from spadesBioInfo.core 0.1.51 R/subset-phylo-dist.R:46-47; probe: modules/calcPhyloDiversity/README.md history (section removed in favour of this note), docs/superpowers/results/2026-08-12-phylo-metric-scaling-and-package-options.md | derived |
| `core/streamDistance` | counts | grows with taxa × samples | grows with taxa × samples² × rarefyReps | One pass over the rarefaction draws gives Bray, Jaccard and Hellinger together. One draw is in memory at a time, beside the integer source table of 4 x taxa x samples bytes (code). Bray is most of the time: vegan compares every pair of samples over every taxon present in the draw, so taxa means those present (derived). Jaccard and Hellinger are sparse cross-products and add almost nothing. Measured for one draw: ITS 0.6 s to draw and 0.8 s for Bray; 16S (293 samples, 7,562 reads) 3.1 s and 18.6 s, with Jaccard and Hellinger 0.07 s each. That predicts about 40 min for 100 draws on 16S and 3 min on ITS (derived). | reps | spadesBioInfo.core R/stream-distance.R .drawDistances(); vegan 2.7-6 vegdist(); measured: docs/superpowers/results/2026-12-14-normalisation-draw-noise.md section 4 | derived |
| `core/streamDistance` | unifrac | grows with taxa × samples | grows with taxa × samples² × rarefyReps | A pass of its own over the same draws. Each draw marks which branches each sample holds, in one walk over the tree into a matrix of samples x nodes, and one sparse cross-product gives every pair; phyloseq::UniFrac() loops over the pairs, and is wrong where a node has more than two children. Measured for one distance on the real 16S tree (293 samples x 110,179 taxa): 2.8 s and about 2 GB above the session's start, or about 64 bytes per taxon x sample. | reps | spadesBioInfo.core R/stream-distance.R .unifracMatrix(); measured in review 2026-12-16, one thread | derived |

### Fitted curves

| Step | Backend | Metric | CPU | Version | Side | Exponents | k | w or r | s | Measured range | Flags |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `core/buildPdistBig` | all | memory | (all) | 0.1.52 | - | grows with taxa^0.258 | - | 1.66 | - | taxa=6890:27558 | worker term not measured |
| `core/buildPdistBig` | all | time | 13th Gen Intel(R) Core(TM) i7-13700KF | 0.1.52 | - | grows with taxa^2.4 | - | - | 0.245 | taxa=6890:27558 | - |

![core__buildPdistBig__all__memory](inst/cost/figures/core__buildPdistBig__all__memory.png)
![core__buildPdistBig__all__time](inst/cost/figures/core__buildPdistBig__all__time.png)

<!-- cost-scaling:end -->
