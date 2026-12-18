# spadesBioInfo.core 0.1.62

Groundwork for the normalisation assessment.

* `assessmentFlag()` and `bindFlags()`: one flag schema (`layer, check, stream, subset, severity,
  value, threshold, message`; severity `info`, `warn` or `refuse`) for the assessment checks.
* `assessLm()` and `assessPermanova()`: one tested term after nuisance terms, with F and p. Both
  stop when the tested term is the group role, so layers 1 and 2 never test the treatment. An
  aliased term returns `NA` with a note instead of an error. `assessLm()` reports `r2_partial` (the
  share the term adds of what the nuisance terms leave); `assessPermanova()` reports `r2` (the
  term's share of the total sum of squares), permutes within `strata` and leaves the caller's RNG
  untouched. Rows with `NA` in a used column are dropped; `n` is the count used.
* New study role `technical` (library-property columns such as batch): `designRole(ds, "technical")`,
  `NA_character_` when absent. Other roles are unchanged.

# spadesBioInfo.core 0.1.61

* `mapStreams()` skips a subset that has too few reads in a stream, with a message and a row in
  `skipped`, instead of stopping the run. This happens when `streamTable()` finds none of the subset's
  taxa or `streamDistance()` finds fewer than 2 samples with reads. Called directly, both still stop;
  `streamTable()` now says why.

# spadesBioInfo.core 0.1.60

Normalisation streams: a stream is a small recipe for one normalised view of the filtered counts, and
each analysis can run on several of them.

* **UniFrac was wrong, and its values change.** `computeDissimilarity(metric = "unifrac")` used
  `phyloseq::UniFrac()`, which assumes that every node of the tree has two children and gives wrong
  distances where one has more, as in FastTree trees. UniFrac is now computed in core and is right for
  any number of children; on strictly binary trees the values are the same as before. An unrooted
  tree now stops (phyloseq rooted it at a random tip), and so does one with missing or negative branch
  lengths. Clear cached `spatialStructure` results that used `"unifrac"` (off by default): they hold the
  old distances.
* `streamMethods()` lists the methods with what each can serve; `newStream()` makes a stream;
  `streamTable()` builds its table; `rarefyOnce()` is the single seeded rarefaction it uses.
* `streamDraw()` rebuilds one draw of repeated rarefaction, and `streamDistance()` averages distances
  over the draws (mean and root mean square), cached by content. `subsetDistance()` takes the
  distances between some of the samples.
* `defaultStreamPlan()`, `resolveStreamPlan()`, `streamNeeds()`, `leadStream()` and
  `depthCovariate()` say which module gets which streams, and check that each stream suits its module.
  The lead stream is the first that is not exploratory.
* `mapStreams()` runs a per-subset analysis over streams and puts a `stream` column on its tables.
* `stream` is a key of the `...BySample` tables. `joinSampleTables(stream = )` takes the rows of one
  stream; a table keyed by stream now needs it.
* `responseFrames()`, `responsesForFrame()`, `preflightFrames()` and `alphaSamples()` prepare response
  models per stream.
* `alphaMetricColumns()` has two more columns, `hill_method` and `coverage`, which describe how the Hill
  numbers were obtained.
* Cross-amplicon comparison by stream. `selectStreams()` gives the streams every amplicon has, without
  check draws. `compareAssembly()`, `compareAlpha()`, `compareResponse()` and `compareCommunity()`
  compare a stream only with the same stream, and their tables lead with a `stream` column. A table
  whose amplicons share no stream gets the coverage status `no_shared_stream`; where only some streams
  are shared, a coverage row lists the others ("not compared: ..."). Hill numbers marked
  `"extrapolated"` in `hill_method` are left out of the alpha comparison. Response models are
  compared for the whole cohort only. `hill_size` is given for the base depth only. Runs made before
  streams are read with `stream = NA` and give the same results as before.
* `rarefyOnce()`, `streamTable()`, `streamDraw()`, `streamDistance()` and `benchmarkSubsample()` draw the
  same random numbers on a parallel worker as in the main session, and leave the caller's random number
  state unchanged.

# spadesBioInfo.core 0.1.59

* `writeRunInfo()`, `readRunInfo()` and `checkRunFinished()` write, read and verify a run manifest
  (`runInfo.csv`) that says which modules a finished run completed and when it started.
* `crossSource()`, `readRunTables()` and `emptyCoverage()` read one family of keyed tables from
  several finished runs, with a coverage record (present, absent, stale, unreadable, schema
  mismatch) per amplicon and table.
* `checkRunDesign()` and `runProvenance()` check that runs share a study design and record where
  each run came from.
* `crossFamilyRegistry()` lists the cross-run families and their sources; `compareAssembly()`,
  `compareResponse()`, `compareAlpha()` and `compareCommunity()` turn them into one comparison
  table per family (alpha adds per-pair Spearman correlations; community counts permanova,
  betadisper, RDA and differential-abundance hits once per amplicon, subset and distance).
* `selectSubsets()` and `validateSubsetPairs()` choose the subsets a comparison shows and check
  subset pairs; `flagNumericallyIdentical()` marks response strata that are the same in every
  amplicon.

# spadesBioInfo.core 0.1.58

* `saveResult()` warns ("ignoring invalid saveSize for <name>") when a plot's `saveSize` attribute
  is not two finite positive numbers, and writes that plot at 8 x 8 as before.

# spadesBioInfo.core 0.1.57

* `saveResult()` writes a plot's PNG at `attr(p, "saveSize")` (`c(width, height)` in inches) when
  the plot carries one, and at 8 x 8 as before otherwise. The RDS is unchanged.

# spadesBioInfo.core 0.1.56

* `withinSiteDistances()` rounds distances to 1e-6 m, so equal spacings on rotated grids compare
  equal (distance classes, shared ranges and correlogram classes no longer split on rounding
  noise). Distances below 5e-7 m become 0 (treated as coincident).
* `dbmem()`: distances are rounded to 1e-6 m before the truncation test, so a rotated grid gives
  the same number of vectors with the same eigenvalues as an unrotated one.
* `moranResidualTest()`: residuals that are constant within every site up to rounding noise now
  give NA with the "constant within every site" message, and no per-site I from that noise.

# spadesBioInfo.core 0.1.55

* New spatial functions for plot-level data: `gridCoordinates()` builds sampling-grid coordinates;
  `withinSiteDistances()` and `spatialDistanceClasses()` give distances within sites and
  distance classes for within-site pair distances.
* `moranResidualTest()` and `residualIcc()`: Moran's I on residuals (within-site centred and
  permuted), and the intraclass correlation of sites.
* `distanceDecayBySite()`, `siteLevelTable()` and `decaySiteTest()`: per-site distance-decay
  summaries, the site-level table they feed, and the site-level test (sites missing from the site
  table are recorded, not dropped silently).
* `dbmem()` and `selectDbmem()`: distance-based Moran's eigenvector maps, with forward selection.
* `spatialVarPart()` and `siteMantel()`: variation partitioning on spatial terms, and partial
  Mantel tests.
* `computeDissimilarity()` has two new metrics: `"jaccard"` (presence-absence) and `"unifrac"`
  (unweighted; needs a `phy_tree`).
* `permute` is now an import.

# spadesBioInfo.core 0.1.54

* `costReport()`: a what-if key other than `ranks` and the data drivers only gives rows for steps
  whose drivers include it (an `nworker` what-if no longer relabels steps that use no workers).
* `print.costReport()`: one line per row (the table is no longer split into column blocks), and
  numbers are no longer padded to a shared number of decimals. It shows the baseline, and the
  basis column adds the regime (`upper bound`, `may exceed`) and any missing drivers.
* `predictStepCost()`: `run-confirmed` only when the nearby run measured within ×0.67–×1.5 of the
  prediction (otherwise flag `a nearby run differs from the curve`, basis and range kept); a
  request below the measured range is `extrapolated` too; the worker count extrapolates only steps
  that use workers (`workerMax` > 1); a negative `w` never takes the peak below the data term.
* `fitRecord()`: exponents keep 6 significant digits (3 lost up to 5 % at 110,000 taxa); the
  rendered README still shows 3.
* `print.costReport()`: the total time is "about" (every call priced at the full table, steps with
  no time not counted), not "at least"; the largest peak is labelled the central estimate.
* `costReport()`: when the only what-ifs that fit have no time estimate, the summary names one
  with "(time unknown)" instead of saying none fits.

# spadesBioInfo.core 0.1.53

* `predictStepCost()`: one step's peak memory and time for planned drivers, from the step's cost
  folder, with a basis label, flags and, for extrapolations, a range.
* `costReport()` and its print method: a planning report over a list of steps, with what-ifs,
  baselines, whether each step fits the memory budget, and a summary.
* `fitRecord()` and `readCostFits()`: persist fits as `cost/fits.csv`.
* `parseExponents()`: the one parser of note exponent strings.
* `renderCostScaling()`: a `### Fitted curves` table and figures when the cost folder has `fits.csv`.

# spadesBioInfo.core 0.1.52

* `runBenchmarkLadder()`: only the first point runs without an estimate; a later point with no
  done point to estimate from is `skipped: no estimate`.
* `runBenchmarkLadder()`: a time estimate from the done points (new `timeExponents`, 1 per driver,
  `nworker` 0 unless named); a point predicted over `timeoutSec` is `skipped: over timeout`. The
  result has `predictedSec`. `runBenchmarkPoint()` returns the child's `elapsedSec`. A point at
  least as large as a timed-out point (fewer or as many workers) is
  `skipped: over timeout (dominates <pointId>)`.
* `repointBigDescriptors()` loads bigmemory itself, so it works in a session that has not.
* `renderCostScaling()` renders core's own `core/` notes in core's README instead of a pointer.

# spadesBioInfo.core 0.1.51

* New `readScalingNotes()`, `scalingNoteFor()`, `renderCostScaling()`: per-step scaling notes
  (`cost/scaling.csv`) and the generated `## Cost & Scaling` README section.
* New `fitStepCost()`: fits a step's memory and time curves from benchmark rows (worker term,
  data exponents, serial share), with flags and checks against its scaling note.
* New `benchmarkSubsample()`, `benchmarkPoints()`, `runBenchmarkPoint()`, `runBenchmarkLadder()`:
  the benchmark harness; each point runs in a fresh child Rscript, with a memory estimate before
  every launch and cleanup of every process carrying the point's run ID.

# spadesBioInfo.core 0.1.50

* `collectStepCosts()` and `collectModuleCosts()`: the baseline is the lowest sample from just before
  the window up to the peak, so the marginal is never negative when the previous step's memory is
  freed during the window.
* `collectModuleCosts()`: with an `eventType` column in `events`, a module's baseline starts at its
  first event that is not `.inputObjects`.
* `costTags()` runs `gc()` before the step while recording, so a step run in the R session shows its
  own memory growth.
* `memoryBudget()`: available memory is the least headroom over every limited cgroup on the path, so
  a parent whose other members use its memory lowers it.
* `collectStepCosts()` with no tagged invocations returns zero rows instead of an error, so
  `collectModuleCosts()` still writes module rows.

# spadesBioInfo.core 0.1.49

* New `memoryBudget()`: the memory budget for a run, from the cgroup limit (or MemTotal) and what is available;
  `mode` picks `fixed`, `available` or `min`.
* New `memoryBudgetGb()`: `memoryBudget()`'s budget in GB.
* New `startMemorySampler()`: a detached process that writes summed PSS memory samples for a run to a csv.
* New `readMemorySamples()`: reads the csv that `startMemorySampler()` writes.
* New `costTags()`: builds the cost tags for a cached step; tags are not part of the cache key.
* New `collectStepCosts()`: one cost row per cached step invocation for a run.
* New `collectModuleCosts()`: one cost row per module, from the module's events and its computed steps.
* New `costHostInfo()`: CPU, cores, cgroup quota, memory limit and R version for the cost record.
* New `appendStepCosts()`: appends rows to `step-costs.csv`, writing the header only when the file is new.
* `availableRamGb()` is superseded by `memoryBudget()`.
* `subsetPhyloDist()` tags its cache entry with `costTags()`; the key is unchanged.

# spadesBioInfo.core 0.1.48

* `dropResourceParams()` returns an unnamed list unchanged and keeps duplicate names.
* `resolveWorkers()` rejects values above `.Machine$integer.max` instead of returning `NA`.

# spadesBioInfo.core 0.1.47

* New `withWorkerCluster()`: runs code on a localhost PSOCK cluster the package owns, stopped on exit. Workers get the
  parent's library on their command line, BLAS threads set to 1, and optional seeding done inside the workers
  (the parent RNG is never touched).
* New `resolveWorkers()`: `NA` is auto (1); a whole number >= 1 passes; anything else stops, naming the module.
* New `dropResourceParams()`: removes `nworker` and `nthreads` from a parameter list.
* `subsetPhyloDist()` builds through a caller-owned cluster; `nworker` is no longer in its cache key (a
  one-time recompute).

# spadesBioInfo.core 0.1.46

* New `availableRamGb()` and `orElse()`, `manifestPathCols()`, `manifestRootName()`,
  `checkedManifestKey()`, `manifestKeyStrings()` and `pruneSkippedResponses()`: one shared copy
  of helpers that were duplicated in modules. Behaviour and manifest-key strings are unchanged.
* New `collectWarnings()`: muffles an expression's warnings and reports each distinct one once,
  with its count.
* `psRestore()` no longer leaves `Cache()` attributes on the `otu_table` slot, so the slot is
  identical on a cache hit and a miss.
* `saveResult()` warns, naming the file, when a plot's PNG cannot be written (it was silent).

# spadesBioInfo.core 0.1.45

* New `psSlice()`, `psRestore()`, `sliceContract()` and `dropCacheAttr()`: hand a cached step only the
  phyloseq parts and columns it reads, rebuild the whole object afterwards, and test that each declared
  item is needed.
* `wholeScopeResponses()` returns `character(0)`, not `NULL`, for a design with no responses.

# spadesBioInfo.core 0.1.44

* New helpers for refactor 1E W5d's "auto" / NA defaults: `referenceRankSets()` (root, glom and
  assembly ranks from a reference's rank vector), `wholeScopeResponses()`, `isAuto()`,
  `requireParam()` and `writeResolvedParams()` (writes the `resolvedParams` table).
* `filterByTaxon()` loses its `rank = "Kingdom"` default: `rank` is now required.

# spadesBioInfo.core 0.1.43

* New `readCorrections()` and `applyCorrections()`: apply a CSV of field-data fixes (set/drop, each checked
  against the expected current value) to named raw tables, returning the corrected tables and a log.

* `designSpec()`: a group `reference` given without `levels` now errors with
  "`roles$group$reference` requires `roles$group$levels`" instead of the misleading
  "must be one of `roles$group$levels`". Message only: both cases still error.

# spadesBioInfo.core 0.1.42

* `designSpec()` gains `roles` (id, group, strata, unit, covariates; `group` may be a column name or
  a list with label/levels/reference/positions/continuous). `roles = NULL` leaves the object
  unchanged. New exported `designRole(ds, role, override = NA)` (unnamed character; `NA_character_`
  when absent; a non-NA `override` wins) and `designGroup(ds)` (normalised group list or NULL).
* `attachSequencingDepth()` loses its `idCol = "unique_name"` default: `idCol` is now required.

* Also in this release (documentation only): after 0.1.41 was published, the roxygen comments in
  `keyed-tables.R` (header) and `response-routing.R` (`preflightResponses()`'s
  `datBySubset`) were updated for refactor 1B: the retired `ps_metrics_bySubset` accumulator is
  now `ps_alphaBySubset` + `alphaBySample` / `phyloBySample` (refactor 1B Task 6, `8e0eb81`).
* `resolveResponseSource()` documents that its `source` value `"ps_metrics"` (which becomes the
  `sample_source` provenance column of fitResponseModels' outputs) is a RETAINED LEGACY LABEL for
  the community-metrics table. The value is unchanged: output identity depends on it.

# spadesBioInfo.core 0.1.41

* New exported `taxonAnnotationFrame(ps, tables, columns)`: a NATIVE-typed per-taxon data.frame
  (`taxonId` first, then `columns` in the order requested, one row per taxon in `taxa_names(ps)`
  order) for deciding subset membership and categories without writing annotations into the
  phyloseq. Native ranks come from the `tax_table` (character, aligned by the slot's own
  rownames); every other column comes from the one `...ByTaxon` table that carries it, with its
  own type -- so integer partitions stay integer (sorting 2 < 10) instead of becoming text.
  Errors name the column and its sources for: a column found nowhere; a column with two
  sources (two tables, or the `tax_table` plus a table); a supplying table missing taxa (up to 5
  named); bad `columns`. Extra table rows are ignored; a `ps` without a `tax_table` is accepted
  when no rank is requested. `ps` is never modified; the result passes `validateByTaxon()` and
  is returned visibly.
  - ANY column served from the `tax_table` (a rank or not) is character -- the slot is a character
    matrix. Table columns keep their type (factor level order, Date, NaN/Inf included).
  - NA annotation values pass through unflagged: a consumer deciding membership must handle NA.
  - Suppliers are tracked by kind (slot vs table), so a table may be named `"tax_table"`. A
    duplicated tax_table column name and a matrix/array-valued table column are errors; the
    missing-taxa error names the column(s) the table was needed for.
* `validateByTaxon()` / `validateBySample()` (and so `joinSampleTables()`) accept data.table and
  tibble tables: the duplicate-key check indexed `x[, keys, drop = FALSE]`, which a data.table
  reads differently. `data.table` and `tibble` are added to Suggests (tests only).
* `joinTaxonTables()` (unchanged) documents that it writes character and points to
  `taxonAnnotationFrame()` for native types.
* Stale comments in `validatePsRaw()` / `recordExcluded()` docs and its error text no longer say
  the enrich modules `cbind` `FG.*` onto the `tax_table`; since 1B they publish `...ByTaxon`
  tables.

# spadesBioInfo.core 0.1.40

Keyed tables for refactor plan 1B (non-mutating data flow): producers publish `...ByTaxon` /
`...BySample` tables instead of writing columns back onto shared phyloseq objects, and consumers
join only what they need, by key. Key columns are `taxonId`, `sampleId`, `subset`, `normMethod`
(spec Amendment A.1); `method` is not a key. All new, all exported (`R/keyed-tables.R`):

* `validateByTaxon(x, name)` / `validateBySample(x, name, keys = "sampleId")`: data.frame,
  character key columns, no NA, no duplicate key combination; `keys` must be drawn from
  `sampleId`/`subset`/`normMethod` and include `sampleId` (`method` is refused by name). Return
  `x` invisibly; every error names `name`.
* `joinTaxonTables(ps, tables, columns)`: appends exactly `columns`, in that order, to
  `tax_table` by direct slot assignment + `validObject()`. Requested columns already in
  `tax_table` (native ranks such as `Genus`) are left as they are and not joined. Every other
  column must come from exactly one table; rows matched by `taxonId`, never by position; a `ps`
  taxon missing from the supplying table is an error listing up to 10 ids. Values are
  `as.character()` per column -- a declared difference from the old `cbind` path, whose
  `as.matrix.data.frame()` `format()`-padded numerics (`" 2"`). `otu_table` is not copied.
* `joinSampleTables(ps, tables, columns = NULL, subset = NULL)`: joins by `sampleId`; tables
  with a `subset` key are filtered to `subset` (`NULL` is then an error); a table with zero rows
  for the subset contributes no columns; samples missing from a table that has rows get NA (as
  `attachPhyloMetrics()` did). Extra samples, duplicate suppliers and collisions with existing
  `sample_data` columns are errors.
* `validatePsFiltered(ps, ranks)`: `validatePsRaw()`'s checks (so `ranks` is required, from the
  same independent source) plus no `FG.`/`FT.`/`FF_` annotation columns on `tax_table`.
* `validatePsBySubset(x, name)`: a named list (unique names) of phyloseq; zero-length accepted.
  `validatePsAlphaBySubset(x)` additionally refuses any `alphaMetricColumns()` /
  `phyloMetricColumns()` column on `sample_data`.
* `alphaMetricColumns()`: every column calcAlphaDiversity can emit under any parameters (Hill
  q0-q2 with `_lo`/`_hi`, `dominance_DBP`, `breakaway_*`, all `estimate_richness` measure names,
  the oracle arm's columns) -- a superset, not a function of the run's parameters.
  `phyloMetricColumns()`: calcPhyloDiversity's 10 metrics plus their `_core` variants.
* Both joins align on the target slot's OWN rownames (`tax_table` / `sample_data`), after
  checking they are exactly `taxa_names(ps)` / `sample_names(ps)`: a directly assigned slot can
  hold the same ids in a different order and still pass `validObject()`. `joinSampleTables()`
  rebuilds with `methods::new("sample_data", .)` so ids like `"1"` and unused factor levels
  survive. The validators reject duplicate, NA or empty column names.
* Integer-like sample ids (`^[0-9]+$`, e.g. `"1"`) are refused by `validatePsRaw()` (and so
  `validatePsFiltered()`), `validatePsBySubset()`, `validateBySample()` and `joinSampleTables()`.
  phyloseq 1.56 cannot carry them: `sample_data()` renames `"1".."n"` to `sa1..`, and
  `prune_samples()` can return all-NA metadata that fails `validObject()`. Prefix them
  (e.g. `"S1"`) upstream, before building ps_raw.
* The same four boundaries also refuse NA, empty (`""`) and whitespace-only sample ids:
  `sample_data(ps)["", ]` silently returns an all-NA row named `"NA"`, and NA sample names
  without metadata passed the ps validators.

# spadesBioInfo.core 0.1.39

* `phyloWorkDir()` names a phylogenetic distance directory from the taxa set AND the tree. New
  `tree` argument (defaults to `phy_tree(ps)`; required: no tree is an error, and so is a tree
  whose tips are not the taxa set). Before, every tree over the same taxa shared one directory:
  a changed topology or branch length re-keyed the NST/iCAMP sweep but overwrote the old matrix
  in place, so an A -> B -> A sequence returned A's cached result pointing at B's distances.
* New exported `treeFingerprint(tree)`: a Merkle md5 over the tree -- tips length-prefixed,
  edge lengths in exact hex (`sprintf("%a")`), each internal node the md5 of its children sorted
  in C byte order -- so it is canonical under sibling order and tip/node numbering, exact, linear
  (0.9 s for a 25k-tip binary tree) and independent of R's serialization. `.robustDigest()` and `write.tree()`
  both round. Pinned in the tests by a literal computed outside R. Children are gathered through
  a preallocated, node-indexed table, so polytomies are linear too (100k-tip star: 0.35 s, was
  29 s when the child list grew with `c()`).
* New exported `phyloArtifactId(tree)`: the canonical `treeFingerprint()` PLUS the ordered tip
  labels exactly as handed to `pdist.big()`, each length-prefixed (`<bytes>#<label>`) so no
  label can contain the separator. `treeFingerprint()` answers "same tree?";
  `phyloArtifactId()` answers "same distance artifact?" -- the rows follow `tree$tip.label`, so
  two orders of one tree are two artifacts (sharing one mislabelled a-b 3 as 9). It is what
  `phyloWorkDir()` keys on and what the `phylo-tree.md5` marker holds.
* `readPhyloDist()` applies `tip.label` only when it is identical to the matrix's own stored
  names (`pd.taxon.name.csv`, read as character verbatim -- `colClasses = "character"`,
  `na.strings = character(0)` -- so labels like `001` or `NA` survive), and errors otherwise.
* `subsetPhyloDist()` records the tree it built in `<wd>/phylo-tree.md5` and trusts a cache hit
  only when that file names the current tree (else it recomputes with `useCache = "overwrite"`),
  so even a wd shared by two trees never serves the wrong matrix.
* The `phylo-tree.md5` marker is removed BEFORE the stale-file sweep and written only after
  `pdist.big()` completes, so an interrupted rebuild leaves no marker and the next call rebuilds
  instead of trusting partial files. New `pdistFn` argument (default `iCAMP::pdist.big`) for tests.
* `subsetPhyloDist()` holds an exclusive `filelock` lock on `<wd>/.lock` around the whole
  check-marker -> build -> publish-marker -> rebase sequence, so two concurrent rebuilds of one
  wd cannot leave one's partial files under the other's marker. Tested with two real R
  processes (callr) racing on one wd, plus an injected build that asks a third process whether
  the lock is held.
* `readPhyloDist()` reads only a COMPLETED build: under its shared lock it requires the
  `phylo-tree.md5` marker (written last by `subsetPhyloDist()`) and that the marker's tip-order key
  (its second line) matches the labels being applied; otherwise it errors. The backing-file
  existence check also moved under the lock.
* `readPhyloDist()` holds a SHARED lock on `<pd.wd>/.lock` for its check + attach + copy, so a
  concurrent rebuild (exclusive lock) cannot rewrite the files mid-read; readers do not exclude
  each other.
* `ape` and `filelock` added to `Imports`. Both are already installed: phyloseq and iCAMP
  depend on ape, and reproducible depends on filelock.
* Cache key: `subsetPhyloDist()`'s key changes once (`Cache()` digests the edited build
  function), and every phylo work-dir NAME changes, so the
  first run after this version recomputes each distance once (`buildPdistBig` was measured at
  8.5 h on the full 16S run). Module floors (communityAssemblyNST, communityAssemblyICAMP,
  calcPhyloDiversity) must be raised to 0.1.39 after the release.

# spadesBioInfo.core 0.1.38

* `subsetPhyloDist()` gains `cachePath = getOption("reproducible.cachePath")`, passed to
  `Cache()` explicitly; callers pass their own root (`cachePath(sim)`).
* `subsetPhyloDist()` no longer trusts a cache HIT whose `wd` lacks the backing files
  (`pd.bin`, `pd.desc`, `pd.taxon.name.csv`): it recomputes with `useCache = "overwrite"`.
  0.1.37 keyed on `basename(wd)`, so a second root sharing the cache (or a deleted work
  dir) hit an entry pointing at nothing and `readPhyloDist()` stopped.
* `repointBigDescriptors(wd)` is now exported (was internal `.repointBigDescriptors`), for
  NST/iCAMP callers that rebase their own bigmemory work dirs.

# spadesBioInfo.core 0.1.37

* New `probeCacheAfterMove(run)`: runs a cached computation under a temp root, copies the
  root, deletes the original and runs again. Returns `c(first, afterMove)` (`newCache` of
  each call) and errors if the post-move result still references the old root. Catches
  both a path in the cache KEY and a path in the cached RESULT.
* New `portablePath()` / `resolvePortable()`: store a path as (root name, relative path)
  and resolve it against the current roots, so cached results never hold absolute paths.
* New `manifestKey(manifest, root)`: a location-independent cache key for a FASTQ
  manifest (id/status columns, paths relative to `root`, file sizes). A declared label
  for immutable raw reads, not a content hash.
* `subsetPhyloDist()` survives a move: the absolute `wd` is omitted from the cache key
  (`basename(wd)` is keyed instead; `nworker` stays), `pd.wd` is reset to the current
  `wd`, and the bigmemory descriptor's `dirname` is rewritten to it after every call.
  Existing cache entries for this function MISS once (the key changed).

Earlier versions: see the git history of this package.
