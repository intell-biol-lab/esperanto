# Changelog

- Add optional `coedit` for indexed BAMs. Report per-library template counts,
  same-end two-site tables and descriptive contrasts with explicit coverage
  states. Mapping, model parameters and scoring defaults remain unchanged.

- Reduce native27 template merging to one hash lookup per observation and borrow
  normalized query names when constructing RG/template keys. Preserve molecular
  identity, conflict resolution, BAM traversal and center reduction order.

- Traverse native27 center observations in stable window-template ID order for
  likelihood and metadata reductions. This explicitly changes floating-point
  accumulation order: historical f32 values can differ at rounding boundaries.
  Preserve all evidence and merging rules; require separate deterministic-output
  qualification and record all historical differences before any adoption.

- Prepare native27 observation-specific likelihood probabilities once per site,
  preserving traversal, sum order and quadrature arithmetic. Stop mode bisection
  when its rounded f64 midpoint reaches an endpoint; retain the original
  iteration ceiling and final midpoint. Feature, model and threshold contracts
  are unchanged; exact parity and resource qualification remain separate gates.

- Reuse native27 BAM/FASTA readers within rayon export tasks. Preserve each
  site's independent window, input order, duplicate rows and feature/error
  semantics. Extraction performance and all-column parity require separate
  qualification on pinned inputs; this does not adopt a model or label set.

- Make equal-maximum-BQ template metadata deterministic with fieldwise
  max/min/orientation consensus, retaining existing conflict/late-resolution
  rules. This is a separately identified semantic change from dev.42.

- Stabilize native27 uniform-likelihood integration in log space at low depth,
  and use the actual mode's slope/curvature for high-depth boundary mass.
  Evaluate endpoint mixtures without subtractive cancellation at high BQ.
  The likelihood/prior, 27-column schema and bundled model are unchanged;
  corrected features require a separately identified training/inference build.

- Intern molecular feature template identities and merge directly into position
  maps; limit export grouping span without dropping reads. Native27 parity and
  high-depth memory qualification remain required.

- Reuse immutable seed lookup results within budgeted anchor collection; preserve
  complete/overflow ordering, whole-list budgets and omission accounting. No
  search/scoring/model change; native qualification remains separate.

- Repair experimental short-exon qualification after common scoring across both
  genomic and L1 candidates, preserving existing informative high-coverage paths.
- Require supplemental splice-tail sequence gain to beat the existing constant
  background explanation when the context-background policy is enabled.

- Add default-off library-supported short-exon candidate discovery. Preserve
  the ordinary chain/extension work and scoring; supplement bounded short
  chains only when existing library junctions yield a sequence-supported
  split. Require native replay and independent adverse accounting.
  The first seven-cell replay is rejected: preserve its 19 exact-read losses,
  451 correct-base losses and new false-positive junctions. No adoption.

- Require an independent exact discordant-pair anchor to outrank the existing
  rescue-confidence ceiling, without quality overrides. Permit natural global
  target ties to compete under the unchanged conditional scorer and reciprocal
  joint-margin veto; local ambiguity is never forced past the pileup gate.
  Preserve rejected attempts and require fresh native qualification.

- Use the existing ordinary UNIQUE_MARGIN on joint fragment score separation
  for reciprocal-conflict vetoes. An all-positive-path veto removed all native
  pilot gains; retain credible clipped conflicts without admitting weak paths
  as equal evidence. Scoring parameters and the MAPQ formula are unchanged.

- Veto experimental discordant-pair relocation when a retained eligible mate
  path supports the original target, including clipped paths below the positive
  proposal margin. Refuse original targets below the existing pileup gate.
  Preserve the rejected development replay and require fresh qualification.

- Add default-off discordant full-body pair arbitration using cached candidates,
  exact disjoint mate support and the existing pileup-confidence ceiling.
  Scientific qualification and independent generalization remain separate;
  see `docs/discordant-pair-arbitration.md`.

- Add a default-off `--experimental-mate-window-score-ties` candidate: allow
  exact full-length mate-window loci tied with the global score leader to reach
  final paired arbitration. Newly admitted placements remain MAPQ0. Preserve
  discovery, old flow entry points and lower-score refusal. Scientific
  evaluation and adoption remain separate; see `docs/mate-window-score-ties.md`.

## 1.1.1-dev.41 (unreleased)

- Reject terminally soft-clipped experimental weak-mate proposals before they
  replace an alignment, while retaining candidate diagnostics. The experiment
  remains opt-in and default-off; model and independent scoring are unchanged.
- Removing invalid zero-length deletions also removes their phantom gap-open
  penalties under the unchanged scorer; candidate scores, EK evidence, ranking
  and MAPQ may change. Strict validity does not imply exact output-field parity.
- Avoid emitting zero-length Match/Del operations when a spliced alignment
  resumes at an exhausted exon boundary. Preserve intron advancement, indels,
  clipping and query/reference consumption; no BAM post-processing repair.
- Add generated regressions for both strand metadata, multiple exon boundaries,
  non-crossing paths and offsets. Real-input strict interface and alignment
  parity evidence remain separate from software CI and scientific adoption.

## 1.1.1-dev.40 (unreleased)

- Bound complete-content batch input hashing by `--validation-threads`, total
  thread budget and unique file count; deterministic identities, no hash cache.
- Record preparation, input hashing, worker phase and serial output hashing in
  per-invocation `validation-N.json` receipts, including complete wall time.
- Validation finishes before sample workers; changing only validation concurrency
  remains compatible with verified resume. Mapping and joint evidence unchanged.

## 1.1.1-dev.39 (unreleased)

- Add sample-sheet batch execution with bounded worker CPU/estimated memory
  reservations, independent process outputs/logs and content-verified resume.
  Preserve dev.36 mapping/search/model behavior. dev.36 remains the frozen baseline.
- Add separate candidate-union and per-sample molecular recount output. Retain
  missing/low-depth states; no pooled editing calls or cross-sample alignment.

## 1.1.1-dev.36 (unreleased)

- Add opt-in stage wall-time profiling with `ESP_PROFILE_STAGES=1`. Separate
  load, annotation, primary read/search/arbitration/output and rescue phases.
  Disabled profiling does not read the clock; scientific outputs are unchanged.

## 1.1.1-dev.35 (unreleased)

- Combine independently qualified dev.33 adjacent TC reuse and dev.34 direct
  GTF digest bypass. Preserve scientific mapping and cache integrity semantics.

## 1.1.1-dev.34 (unreleased, annotation-only ablation)

- Skip source checksum construction and updates during direct GTF parsing.
  Cache creation and hit verification retain full content integrity checks.
  This candidate independently isolates the change on dev.32.

## 1.1.1-dev.33 (unreleased)

- Reuse the immutable TC rescue index across its two adjacent passes. Preserve
  AG/TC/TC/AG order, separate read transformations and candidate arbitration.
  Release the owner before a different index loads and on errors.

## 1.1.1-dev.32 (unreleased)

- Own directional rescue mmaps and decoded references, borrowing index/hit views
  with Rust lifetimes. Release each direction after workers join, before
  verification/next-direction loading. Standalone rescue also owns its fallback.
- Preserve process-lifetime legacy build/load APIs and shared strict paidx checks.

## 1.1.1-dev.31 (unreleased)

- Stream GTF annotation with bounded input buffering and preserve junction support.
- Add content/reference/schema/payload-verified annotation caching, atomic cache
  publication and parse fallback. `ESP_ANNOTATION_CACHE=off` bypasses; an explicit
  path overrides XDG/HOME user cache. No discovered sample junctions are cached.


## [Unreleased]

- In `1.1.1-dev.30`, read L1 transcript-index entries through owned, demand-paged mappings and
  borrowed hit views instead of eagerly decoding whole key/payload tables.
  Preserve both index formats, exact ordered hits, validation and legacy APIs.
  See `docs/mapped-l1-index.md` for lifetime, compatibility and qualification.
- In `1.1.1-dev.29`, require an independent exact flank seed for additional
  repeat-context candidates supported by a seed-length terminal constant run.
  Keep background scores, ordinary candidates, 20000/8 budgets and MAPQ0;
  record separate terminal-anchor rejections. Background-off retains the
  preceding behavior. See `docs/terminal-background-anchor.md` for controls,
  identical-input ambiguity and independent qualification limits.
- In `1.1.1-dev.28`, expose independent experimental repeat-context posting and
  proposal budgets with unchanged 20000/8 defaults and conservative MAPQ0.
  Preserve whole seed lists, background/scoring rules and old flow APIs.
  Add independent budget, CLI, repeat/strand and confidence controls for a
  development-only factorial ablation with dev.27 weak-mate proposals.
  See `docs/repeat-context-budgets.md`; no default/adoption change is implied.

- In `1.1.1-dev.27`, add a default-off weak-mate candidate proposal experiment.
  An exact but search-limited MAPQ0 mate may propose one ordinary window;
  all original and remote candidates remain in competition, strict improvement
  is required, and replacements remain MAPQ0. See `docs/weak-mate-proposals.md`.
  Adoption requires independent old/fresh development audits; dev.26 remains
  the frozen baseline and isolated test outcomes are not development inputs.

- In `1.1.1-dev.26`, add independently disableable final projection of supported
  complex-body columns outside an unidentifiable homopolymer boundary.
  Preserve original candidates and prior short-body decisions; record the
  uncertain interval in diagnostics and final BAM XB, with MAPQ0 qualification.
  Add identical-world, repeat, raw-frame, biological-run and native pipeline
  controls. See `docs/boundary-core.md`; adoption and superiority remain unproven.

- In `1.1.1-dev.25`, add bounded mate-conditioned primary-index support for
  otherwise unplaced exact unspliced short bodies. Preserve observable tail
  boundaries, ordinary coverage, existing mapped reads and MAPQ0 qualification.
  Keep global versus conditional support distinct and disclose whole-list
  posting budgets. Add remote/local repeat, budget, query-frame and native
  pipeline controls; see `docs/mate-conditioned-sketch.md`. Mapper superiority
  and scientific adoption remain unproven.

- In `1.1.1-dev.24`, make extension's first gap base pay open+extension,
  matching the existing common candidate domain for both insertions and
  deletions. Shared scalar/SIMD/traceback logic now avoids selecting a path
  using a gap discount removed by later rescoring. Preserve parameters,
  editing domains, coverage, splice priors and confidence policy. Add
  native indel/terminal and execution-path regression controls; see
  `docs/affine-gap-domain.md`. Scientific adoption and superiority remain
  separate and unproven.

- In `1.1.1-dev.23`, add independently disableable paired RNA endpoint
  competition in a sparse substitution domain corroborated by both original
  mates. Keep every old aligned column, require strict conditioned score and
  coverage improvement, retain competitors, emit MAPQ0 and
  `RE:Z:pair_substitution`, and isolate discovery and collapsed rescue.
  See `docs/pair-substitution.md`. Generalization, confidence calibration,
  scientific adoption and superiority remain unproven.

- In `1.1.1-dev.22`, add a separately disableable paired RNA qualification
  for otherwise unmapped exact short bodies. Require visible pure-tail
  separation, complex exact body, two disjoint unique indexed minimizers,
  trustworthy opposite mate and union-intron span <=1000; refuse distinct
  passing paths. Preserve normal coverage and mapped results, emit MAPQ0 and
  `RE:Z:mate_short_body`, and keep the fallback out of two-pass discovery
  and collapsed re-rescue. See `docs/mate-short-body.md`; scientific adoption
  and overall mapper superiority remain unproven.

- In `1.1.1-dev.21`, subtract the union of both mates' intron intervals
  when computing transcript-aware pair span. Shared/overlapping skips no
  longer understate TLEN and insert summaries or incorrectly pass the
  proper-pair span limit. Keep existing orientation/sign/coverage/scoring
  semantics. See `docs/paired-span-union.md`; this is not a mapper advantage
  or scientific adoption claim.

- In `1.1.1-dev.20`, restore dev18 default arbitration in RNA config, CLI
  and prior flow APIs after complete human development replay rejected dev19.
  Retain the latter through `--experimental-exact-path-competition`; the
  prior `--no-exact-path-competition` stays supported and conflicts with opt-in.
  Native L1/cache, CLI and all old flow wrappers have behavioral regression
  coverage. This does not establish general mapper superiority or adoption.

### Organization development

- In `1.1.1-dev.19`, retain distinct complete exact mappings at a shared locus.
  Use fewer introns as the deterministic primary representation while keeping
  ambiguity at MAPQ0, including cache/mate confidence overrides. Preserve raw
  common scores and short-exon candidates; add independent
  `map --no-exact-path-competition` ablation. Qualification/adoption are separate.

- In `1.1.1-dev.18`, require additional ordinary repeat-context proposals to
  beat the strict local score against constant A/C/G/T backgrounds. Retain old
  candidate families and conservative MAPQ0; declare background score/rejection
  counters and independent `map --no-context-background` ablation. Generated
  both-strand and paired failures turn green while full low-complexity target
  controls remain. Independent human qualification and adoption are separate.

- In `1.1.1-dev.17`, propose bounded high-frequency ordinary context candidates
  after original chain failure. Preserve existing candidates/DP,verify legal
  local M/S hypotheses and propagate typed additional posting-budget evidence
  through the existing conservative MAPQ0 policy. Add independent
  `map --no-repeat-context` ablation; converted rescue remains unchanged.
  Generated AG/transversion both-strand failures reproduce on the parent.
  This remains unadopted development pending full scientific qualification,
  confidence and independent heldout evaluation.

- In `1.1.1-dev.15`, propose paired read-through endpoint inference from exact adapters and a
  unique QC-domain overlap before sequence interning/alignment. Use explicitly
  supported effective intervals, preserve raw SEQ/QUAL/CIGAR consumption, and
  persist XF on placed/unplaced reads. Schema-2 diagnostics declare conditional
  coverage. Exclude XF-bound reads from later raw collapsed rescue and preserve
  excluded unresolved reads during unrelated rescue/eviction and restart.
  This changes endpoint preprocessing/eligibility; it is not human-qualified,
  adopted or released. See the paired-fragment endpoint contract and its
  demonstrated biological adapter-mimic limitation.

- In `1.1.1-dev.9`, add opt-in `map --candidate-diagnostics` JSONL evidence
  for positive legal independent and mate-window candidates, including those
  below primary coverage. Preserve input/mate identities and pass2 ordering;
  label the phase before collapsed rescue. Mapping, MAPQ and the 0.66
  coverage policy are unchanged. See the executable diagnostics contract.

- Adopt `intell-biol-lab/esperanto` as the continuing development repository,
  preserving upstream history, attribution and release tags.
- Identify development builds as `1.1.1-dev.1`, with repository, source commit
  and dirty-state information in `--version`. The software version change
  intentionally prevents silent resume of runs stamped with upstream 1.1.0.
- Pin Rust 1.94.0 and establish CI for formatting, locked workspace tests,
  portable CLI release builds and bundled model integrity.
- Disable self-update for development builds and replace the inherited binary
  installer with source installation guidance. Future stable update endpoints
  name the organization; stable release hardening is still required.
- Record source/model adoption identities, contribution / release contracts
  and the unresolved internal-soft-clip qualification failure. No mapper
  repair or model change is included.

### Changed

- Updated the human model bundle. The classifier is retrained on an expanded, donor-partitioned panel (64 training, 16 calibration, and 20 held-out evaluation donors), and the decision threshold is recalibrated on the calibration donors. The 27-feature contract, input requirements, and output formats are unchanged.

### Fixed

- In `1.1.1-dev.16`, complete query-edge canonical seeds only after both
  ordinary RNA chain rounds fail. Replace the failed bounded mid round with
  the original/edge seed union, without changing the reference sketch,
  occurrence/anchor limits, extension budget, scoring or successful rounds.
  Retain limited-search MAPQ0. See the query-edge seed contract; this is not
  scientific adoption or a general mapper superiority claim.

- Remove two unjustified full-matrix `read_length<=reference_length` debug
  assertions. Short splice pseudo-references are valid rectangular local
  alignments. Keep release recurrence, widths, dispatch and scores unchanged;
  expand scalar/AVX2 rectangular parity controls. See the local-window contract.

- In `1.1.1-dev.14`, size both continuous extension windows using uncovered
  query ends as well as the existing flank. Sparse anchors no longer truncate
  a physically available full-read diagonal. Share geometry between Myers
  and DP while preserving the prior maximum width, right cap and DP budget.
  See the sparse-anchor window contract; independent qualification is required.

- In `1.1.1-dev.13`, preserve the nonempty complete first round's extension
  priority when repeat-seed search is limited. Other rounds still fill remaining
  slots and compete by common sequence score. Keep the eight-chain shortlist,
  shared two-DP budget, coverage, scoring, model and limited-search MAPQ 0.
  See the limited-search extension-priority contract. Independent qualification
  and per-read regression review remain required.

- In `1.1.1-dev.12`, replace the mid-occurrence round's whole-round abort
  with deterministic whole-seed-list selection within the same 20,000-anchor
  budget. Preserve complete-input order, cap limited-search placements at
  MAPQ 0 through cache/mate/override paths, and expose the limitation in EK
  and optional diagnostic evidence. See the repeat-budget contract. This
  remains a development proposal subject to per-read regression review.

- In `1.1.1-dev.11`, allow the existing full-anchor intron-pair proposal
  when the best chain has at least two segments. Extra repeat-derived
  segments no longer suppress an independently supported two-exon path.
  Keep fragment verification, continuous competitors, common rescoring,
  coverage, anchor/extension budgets and model unchanged. Synthetic cases
  cover both alignment strands and either terminal clip.

- In `1.1.1-dev.10`, keep hyperediting re-arbitration in one original-read
  conversion domain: complement A>G/T>C when a candidate's alignment strand
  differs from the signature-producing candidate. Apply that direction to
  genomic re-extension and common rescoring. Preserve signature thresholds,
  score constants, primary coverage and model weights. Four synthetic tests
  cover both strands/directions, L1/genomic paths and a same-strand negative
  control. See the strand-aware editing-domain contract; development replays
  do not establish independent qualification or calibrated MAPQ.

- In `1.1.1-dev.8`, apply the existing score/ordinary-mismatch decision order
  to score-neutral outer-flank normalization. Stop before ordinary mismatches
  instead of extending through them to a later score tie. Preserve A>G/T>C
  terminal evidence using the existing substitution classification. This
  prevents neutral non-N technical tails from buying coverage at the cost
  of extra ordinary mismatches. Positive-score tails and identical-sequence
  origin ambiguity remain separate qualification limits.

- In `1.1.1-dev.7`, retain score-neutral informative diagonal outer flanks
  after local extension, preserving terminal editing evidence on score ties
  while keeping negative and ambiguous clips. Same-score, same-mismatch
  candidate ties prefer informative query coverage. Read-aware junction
  refinement considers both transcript orientations, matching unstranded
  common arbitration instead of equating mate direction with RNA direction.
  Score constants, density/coverage thresholds and model weights are unchanged.

- In `1.1.1-dev.6`, reconstruct fast intron candidates by extending a
  pseudo-reference from their own fragment pair, then stitch at the same
  refined junction. This replaces the midpoint M-N-M assembly that could
  disagree with refined genomic boundaries and drops neither outer clips nor
  indels. Existing split-verification thresholds remain unchanged. The dev.5
  seam rejection alone lost supported fast candidates in human replay;
  that failed candidate and its results remain historical evidence.

- In `1.1.1-dev.5`, intron-chain fast proposals retain their own junction
  geometry and must agree with their CIGAR reference skips. A fast proposal
  also permits independent generic spliced candidate generation before common
  rescoring; it no longer returns early and hides supported alternatives.
  Scoring constants, coverage fraction, model and evaluator are unchanged.

- In `1.1.1-dev.4`, read-coverage classes protect full candidates from being
  erased by shorter high-scoring explanations. Primary selection continues
  past ineligible score leaders, requires positive score and informative query
  coverage, and keeps different-locus short evidence in the ambiguity margin.
  Deleted reference columns no longer fill read coverage. Mate-window and
  hyperediting arbitration apply the same rules; scoring constants and the
  existing coverage fraction are unchanged. See
  `docs/candidate-eligibility-contract.md`.
- In `1.1.1-dev.3`, split/span rescue proposals are compared with their primary
  using strict read-placement scores. A rewrite must improve sequence evidence
  and exceed the existing split cost; a junction prior alone cannot displace an
  equally good contiguous match. Segmented chains also retain the continuous
  interpretation at each collinear segment even when splice construction
  succeeds. This prevents a repeat-derived splice from hiding the better
  contiguous placement before arbitration. Scoring constants and model weights
  are unchanged; candidate generation and rescue eligibility change.
- In `1.1.1-dev.2`, splice-tail and run-through rescue require both sides to
  meet at the declared query and reference boundaries before accepting a
  stitched CIGAR. Invalid local-extension seams fall back to the original
  placement; valid outer soft clips and indels are retained. Right-tail
  reextension also updates the alignment start and uses that start for the
  short-tail mismatch gate. See `docs/cigar-rescue-contract.md`.
- Score-stage likelihood quadrature no longer stalls on ultra-high-coverage sites. Sites with more than 63 observations were integrated with an adaptive Simpson rule whose refinement cost grows unpredictably on the sharply peaked likelihoods produced by extreme coverage (millions of observations at a single position), leaving affected runs effectively stuck in the score stage. All sites now use fixed 32-point Gauss-Legendre quadrature, so per-site cost scales linearly with observation count and extreme-coverage sites finish in well under a second. Site scores and VCF output are bit-identical to 1.1.0 on full-depth human RNA-seq runs.

## [1.1.0] - 2026-09-29

### Changed

- Candidate discovery and scoring use a unified reference-aware molecular evidence model on the CPU.
- The model bundle contains `model.txt`, `freeze.json`, and `alu.bed`.
- Discovery includes A-to-G and T-to-C observations with MAPQ at least 20 and base quality at least 13; the frozen classifier threshold determines the site filter.
- VCF output reports `ESP_SCORE`, `VAF`, `DEPTH`, `AC`, and `STRAND`, with `PASS` or `LOW_SCORE`. Scores are classifier outputs, not calibrated probabilities.
- Scientific result tables are deterministic across worker counts.
- Resumable runs use metadata schema version 2 and require compatible cached artifacts.

## [1.0.8] - 2026-09-23

### Fixed

- Report generation is now deterministic for multi-copy gene annotation: a gene name present on more than one contig (e.g. PAR genes on chrX/chrY) is attributed to the last GTF row in file order, as documented, instead of whichever copy happened to win a hash-map iteration. Repeated report generation over the same run directory is byte-identical; site tables and scores are unaffected.
- Rescue resume is crash-safe: the rescue completion key is written only after the merged BAM is durable, and `resume` verifies that the sealed rescued count, the rescued sidecar and the `RE:Z:collapsed` records in the BAM all agree before accepting a rescue stage as done. A run interrupted around the merge re-runs the rescue to a consistent state instead of continuing over a half-merged BAM. Resume semantics change: a previously "complete" rescue whose artifacts disagree is now rebuilt (rescued reads are recovered from the unmapped pool or from their own earlier `RE:Z:collapsed` records, with duplicate pool entries dropped), and a stale `RE:Z:collapsed` record whose read no longer verifies is removed at the next merge.

## [1.0.7] - 2026-09-22

### Fixed

- Hyperedited site aggregation now normalizes each rescued read to its genomic polarity before grouping: mate pairs rescued by opposite passes over the same event merge into one cluster and one site row (previously split into AG/TC groups with halved support and half the VCF rows written with the wrong REF/ALT polarity). A tripwire cross-checks every kept site against the reference, reports the outcome in `hyper/polarity_report.json`, and prints a warning listing any inconsistent coordinates (the run still completes); a reference that cannot be read is a hard error.
- Duplicate hyper sites are rejected instead of silently merged or overwritten: the hyper stage refuses to write a sites table with a duplicated (chrom, pos) key, and readers of `hyper/sites.tsv` fail on duplicates, unknown directions, or malformed fields.
- Rescued records written to the merged BAM now carry offset-free Phred quality values; the second `Record::set` overwrote the converted values with raw ASCII bytes, inflating every rescued read's quality by +33.
- `scan` writes `"snr": null` instead of invalid `inf` JSON when a control channel is empty (crashed the downstream verify/score parse).
- Strict input handling: a truncated or malformed `map/unmapped.fq.gz` record and a malformed `map/rescued.tsv` row are hard errors naming the file, the 1-based line and the reason (previously such content was silently dropped); `hyper/sites.tsv` rows with a wrong column count are rejected; a present-but-unreadable `sites.tsv`, `candidates.verified.bed`, `hyper_scores.tsv` or `species.json` is an explicit error instead of being treated as absent.

### Changed

- Removed the `--snp` option from `run` and `scan` (known-SNP exclusion remains an internal channel; the refs-discovery dbSNP default silently altered calling protocols). `resume` now also ignores a known-SNP setting frozen in an older run.json and prints a warning, so no entry point can re-enable the channel; scan-stage artifacts that may have been produced under the filter are rebuilt from scan onward.

## [1.0.6] - 2026-09-14

### Changed

- Updated site scoring and added scores for rescued editing sites.
- Scoring now runs on the CPU; `--device` and `--caduceus` are no longer supported.

## [1.0.5] - 2026-09-11

### Changed

- Improved alignment, candidate calling and hyperediting detection.

## [1.0.4] - 2026-08-31

### Changed

- Improved read rescue, site scoring and report navigation.

## [1.0.3] - 2026-08-29

### Added

- Added hybrid-reference support for human knock-in mouse samples.

## [1.0.2] - 2026-08-27

### Added

- Added resumable runs, per-sample output directories, and update and delete commands.

## [1.0.1] - 2026-08-27

### Added

- Added reference setup, HTML reports and hyperedited-read recovery.

## [1.0.0] - 2026-08-24

### Added

- Initial release with read processing, alignment, editing-site detection and scoring.
