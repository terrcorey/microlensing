# Changelog

Dated session entries, not semantic versions -- this repo isn't an
application anyone installs. Each entry: what was **Built**, what was
**Learned & open questions** (including negative results -- that's the
actual point of this repo), and **Next session**'s planned goal.

## 2026-09-14 — session 1

### Built
- Two real, published microlensing events set up end to end: **O-05-BLG086**
  (OGLE-2005-BLG-086, single-lens) and **O-03-BLG235**
  (OGLE-2003-BLG-235/MOA-2003-BLG-53, the first microlensing planet
  detection -- binary-lens, two instruments).
- `lc_models.py`: PSPL functional forms (`trajectory`, `magnification`,
  `flux`, `magnitude`).
- Per-dataset pipeline: raw light curve plot -> fit overlay (auto-zoomed on
  the peak via `zoom_utils.find_zoom_window`) -> MCMC + corner plot.
  `mcmc_fit.fit_pspl_mcmc()` is shared between O-05-BLG086's pipeline and
  O-03-BLG235's OGLE-only diagnostic fit.
- For O-03-BLG235: `joint_fit.py` fits a single shared trajectory across
  both instruments' native units, `preprocess_binary_data.py` uses that
  calibration to convert both onto a common physical scale (magnification
  A(t)), written once to `data/processed/`; everything downstream fits the
  plain 3-parameter PSPL model against the combined, calibrated data.
- Ran a ponytail-audit cleanup: deleted `time_utils.py` (inlined a 1-line
  subtraction), replaced a hand-rolled NASA-Exoplanet-Archive table parser
  with `np.loadtxt(..., comments=("\\","|"))`, folded single-caller helper
  functions into closures, de-duplicated the two MCMC-fitting scripts.

### Learned & open questions
- O-05-BLG086's independently-fit PSPL parameters reproduce the published
  (Wyrzykowski et al. 2015) solution to ~2% -- a real, useful validation
  that the pipeline's fitting is correct.
- Even a clean single-lens fit shows real parameter degeneracies in its
  MCMC posterior: u0-tE anti-correlation, f_source-f_blend
  anti-correlation. The best-fit point alone hides this.
- Fitting single-lens PSPL to O-03-BLG235 (a *known* binary-lens event)
  using only OGLE's sparse data gives a deceptively plausible fit and a
  clean-looking unimodal corner plot (chi2/dof=2.0) -- neither the fit
  quality number nor the posterior shape reveals the model is wrong. The
  caustic anomaly only becomes visible by zooming into the peak and
  comparing against MOA's higher-cadence coverage of the same event.
- OGLE and MOA report incompatible units (calibrated magnitude vs.
  template-relative differential flux) with no valid direct conversion
  between them (MOA's column can be negative, and lacks a shared zero
  point). Resolved by fitting a joint calibration once, then converting
  both instruments to a shared *physical* quantity (magnification A(t))
  rather than either instrument's native units.
- Real bug hit while consolidating two MCMC scripts into one shared
  function: silently reused one dataset's hardcoded initial guess for the
  other. Since PSPL's u0 only enters the model squared, `curve_fit`
  converged to the mirror-image (wrong-sign) solution with an artificially
  *tight* posterior -- a wrong answer that still looked converged and
  plausible; chi2 didn't flag it. Only caught by comparing against a
  previous run's known values. Lesson: per-dataset fit configuration
  (initial guesses) is not safe to treat as a shared constant.
- Central open question for the project's actual goal: PSPL's fitted
  parameters alone (t0, u0, tE, fs, fb) cannot give a lens mass or
  distance -- tE conflates the angular Einstein radius and the relative
  proper motion, with no way to separate them from single-band photometry
  alone (needs finite-source effects, parallax, or an independent proper
  motion). This mass-distance-velocity degeneracy is exactly why
  brown-dwarf-mass lenses are hard to identify/characterize from
  microlensing alone.

### Next session
- Propagate the full MCMC posterior (not the best-fit point) through to
  derived physical quantities: peak magnification, blend fraction, source
  baseline magnitude, effective event duration -- plus an explicit,
  prior-based mass/distance estimate (assumed relative proper motion and
  source/lens distance distributions) propagated through the same
  posterior, so the result is a full distribution of plausible lens
  masses rather than one number. The goal is to make the mass-distance
  degeneracy visible directly in the output, not hidden behind a point
  estimate.

## 2026-09-14 — session 2

### Built
- Derived physical quantities from the existing posterior samples, added to
  all three fit entry points (`mcmc_fit.py`, and both
  `run_ogle_only_diagnostic()`/`run_joint_fit()` in `mcmc_fit_binary.py`):
  `A_max` (peak magnification), `t_eff` (effective timescale, `u0*tE`),
  plus `blend_fraction`/`m_source` wherever `f_source`/`f_blend` exist (not
  in the 3-param joint fit, which only has t0/u0/tE).
- `estimate_mass()` (`mcmc_fit.py`): a prior-based lens mass estimate.
  Pairs each posterior `tE` sample with one Monte Carlo draw from assumed
  priors on relative proper motion (log-normal, median 4 mas/yr) and lens
  distance (uniform over 0.1-8 kpc, source fixed at the standard 8 kpc
  bulge distance), via `theta_E = tE*mu_rel`, `M = theta_E^2/(kappa*pi_rel)`.
  Produces a full `M_lens` *distribution* per fit, not a point estimate --
  this directly answers session 1's central open question. Flagged with a
  `ponytail:` comment: the uniform-D_L/fixed-D_S prior is a naive
  line-of-sight prior, not a real Galactic density model; upgrade path is a
  disk/bulge-weighted prior (e.g. Han & Gould 2003) if the mass
  distribution's shape needs to be quantitatively trustworthy rather than
  illustrative.
- Persistent, human-readable output for every fit (previously stdout-only):
  `save_summary()` (`mcmc_fit.py`, shared across all three fit functions)
  writes `data/processed/{name}_fit_summary.dat` -- fixed-width-aligned
  `param p16 p50 p84` rows for every raw + derived quantity, regenerated
  each run, following the existing `data/processed/` convention.
- `plot_histograms()` (`mcmc_fit.py`, also shared): a full histogram grid
  per fit, one panel per raw + derived quantity, saved to new
  `hist_plots/{name}.png`. Auto-switches to log-spaced bins/log x-axis for
  any strictly-positive quantity with >100x dynamic range (needed for
  `M_lens`, whose prior gives it a long tail as drawn `D_L` approaches
  `D_S` and `pi_rel -> 0`) -- a first version with linear bins crushed that
  panel into one unreadable bin near zero.

### Learned & open questions
- Lens mass estimates: O-05-BLG086 ~1.29 (+6.50/-1.08) Msun;
  O-03-BLG235 ogle-only ~0.28 (+1.47/-0.24) Msun;
  O-03-BLG235 joint ~0.25 (+1.26/-0.21) Msun. The order-of-magnitude,
  strongly asymmetric spread is dominated by the assumed mu_rel/D_L
  priors, not by how well tE itself is constrained -- i.e. the
  mass-distance degeneracy is now visible directly in the output, which
  was the actual point of this step.
- Checked every fit's full posterior (raw + derived, via the new histogram
  grids) for hidden multi-modality that a 16/50/84 summary alone could
  mask -- none found in any of the three fits, including
  `run_ogle_only_diagnostic()`'s known-wrong single-lens fit to a real
  binary-lens event. That fit's posterior looks just as clean and
  unimodal as the correct ones; its wrongness is only visible by comparing
  against MOA's independent data, not from its own posterior's shape.
  Reinforces (doesn't just repeat) session 1's finding that neither
  chi2/dof nor posterior shape can flag this kind of model
  misspecification on their own.

### Next session
- Confirmed via `/grill-me`: build a real PSPL-vs-2L1S (binary-lens) model
  comparison for O-03-BLG235, producing a statistically grounded verdict
  rather than a residual eyeball check -- needed as reusable groundwork
  for future brown-dwarf population work, not just this one event.
  - **Model**: point-source 2L1S only for now (no finite-source -- it'll
    underfit the exact caustic peak, accepted as a separate, explicitly
    deferred future step, matching `lc_models.py`'s own docstring).
  - **Implementation**: hand-rolled magnification via lens-equation
    root-finding (quintic polynomial + spurious-image filtering),
    alongside `trajectory`/`magnification`/`flux` in `lc_models.py` --
    chosen deliberately over reusing an existing library (e.g.
    MulensModel, which this project's raw data already comes from) for
    the learning value, despite the real risk that a subtle root-finding
    bug would silently corrupt the comparison. Validated two ways before
    it's trusted: (1) internal limiting-case checks -- `q->0` recovers
    the existing PSPL magnification, image count matches the known
    3-or-5 invariant, magnification stays finite/positive off-caustic;
    (2) a one-time offline cross-check against MulensModel at a handful
    of parameter combinations (including near-caustic) as a trusted
    oracle only, not a pipeline dependency.
  - **Fitting strategy**: small multi-start over qualitatively distinct
    topologies (close/resonant/wide binary regimes) for `(s, q, alpha)`,
    Nelder-Mead refinement at each, best chi2 wins. A full systematic
    grid search is deferred future work. The published Bond et al. 2004
    solution is used only as a sanity check the converged fit should
    land near -- never assumed correct or hardcoded in.
  - **Data**: the 2L1S search runs against the existing PSPL-calibrated
    `data/processed/O-03-BLG235_*_magnification.dat` (6-parameter fit,
    same architecture as today's `run_joint_fit()`). One confirmatory
    flux-space re-fit at the converged solution (no multi-start needed
    there) empirically measures whether `fs`/`fb` actually shift from
    the PSPL calibration -- quantifying, not just flagging, the bias
    from calibrating with the wrong (PSPL) trajectory shape.
  - **Verdict statistic**: BIC (`chi2 + k*ln(N)`, N~1535 combined OGLE+
    MOA points), `deltaBIC > 10` read as decisive (Kass & Raftery). If
    `deltaBIC` comes out only marginally under that threshold, that's
    the documented trigger to escalate to a real Bayes factor via nested
    sampling (e.g. `dynesty`) rather than accept an ambiguous call --
    logged as future work, not built now.
  - **Pipeline validation**: also run the same comparison against
    O-05-BLG086 (known single-lens) as a negative control -- not
    trustworthy as a classifier until confirmed not to falsely flag a
    genuine single-lens event, not just confirmed to catch the one
    binary-lens case already in hand.
  - **Deferred future work, explicitly logged rather than dropped**: a
    full systematic (s,q) grid search; a from-scratch flux-space 2L1S
    calibration (instead of reusing the PSPL-calibrated data); a real
    Bayes-factor comparison via nested sampling; finite-source effects.
  - **Collaboration mode for this build**: user writes the implementation
    directly; Claude's role is to guide/sequence/review (ponytail active
    throughout) rather than write the code, per explicit request.

## 2026-09-14 — session 3

### Built
- 2L1S (point-source binary-lens) magnification implemented in
  `lc_models.py`: `binary_trajectory`, `lens_position`,
  `_quintic_coefficients`, `binary_images`, `binary_magnification`.
  Built across a mid-session collaboration-mode change: user wrote
  `binary_trajectory`/`lens_position`; the quintic/root-finding/
  magnification core was implemented by Claude directly (an explicit,
  scoped override of session 2's "user writes, Claude guides" mode)
  after briefly considering and then reversing a switch to an existing
  package (e.g. MulensModel) via `/grill-me` -- net decision: keep
  hand-rolling the model, Claude takes over this one piece.
- Quintic polynomial coefficients derived symbolically with `sympy`
  rather than hand-transcribed from Witt & Mao (1995), to remove
  transcription-error risk; the derivation (`derive_binary_quintic.py`)
  ships alongside the generated coefficients for auditability. `sympy`
  is a one-time dev tool, not a project dependency.
- Validated `binary_images`/`binary_magnification` three ways before
  trusting them: `q->0` recovers the existing PSPL `magnification()` to
  ~2e-8 relative error; image count matches the known 3-or-5 invariant
  across 300 random `(s,q,zeta)` combinations with zero violations;
  magnification stays finite and >=1 off-caustic across three
  topologies.
- Cross-checked against MulensModel (`cross_check_mulensmodel.py`, a
  one-time oracle check, not a project dependency) across 6 `(s,q)`
  topologies (close/resonant/wide x two mass ratios) x far-field/
  near-caustic points: worst-case relative difference 1.4e-9 after
  fixing a coordinate-convention bug in the *cross-check script itself*
  (see Learned).
- Started `fit_2l1s.py`: a 6-parameter `(t0,u0,tE,alpha,s,q)` fit
  against the existing PSPL-calibrated combined OGLE+MOA magnification
  data, multi-started only over `(s,q,alpha)` (seeded from the PSPL
  joint fit's posterior median for `t0,u0,tE`) across close/resonant/
  wide topologies and four approach angles, parallelized across seeds
  with `ProcessPoolExecutor`, two-stage tolerance (loose for the 24-seed
  exploratory pass, tight for the final refit of the winner). Built
  with Claude back in the session-2 "user writes, Claude reviews" mode,
  via iterative bug-fixing.

### Learned & open questions
- A cross-check against a second, independent implementation isn't
  automatically trustworthy just because it's "the trusted oracle" --
  it needs its own convention audit. The first MulensModel comparison
  pass showed 1-6% disagreement far from caustics and up to ~250x
  disagreement near them, which looked like a real bug in
  `binary_magnification`; it was actually a coordinate-convention bug
  in the comparison script (assumed `alpha=0` meant no rotation, but
  MulensModel's own docs note its `alpha` is shifted 180 deg from the
  convention it otherwise follows -- confirmed empirically, not just
  trusted from the docstring). Same *category* of failure as session
  1's u0-sign bug: a wrong-but-plausible result that superficially
  looks like the thing you were testing for.
- Real bugs hit and fixed one-by-one while building `fit_2l1s.py`'s
  multi-start plumbing: `np.concatenate` called with two positional
  args instead of a list; `binary_magnification` called missing `s,q`;
  a closure-based `chi2`/`_fit_one_seed` that `ProcessPoolExecutor`
  can't pickle (functions handed to worker processes must be defined at
  module scope, not nested); a seed-shape mismatch (`alpha, s, q =
  seed` against a 6-element seed); `min(results, key=...)` misused to
  unpack a single `OptimizeResult` as if it were a `(chi2, theta)`
  tuple (`OptimizeResult` is dict-like, not positionally indexable).
  None were physics bugs -- `binary_magnification` itself was already
  independently validated before this file existed.
- `binary_magnification` is expensive: it root-finds per data point
  (not vectorizable across time samples), so a single tight-tolerance
  Nelder-Mead run took ~3m13s standalone. The planned 24-seed
  multi-start grid needed both parallelization (`ProcessPoolExecutor`,
  one process per seed) and a two-stage tolerance (loose while
  searching for the right basin, tight only on the eventual winner) to
  stay tractable at all.
- The multi-start run's slowness was diagnosed by attaching `py-spy`
  (read-only, no interruption) to the live process rather than guessing:
  the parallel multi-start phase itself had already finished in a few
  minutes (winning seed: chi2~2139 in 647 iterations), and the process
  was stuck for 35+ minutes entirely inside the *final* refit's
  `xatol=fatol=1e-8` Nelder-Mead call -- 3798 iterations / 28,749
  function evaluations spent shaving chi2 from 2139.2092354 to
  2139.2092229, an utterly negligible improvement. Root cause: 1e-8 is
  far tighter than a 6-parameter, expensive-per-call objective needs.
  Killed the run; `fit_2l1s.py`'s final-refit tolerance loosened to
  1e-6. The near-converged parameters pulled from the live process were
  promising -- `s~0.780, q~0.00246, alpha~1.273` -- a small, planet-like
  mass ratio, unlike the single-start run's `q~0.103`.
- A single, non-multi-started Nelder-Mead run from one `(alpha=0,
  s=1.0, q=0.1)` guess converged to `chi2~18000` (double-digit
  chi2/dof against ~1500 combined points) with `s,q` barely moved from
  the seed -- read as "stuck in that seed's own basin" (the expected
  symptom motivating multi-start), not a sign `binary_magnification`
  itself is wrong, since that was independently confirmed via the
  MulensModel cross-check beforehand.

### Next session
- Confirmed via `/grill-me`: re-run the now-faster multi-start fit to
  get its actual final answer, sanity-check the converged `(s,q,alpha)`
  against Bond et al. 2004's published solution, then continue session
  2's already-agreed plan in order: the confirmatory flux-space re-fit
  (quantifying how much `fs`/`fb` shift once the true 2L1S trajectory
  replaces the PSPL one used to calibrate the data), the BIC verdict
  against the existing PSPL joint fit (`deltaBIC > 10` decisive), and
  the O-05-BLG086 negative control.
- Also add a caustic-crossing close-up plot (zoomed on the entry/exit,
  like Bond et al. 2004's Fig. 2) into the regular pipeline, not just a
  one-off diagnostic.

## 2026-09-15 — session 4

### Built
- Re-ran the multi-start fit with progressively wider `q`/`alpha` grids
  (24 -> 36 -> 72 -> 32 seeds, `alpha` down to 22.5 deg spacing) -- every
  run converged to the same `chi2=2139-2161` basin regardless of grid
  density, never the caustic-crossing solution.
- Resolved the `alpha`-vs-Bond et al.'s `phi` convention empirically
  (no MulensModel-style 180 deg offset): plugging their raw published
  values straight into `binary_trajectory`/`binary_magnification`
  reproduces their reported caustic entry/exit days (2835, 2842) to
  within 0.05-0.2 days, and visually matches the real light curve's
  spike timing -- confirming the true solution really does sit near
  their parameters, and that the multi-start's repeated failure is a
  search problem, not a data, convention, or model problem.
- Cross-checked with an independent full fit (not just point evaluations):
  `cross_check_mulensmodel_fit.py` runs MulensModel's own optimizer over
  the same seed grid -- it converged to the *identical* wrong basin
  (matching chi2 and parameters to 5 decimals, `alpha` differing by
  exactly MulensModel's documented 180 deg offset), ruling out an
  implementation bug definitively.
- `lc_models.py`'s `binary_images`/`binary_magnification` rewritten to
  batch the per-point root-finding into one call via a batched
  companion-matrix eigensolve (`torch.linalg.eigvals`, CUDA if
  available else CPU) instead of looping `np.roots` per point --
  requested for faster diagnostic iteration. Validated against the
  pre-rewrite implementation (agrees to ~1e-9 on a realistic batch,
  identical q->0 error, and actually 4/300 fewer image-count-invariant
  violations on the same random draws) and against the independent
  MulensModel oracle (1.73e-9 worst-case, matching the original's
  1.4e-9). ~7x faster per chi2 call on CPU alone (69ms -> 9.7ms for
  1535 points); real GPU benefit unverified -- this sandbox has no
  CUDA device. New `torch` dependency; `requirements.txt` added via
  `pip freeze` (hand-filtered to drop a sandbox-only stray package and
  re-pin `torch` off its CPU-only build string).
- `zoom_utils.find_zoom_window` reworked from a raw-amplitude threshold
  (fraction of the single largest excess point) to a significance cut
  (`excess >= sigma_threshold * error`, default 5sigma) -- the old
  version had no stable threshold and could balloon from a 30-day
  window to the entire multi-year dataset on a small parameter change,
  because MOA's per-point errors vary too much for a fixed amplitude
  fraction to separate real signal from baseline noise. Fixed at all
  four call sites.
- Added `lc_models.caustic_curve(s, q)`: traces the source-plane caustic
  by solving the critical-curve quartic (`np.convolve`-built
  coefficients, no conjugate to clear so no symbolic derivation needed)
  and mapping through the lens equation. `fit_2l1s.py`'s `plot_fit` now
  has a third panel plotting it against the source trajectory, making
  "does this fit actually cross the caustic" a visual check instead of
  an ad hoc image-count-transition query.
- Built `mcmc_fit_2l1s.py`: emcee exploration of the full 2L1S parameter
  space (48 walkers, 1500 steps) as an alternative to grid multi-start,
  walkers initialized from broad priors (log-uniform `s`/`q` across ~4
  decades, full-circle `alpha`) rather than a handful of seed points.

### Learned & open questions
- The caustic-panel check caught a fit that looked deceptively good: a
  multi-start result with `chi2=2046` (a new best at the time) whose
  zoomed light curve tracked the data's general shape and had a sharp
  spike right at the single most extreme MOA outlier -- but the image
  count along its trajectory never left 3 (no 3->5 transition), meaning
  it was a near-miss cusp approach, not a real caustic crossing. Same
  category of trap as session 1/2's chi2-can't-detect-wrongness finding,
  now caught by a geometric check instead of an external reference.
- The wrong basin (`alpha~73 deg`) that every multi-start run keeps
  finding is not just easier to seed into than the correct one
  (`alpha~224 deg`) -- it may have a genuinely larger basin of
  attraction. `mcmc_fit_2l1s.py`'s broad-prior run landed there too as
  its single best sample, plus found a second, *more densely populated*
  mode near `alpha~172 deg, s~1.55` that wasn't even on the multi-start
  grid's radar. The corner plot shows scattered, disconnected point
  clusters rather than one well-mixed posterior -- 1500 steps of plain
  `emcee` likely isn't enough to mix across a landscape this rugged, and
  a small bump near `alpha~229 deg` (close to the confirmed-correct 224)
  is visible in the histogram but unquantified -- the raw chain wasn't
  saved, only the corner plot and single best sample.
- The 2L1S PSPL-vs-model-comparison plan from session 2 (flux-space
  re-fit, BIC verdict, O-05-BLG086 negative control) is still blocked on
  actually finding the true caustic-crossing solution -- not yet reached.
- A tight Nelder-Mead refit seeded exactly at Bond et al.'s converted
  parameters (`alpha=223.8 deg`, the confirmed-correct region) barely
  moved in `alpha` (converged to 225.89 deg) but `q` collapsed to
  `0.00001` and `chi2=2305.82` -- worse than the familiar wrong basin.
  Refining *against our own PSPL-calibrated data* pulls even a
  correctly-seeded caustic solution toward degenerating back to q->0
  (single-lens) rather than sharpening into a real binary fit. Concrete
  evidence for the calibration-bias question the session 2 flux-space
  re-fit step already exists to quantify -- our data's own calibration
  may not actually preserve enough of the caustic amplitude to reward
  keeping q away from zero.

### Next session
- User is restructuring the codebase and will refresh CLAUDE.md
  themselves once that's done -- no goals confirmed via `/grill-me` this
  entry; pick up from here once that's finished. Open threads to return
  to: save the MCMC chain and quantify the `alpha~229 deg` bump, or
  switch to a sampler built for multimodal posteriors (e.g. parallel
  tempering) instead of plain `emcee`; then resume session 2's blocked
  comparison plan once a genuine caustic-crossing fit is in hand.

## 2026-09-15 — session 5

### Built
- Confirmed, with hard numbers rather than the standing suspicion from
  session 4, that O-03-BLG235's frozen PSPL-based flux calibration
  (`preprocess_binary_data.py`) is the actual reason every 2L1S search
  (multi-start, MulensModel's own optimizer, `emcee`) has kept landing in
  the wrong basin. Pulled Bond et al. 2004's real Table 1 parameters
  directly from the paper (arXiv:astro-ph/0404309: `t0=2848.06, u0=0.133,
  tE=61.5, alpha=223.8deg, s=1.120, q=0.0039`) and evaluated chi2 against
  them: 31,982 using the frozen calibration vs. 1,953 once `fs_ogle`/
  `fb_ogle`/`fs_moa` are re-solved (closed-form weighted least squares)
  against Bond's real trajectory instead -- right in the ballpark of
  their own reported 1390.49. The frozen values were off by ~40%+ on
  both flux scales, and `fb_ogle` even had the wrong sign. A fix (profile
  `fs`/`fb` analytically per trial instead of freezing them from a
  one-time PSPL point estimate) was designed and the user selected it
  when asked, but then deferred actually implementing it this session --
  not yet applied.
- Added `--dataset` to `mcmc_fit_binary.py` (default `O-03-BLG235`,
  unchanged from before), backed by a small `DATASETS` dict keyed by
  short name (raw OGLE filename + dataset-specific `u0`/`tE` guesses for
  `run_ogle_only_diagnostic()`, kept per-dataset so a second entry can't
  silently reproduce session 1's u0-sign bug).
- Looked up and onboarded a new event: MOA-2019-BLG-008 (Bachelet et al.
  2022, arXiv:2205.07522) -- a real ~30 Jupiter-mass object at the
  planet/brown-dwarf boundary, directly on this project's central theme.
  Its raw multi-survey photometry (`data/MOA-2019-BLG-008L.dat`) has 12
  source/site codes across 6 bands (MOA, OGLE, 4 KMTNet site+chip
  combos, 5 LCO codes) -- far beyond the existing 2-instrument
  architecture, so scoped down to just its KMT I-band subset for a first
  pass (single instrument, so no cross-survey calibration is needed at
  all). New `scratch/fit_2l1s_moa19008.py`: multi-start 2L1S fit against
  that subset, reusing the same analytically-profiled-fs/fb approach
  designed for the O-03-BLG235 fix above. Added `M-19-BLG008` to
  `dataset_names.txt`.

### Learned & open questions
- The session's central result is that session 4's "it's a search
  problem, not a data/convention/model problem" conclusion was itself
  wrong -- it's a calibration bug, just one that happened to also
  produce a real-looking wrong basin every search kept re-finding. The
  tell that finally forced checking it with real numbers (rather than
  leaving it as a documented hunch): seeding a refit exactly at the
  *known-correct* answer scored worse, not better.
- `fit_2l1s_moa19008.py`'s first run: chi2/dof ~100-350 across every
  multi-start seed, and identically bad even for a trivial 3-parameter
  PSPL pre-fit regardless of `alpha`/`s`/`q` -- suspicious enough
  (uniformly bad regardless of the one thing varying between seeds) to
  investigate rather than accept as "just a hard event." Root cause,
  confirmed model-independently: a flat-line fit (no lensing model at
  all) to the baseline region alone gives chi2/dof=2441, because the raw
  KMT `mag_err` column (median 0.006 mag) understates the real
  point-to-point scatter (~0.1-0.2 mag, robust-vs-plain estimate) by
  roughly 16-49x. This is a known property of raw KMTNet/pySIS pipeline
  photometry -- every published microlensing analysis rescales error
  bars (typically to baseline chi2/dof~1) before fitting. A smaller,
  secondary effect was also found and ruled out as the dominant cause:
  the 6 different KMT site+chip codes have ~0.08 mag baseline offsets
  from each other, dwarfed by the error-underestimation issue.
- Both findings this session share a pattern worth remembering before
  the next debugging session: a catastrophically bad chi2 can come
  entirely from something upstream of the physical model (flux
  calibration; error-bar normalization) rather than indict the model or
  the search algorithm.
- Killed the MOA-2019-BLG-008 multi-start run partway through (stuck on
  one slow seed) once the error-bar finding made its result moot --
  no point letting a fit run against data whose error bars are known
  wrong.

### Next session
- Confirmed via `/grill-me`: chase session 4's still-open
  `alpha~229 deg` MCMC bump next, ahead of either calibration fix above.
  Scope is deliberately capped at two steps -- add persistence
  (`np.savez` of `samples`/`log_probs`) to `mcmc_fit_2l1s.py`'s
  `run_mcmc()`, re-run the same 48-walker/1500-step/seed=42 job, then
  inspect the `alpha` marginal (mode population, competitive log-prob)
  -- and stop there; escalating to a multimodal-aware sampler (parallel
  tempering, nested sampling) is explicitly deferred until that
  inspection actually shows a real, separable, poorly-mixed mode
  justifying it. Collaboration mode for this specific task: Claude
  implements it directly, not the user. The O-03-BLG235 calibration fix
  and MOA-2019-BLG-008's error-bar rescaling remain open but
  deprioritized behind this.

## 2026-09-18 — session 6

### Built
- Applied the O-03-BLG235 flux-calibration fix designed in session 5:
  `fit_2l1s.py`'s `chi2()` now profiles `fs_ogle`/`fb_ogle`/`fs_moa`
  analytically per trial via closed-form weighted least squares
  (`profile_flux()`/`_profile_fs_moa()`) against raw flux
  (`lc_models.mag_to_flux()`, `preprocess_binary_data.load_raw()` factored
  out for reuse), instead of the old frozen one-time PSPL calibration.
  Validated: chi2 at Bond et al. 2004's real published parameters now comes
  out to 1952.90, matching session 5's hand-derived estimate (~1,953)
  almost exactly.
- Added the persistence to `mcmc_fit_2l1s.py`'s `run_mcmc()` confirmed at
  the end of session 5 (`np.savez` of `samples`/`log_probs`), then re-ran
  the joint 2L1S MCMC under the fixed calibration and inspected the
  `alpha`/`t0` marginals quantitatively rather than by eye: confirmed the
  chain is severely poorly-mixed -- a 2068-sample-populated `t0` bin is
  still 106 log-units less probable than the true best sample sitting in a
  258-sample bin; a further 494-sample cluster is 163-169 log-units worse.
  Bar height in these histograms tracks walker traffic, not posterior
  probability.
- Via `/grill-me`: scoped and built a MOA-only mode as a
  calibration-ambiguity-free control on the joint fit
  (`chi2(theta, use_ogle=False)`, `run_fit_moa_only()`,
  `run_mcmc_moa_only()`), mirroring `mcmc_fit_binary.py`'s existing
  `run_joint_fit()`/`run_ogle_only_diagnostic()` split rather than
  duplicating scripts. Ran the full controlled comparison -- joint vs.
  MOA-only x multi-start vs. MCMC (4 searches) -- plus a tight Nelder-Mead
  refit of the joint MCMC's best sample, checking every result against the
  existing image-count (3->5 transition) caustic-crossing test rather than
  trusting chi2 alone.
- Fixed a real fork-after-threading deadlock: `fit_2l1s.py`'s multi-start
  `ProcessPoolExecutor` used the default fork context; running `run_fit()`
  then `run_fit_moa_only()` back to back left `torch`'s thread pool holding
  a lock every worker in the second pool then waited on forever. Confirmed
  via `/proc/<pid>/wchan` showing `futex_do_wait` on all workers at 0% CPU
  for over an hour -- genuinely stuck, not just slow -- before fixing by
  switching to the spawn context, matching `mcmc_fit_2l1s.py`'s existing
  precedent (which already carried a comment warning about exactly this
  class of bug).
- Fixed a real plotting bug: the auto-zoomed panel's y-limits were sized
  from the data points alone, not the fitted model curve, so a narrow model
  spike between data points could get visually clipped. Fixed in both
  `zoom_utils.plot_fit_panels` and `fit_2l1s.py`'s own panel loop.
- Reworked `mcmc_fit.save_corner()` (shared by every fit script) to use
  smoothed, `fill_contours`-based gradient shading instead of raw scatter
  points plus a flat "hide the center" block -- applies project-wide.
- Built `scratch/compare_2l1s_fits.py`: a one-off comparison figure
  overlaying every 2L1S candidate found this session (both search modes x
  both instrument scopes, plus Bond et al.'s published solution) --
  light-curve overlay (event-season + auto-zoomed peak, y-axis capped at a
  multiple of the main hump's peak rather than stretching to fit narrow
  caustic spikes) plus a shared-color, zeta=0-centered caustic-geometry
  inset.
- Began, then parked, an HPC path for a wider multi-start search: diagnosed
  an `sshfs` login-username mismatch (not an SSH-key problem as first
  suspected), started scoping a SLURM array-job approach before deferring
  it to run locally instead.

### Learned & open questions
- The central result this session: unfreezing the flux calibration fixed
  the bug session 5 found, but it also made non-physical "near-miss cusp"
  trajectories *more* attractive to chi2 minimization than before -- 3 of 4
  independent searches (joint multi-start, both MOA-only searches)
  converged to solutions that never cross the caustic yet score
  numerically better than Bond et al.'s own published parameters. Only the
  joint MCMC (then refined) found a real crossing.
- MOA-only, despite being calibration-ambiguity-free by construction
  (`fs_moa` is provably identical whether solved jointly or alone), did not
  independently reproduce the joint fit's correct answer in either search
  mode -- inconclusive on whether that's a remaining calibration issue or
  just search inadequacy (weak seed grid, already-known MCMC mixing
  problems); leans toward the latter given `fs_moa`'s proven identity.
- Widening the multi-start seed grid from 16 to 128 seeds (user's own edit,
  `s` in 4 values x `q` in 2 values x 16 `alpha`s) did not change the
  answer at all -- identical chi2=1909.02 near-miss basin found both times,
  reinforcing that this specific wrong basin has an unusually large basin
  of attraction, not just an unlucky seed gap.
- A user-edited linear `s` prior (0.7-1.8, replacing log-uniform) initially
  still used `log`/`exp` in both `log_prior` and `sample_prior` -- caught
  before running (would have silently restricted `s` to (2.01, 6.05),
  excluding every physically plausible value found this session). Once
  fixed, the resulting MCMC run landed on yet another different
  non-crossing near-miss (`alpha`~221deg, `s`=1.624, chi2=2142.58) rather
  than rediscovering the known-good ~209deg solution -- another data point
  for the search-inadequacy read above.
- The current best validated 2L1S solution for O-03-BLG235: chi2=1825.35,
  t0=2847.57, u0=0.094, tE=82.55, alpha~209.2deg, s=1.085, q=0.0062 (joint
  MCMC best sample, tight-refined) -- better than Bond et al.'s own chi2
  (1952.9) and a genuine caustic crossing, but `alpha` is still ~15deg off
  Bond's 223.8deg, an open discrepancy not yet chased down.

### Next session
- No goals confirmed via `/grill-me` this entry (explicitly deferred to
  next time) -- open threads to pick up from:
  - The near-miss-artifact problem: either build the image-count/
    caustic-crossing check directly into the search (reject/penalize
    non-crossing trials) rather than only catching it after the fact,
    and/or escalate to a multimodal-aware sampler (parallel tempering /
    nested sampling) -- both flagged as options, neither chosen yet.
  - MOA-only still hasn't independently confirmed the joint fit's ~209deg
    solution in either search mode -- worth another attempt once the above
    is addressed.
  - The ~15deg `alpha` gap between our best solution and Bond et al.'s
    published value is unexplained.
  - HPC path parked mid-diagnosis: the `sshfs` username mismatch likely
    needs a `User` line in `~/.ssh/config` or an explicit `user@host` in
    the mount command; SLURM script shape (array-per-seed vs. multi-node
    MPI-pool vs. bare scaffold) not yet decided.
  - MOA-2019-BLG-008's KMT error-bar rescaling remains open and
    deprioritized, untouched since session 5.

## 2026-09-21 — session 7

### Built
- Via `/grill-me`: scoped a new project direction after the user found the
  existing PSPL fits weren't fitting the data well. Two changes planned
  across *every* PSPL-based fit (`mcmc_fit.py`, both functions in
  `mcmc_fit_binary.py`, `preprocess_binary_data.py`'s `fit_joint_pspl()`
  calibration fit -- not the `scratch/` 2L1S track): add annual parallax
  (Gould 2004 geocentric `piE_N`/`piE_E`, via `astropy`), then replace the
  Gaussian likelihood with a Student-t likelihood (`scale` and `dof` both
  fit freely). Both replace the existing model outright, no flag/toggle.
  O-05-BLG086 is the proving ground; parallax first, then the likelihood
  change. See CLAUDE.md's new "Annual parallax + robust (Student-t)
  likelihood for PSPL fits" section for the full plan.
- A residual diagnostic on the current (pre-parallax) O-05-BLG086 PSPL fit
  motivated the Student-t choice over Huber/sigma-clipping: chi2/dof=2.14,
  standardized-residual std=1.46 (errors running ~46% too tight), only
  moderate excess kurtosis (1.23), Student-t MLE dof~6 -- a globally
  heavier-than-Gaussian error distribution, not a small distinct outlier
  population. Several of the largest residuals cluster in specific time
  windows rather than scattering randomly, consistent with unmodeled
  physics (parallax) rather than bad photometry.
- Gathered target coordinates for the parallax calculation (O-05-BLG086:
  RA 18h04m45.70s / Dec -26d59m15.5s, OGLE-III EWS alert page, field
  BLG234.6; O-03-BLG235: RA 18h05m16.35s / Dec -28d53m42.0s, Bond et al.
  2004 / NASA Exoplanet Archive) and the Gould (2004) `t0_par` convention
  (fixed at each dataset's preliminary non-parallax best-fit `t0`, not
  jointly fit).
- Built Step 1 of the parallax implementation:
  `lc_models.sun_earth_projection(time, ra_str, dec_str, t0_par)` --
  Earth's sky-projected position relative to the Sun (AU), via astropy's
  `get_body_barycentric_posvel` (analytic position *and* velocity, no
  finite-differencing), projected onto the target's North/East
  tangent-plane basis, with the constant-velocity part at `t0_par`
  subtracted out (already degenerate with (t0, u0, tE); only the
  curvature signal is new information). `astropy` added as a new pipeline
  dependency.
- Got `scratch/scratchpad.ipynb` running against the project's own
  `.venv` in VSCode (`ipykernel` installed, kernel selected via
  Cmd+Shift+G to work around the native file-picker hiding dotfiles), for
  interactive development of the parallax code. `%load_ext autoreload` +
  `%autoreload 2` set up so edits to `lc_models.py` take effect without a
  kernel restart.
- Pruned `requirements.txt` back to pipeline-only dependencies -- a
  `pip freeze`-style regeneration during the session had pulled in the
  full notebook/dev toolchain (`ipykernel`, `jupyter_client`, `ipython`,
  `debugpy`, etc.) alongside `astropy`, inconsistent with this project's
  existing convention of keeping dev-only deps out of the main
  requirements file (mirrors how `MulensModel`/`sympy` stay scoped to
  `scratch/`). `astropy`'s own real runtime deps (`astropy-iers-data`,
  `pyerfa`) were kept; `ipykernel` etc. stay installed locally but
  untracked, same treatment as the scratch-only libraries.

### Learned & open questions
- Real, previously-hit-pattern bugs caught and fixed while building
  `sun_earth_projection()`: a `SkyCoord` can't be unpacked as
  `ra, dec = SkyCoord(...)`; `np.dot()` doesn't correctly project an
  astropy `CartesianRepresentation` time series onto a fixed direction
  (needs explicit x/y/z component combination -- pulled into a shared
  `_project()` helper rather than repeating it six times); a `TimeDelta`
  stripped to `.value` before multiplying against a velocity `Quantity`
  silently drops its unit tag, producing a `UnitConversionError` several
  lines later rather than failing at the actual mistake.
- A more serious near-miss: RA/Dec for O-05-BLG086 initially copied from
  Wikipedia (17h54m19.2s / -30d22m38s) differed from the OGLE-III EWS
  alert-page value by ~3 degrees in both RA and Dec -- caught by
  comparing against the coordinates gathered earlier in the session,
  before it propagated into any fit. Another wrong-but-plausible-looking
  input that wouldn't have thrown an error on its own.
- Local dev machine hit an SSL certificate verification failure running
  `download_data.py` under Homebrew's Python (missing local CA bundle) --
  unrelated to the script's own correctness; worked around with `curl`
  for this session, not a repo-level issue.

### Next session
- Confirmed via `/grill-me`: continue the parallax roadmap in order.
  - Step 2: wire `piE_N`/`piE_E` into `lc_models.trajectory()`/`flux()`/
    `magnitude()`.
  - Step 3 (non-optional per this session's plan): cross-check the new
    parallax trajectory against MulensModel's own parallax-enabled PSPL
    model to lock down the sign/unit convention, mirroring the existing
    `scratch/cross_check_mulensmodel.py` pattern used to validate 2L1S.
  - Step 4-5: wire into `mcmc_fit.py`'s MCMC (new params, priors, `p0`)
    and validate against real O-05-BLG086 data (does chi2/dof actually
    improve? is `piE` well-constrained or prior-dominated noise?).
  - Step 6: propagate the same trajectory change into
    `mcmc_fit_binary.py`/`preprocess_binary_data.py` for O-03-BLG235.
  - Robust (Student-t) weighting is planned after all of the above.

## 2026-09-22 — session 8

### Built
- Continued the parallax roadmap in order. Step 2 (wire `piE_N`/`piE_E`
  into `lc_models.py`'s `trajectory`/`flux`/`magnitude`, plus
  `plain_flux`/`plain_magnitude` for the `t0_par` bootstrap) was written by
  the user directly, per this project's "user writes, Claude reviews" mode
  (Claude's own first attempt was reverted at the user's request early in
  the session, once the convention was reasserted). Claude found and fixed
  two incidental bugs while reviewing: `_project()`'s `.radians` -> `.radian`
  typo, and `sun_earth_projection()` returning astropy `Quantity` objects
  instead of plain floats (needed since `piE_N`/`piE_E` are conventionally
  bare AU^-1 numbers, matching MulensModel's own convention).
- Step 3 (non-optional cross-check): built
  `scratch/cross_check_mulensmodel_parallax.py`, testing all 8 combinations
  of (heliocentric vs. bare-barycentric Earth position) x (`delta_s`'s own
  sign) x (`delta_beta`'s combination sign) against MulensModel's own
  parallax model, rather than guessing. Needed two real, simultaneous sign
  fixes (`sun_earth_projection()`'s overall sign; `trajectory()`'s
  `delta_beta` combination sign) to reach 6.8e-7 relative agreement --
  testing only the `delta_beta` sign alone first gave an ambiguous ~3%
  residual that didn't cleanly discriminate, because both bugs were
  present and partially masking each other.
- Steps 4-5: wired parallax into `mcmc_fit.py`'s real MCMC
  (`fit_parallax_pspl_mcmc()`, 9-param: 7 light-curve + `scale` + `dof`).
  A long iterative debugging pass surfaced and fixed a chain of distinct
  real bugs while wiring this up: missing `plain_flux`/`plain_magnitude`
  calls, an `args.state` typo, missing `delta_sN`/`delta_sE` passthrough,
  `curve_fit`'s `p0` including whole precomputed arrays as if they were
  scalar parameters, a hardcoded `ndim=5` left over from copy-paste, a
  `LABELS`-constant length mismatch between the plain and parallax fits, an
  `np.loadtxt` cache read that could never succeed on a mixed string/float
  file, and a `plot_fit_lc()` grid mismatch (`delta_sN`/`delta_sE` computed
  at the data's own time array, then reused against a different, denser
  plotting grid). Verified end to end on both the cache-hit and
  cache-miss code paths.
- Student-t robust likelihood swap done for O-05-BLG086 (session 7's other
  planned change): `fit_parallax_pspl_mcmc()`'s Gaussian log-likelihood
  replaced outright with a Student-t (`scipy.stats.t.logpdf`), 2 new free
  params `scale`/`dof`, no toggle.
- Real O-05-BLG086 result (both changes together): chi2/dof 2.14 -> 1.499;
  `piE_N`=0.27(+0.04/-0.04), `piE_E`=0.10(1) -- a real, well-constrained
  parallax detection; `scale`=1.08(5), `dof`=9(+5/-3) -- closer to Gaussian
  than the pre-parallax diagnostic's own dof~6 MLE, consistent with
  parallax explaining away real signal rather than the two changes fighting
  over the same residuals.
- Ran the `/improve-codebase-architecture` skill on the session's hot spot
  (`lc_models.py`/`mcmc_fit.py`), producing an HTML report of 5 deepening
  candidates. Grilled and implemented two: (1) `FitResult`, a
  `NamedTuple(best_fit, samples, labels)` with a `.column(name)` method,
  replacing the module-level `PLAIN_LABELS`/`PARALLAX_LABELS`/`LABELS`
  constants and every hand-indexed `samples[:, i]` -- the review's own audit
  found this pattern had already caused a live, reproducible `IndexError`
  in `mcmc_fit_binary.py` (`LABELS` grew from 7 to 9 items but that file's
  own samples array is still 5 columns); (2) `get_t0_par()`, replacing the
  inline `try/except` cache block -- fixes a real, previously-silent
  correctness bug where `t0_par` was computed one of two different ways
  (posterior median on a cache hit, `curve_fit` point estimate on a cache
  miss) depending on whether a file happened to exist. `mcmc_fit_binary.py`
  itself deliberately left untouched (already broken for the separate,
  deferred Step 6 reason).
- Repo-wide plotting convention pass (explicit user request, not part of
  the roadmap): every `errorbar()` call (14 across 7 files) now has
  `capsize` plus `markeredgewidth`/`capthick` matching `elinewidth`; every
  plot's `dpi` doubled (150->300, 300->600, 200->400 across 9 `savefig`
  calls).
- `plot_fit_lc()` gained a standardized-residual panel under each of its
  two light-curve panels (+-1 sigma translucent band, symmetric+inverted
  y-axis matching the panel above), plus a rotated marginal histogram
  sharing each residual panel's y-axis -- iterated through layout bugs
  (`tight_layout()` incompatible with the `sharey`-linked grid, causing
  title/label overlap; the light-curve panel spanning the full figure width
  while its residual panel below only spanned the left column, breaking
  date-axis alignment) before landing on a working `GridSpec` layout.
- `/graphify`: built once scoped to the whole Desktop (no path given),
  updated once after the parallax/Student-t work, then rebuilt from scratch
  scoped to just `microlensing/` per explicit request, since the graph had
  been living in `../graphify-out/` -- one level outside the project,
  which CLAUDE.md's own rule on outside-folder access flagged as needing
  the user's sign-off as a standing instruction. `graphify-out/` now lives
  inside `microlensing/`. The old Desktop-level `graphify-out/` was left in
  place, not deleted.

### Learned & open questions
- The 2L1S cross-check pattern (test the oracle comparison exhaustively
  rather than one hypothesis at a time) generalizes cleanly to parallax: a
  single-hypothesis test gave an ambiguous, inconclusive residual because
  two independent sign bugs were both present and partially canceling in
  some regimes. Only testing the full cross-product of candidates isolated
  both.
- Real design-pattern lesson from the architecture review: pairing a
  samples array with a separate "column labels" constant by convention
  (not enforced by any interface) is exactly the shape of bug that doesn't
  show up until a second consumer (`mcmc_fit_binary.py`) needs the same
  building block under slightly different conditions -- confirmed by this
  session's own live `IndexError`. Bundling data with its own labels in one
  object (`FitResult`) removes the failure mode structurally rather than
  adding a check on top of it.
- A second, quieter version of the same lesson: `t0_par` silently had two
  different estimators depending on which branch of a file-existence check
  ran -- no error, no test, just a slightly different downstream answer
  depending on incidental machine state. Silent-but-wrong is a worse
  failure mode than loud-and-wrong, harder to catch by inspection alone.
- `scale`~1.08/`dof`~9 (vs. the pre-parallax diagnostic's own
  scale~1.46-equivalent/dof~6) is a genuine cross-check that parallax and
  the Student-t correction aren't just two knobs fighting over the same
  residual pattern -- if they were, adding parallax wouldn't have changed
  what Student-t needed to compensate for.
- Known small issues, not yet scheduled: the old Desktop-level
  `graphify-out/` is superseded and undeleted; `requirements.txt` lists
  `sympy`/`networkx`, which CLAUDE.md says shouldn't be pipeline
  dependencies (and `networkx` isn't mentioned in any doc at all);
  `README.md`'s setup section claims "no requirements.txt yet" even though
  one exists with 27 pinned packages.

### Next session
- Confirmed via `/grill-me`-style consensus: Step 6 -- propagate both
  changes (annual parallax + Student-t) to O-03-BLG235
  (`mcmc_fit_binary.py`'s two functions and `preprocess_binary_data.py`'s
  `fit_joint_pspl()`), completing the roadmap CLAUDE.md's "Annual parallax
  + robust likelihood" section describes. The 2L1S search problem and
  MOA-2019-BLG-008's `mag_err` rescaling stay backlog, not scheduled.

## 2026-09-22 — session 9

### Built
- Completed session 8's confirmed goal (Step 6): propagated annual
  parallax + Student-t robust likelihood to O-03-BLG235, finishing
  CLAUDE.md's "Annual parallax + robust likelihood" roadmap for both
  datasets. Claude implemented this session (user requested it directly,
  a deliberate one-off exception to this repo's usual "user writes, Claude
  reviews" mode), with ponytail active per CLAUDE.md's rule 4.
  - `preprocess_binary_data.py`'s `fit_joint_pspl()`: added `piE_N`/`piE_E`
    to the 6-param calibration fit. `t0_par` bootstrapped by reusing the
    same function with `delta_sN`/`delta_sE` fixed at zero rather than
    writing a separate plain-fit function -- those arrays multiply
    `piE_N`/`piE_E` in `trajectory()`, so zeroing them collapses the
    parallax terms regardless of `piE_N`/`piE_E`'s value, an exact
    pre-parallax special case (the same trick `lc_models.plain_flux()`
    already used).
  - `mcmc_fit_binary.py`'s `run_ogle_only_diagnostic()`: replaced its own
    plain-PSPL fit + hand-rolled plot with a direct call to
    `mcmc_fit.fit_parallax_pspl_mcmc()`/`get_t0_par()`/`plot_fit_lc()` --
    turned out to be the exact same single-instrument magnitude-space shape
    O-05-BLG086 already solves, so this was a pure reuse, not new code.
  - `mcmc_fit_binary.py`'s `run_joint_fit()`: genuinely new code (no
    existing analog works in magnification space) -- added `piE_N`/`piE_E`
    and Student-t `scale`/`dof` on top of the existing `(t0, u0, tE)`
    Nelder-Mead-then-emcee fit.
  - Real result: joint fit chi2/dof 1.51; `dof`~5.7-6.3 in both new O-03-BLG235
    fits, consistent with O-05-BLG086's own heavier-than-Gaussian finding.
- User then asked where the residual plots/histograms were for O-03-BLG235
  -- `zoom_utils.plot_fit_panels()` had never gotten session 8's
  residual-panel treatment (only `mcmc_fit.plot_fit_lc()` had). First pass:
  promoted the two per-panel helpers (`_plot_residual_panel`/
  `_plot_residual_hist`) out of `mcmc_fit.py` and into `zoom_utils.py` as
  public, multi-series-capable functions, used by both `plot_fit_lc()` and
  the newly-upgraded `plot_fit_panels()` -- also needed `plot_fit_panels()`'s
  own GridSpec rework to match `plot_fit_lc()`'s 4-row layout. This first
  pass had a real bug, caught by the user (not by inspection): those helpers
  show *standardized* residuals (`(obs-model)/err`), where every point's
  error bar is hardcoded to 1 by construction -- correct for a single
  instrument, but on a panel mixing OGLE and MOA it made OGLE's real ~4x
  better photometric precision (verified: median `A_err` 0.080 vs. 0.324)
  invisible, since both instruments' points got the same-size error bar
  regardless. Fixed by giving `plot_fit_panels()` its own raw
  (non-standardized) residual panel instead -- `obs-model` in physical
  magnification units, each point keeping its own instrument's real error
  bar -- rather than forcing it through the shared standardized-residual
  helpers, which stayed as-is for `plot_fit_lc()`'s single-instrument case
  (see CLAUDE.md's updated "Shared plotting/MCMC helpers" note). The joint
  fit's zoomed residual panel still visibly shows the real caustic-crossing
  bump as an outlying spike, exactly the "known-incomplete PSPL model"
  signature CLAUDE.md already described from the raw overlay alone.
- Hit and fixed a real robustness bug while re-running: `fit_parallax_pspl_mcmc()`'s
  `curve_fit` call was hitting scipy's default `maxfev=1600` cap (200*(N+1)
  for its 7 params) on the OGLE-only diagnostic's deliberately marginal fit
  -- reproducible standalone, not a one-off flake. Fixed with an explicit
  `maxfev=10000`; no effect on O-05-BLG086's already-converging fit.

### Learned & open questions
- The "reuse a function with a degenerate/zeroed input to recover a simpler
  special case" trick (first used for `plain_flux()`) generalizes cleanly
  one level up: the same move worked for an entire *calibration fit*
  (`fit_joint_pspl()` with `delta_s=0`), not just a single model-evaluation
  function. Avoided writing and maintaining a second near-duplicate chi2.
- A repo-shape lesson, corrected mid-session: `plot_fit_lc()` and
  `plot_fit_panels()`'s residual panels *looked* like the same shape
  (scatter + errorbar + histogram beside a fit overlay) but weren't --
  single- vs. two-instrument wasn't the relevant axis; standardized vs. raw
  residuals was, and that distinction only became visible once two
  differently-precise instruments shared one panel. A pattern match on
  visual shape alone (session 8's helpers "looked reusable") isn't the same
  check as "does the abstraction hide something instrument-specific" --
  CLAUDE.md's existing "don't force an abstraction over a real difference"
  note existed for exactly this, but the difference wasn't obvious until a
  human looked at the actual output, not just the code.
- O-03-BLG235's joint fit shows a real discrepancy between its Nelder-Mead
  point estimate and MCMC posterior median for `piE_N`/`piE_E` (point
  ~0.05/-0.11 vs. posterior median ~0.68/-0.39) -- plausible given PSPL is
  a known-incomplete model for this real 2L1S event (unlike O-05-BLG086,
  where point estimate and posterior agreed closely), but not yet
  root-caused. Not treated as a bug this session since the model is already
  known-incomplete here, but flagged rather than silently accepted.
- The `curve_fit` `maxfev` failure was deterministic and reproducible given
  fixed inputs (not a flaky/random failure) -- worth remembering before
  assuming a re-run will "just work" the second time.
- Doc/dependency cleanup, done this session rather than deferred (user
  asked to knock it out immediately once raised): `requirements.txt`
  dropped `sympy`/`mpmath`/`networkx` -- `sympy` is only needed by the
  standalone `scratch/derive_binary_quintic.py` (already documented as
  needing its own throwaway venv, not this project's), `mpmath` was only
  there as `sympy`'s own dependency, and `networkx` isn't imported by any
  script in this repo at all (likely an artifact of `graphify`'s own setup
  in this venv, not a pipeline dependency). `README.md`'s stale "no
  requirements.txt yet" setup line replaced with `pip install -r
  requirements.txt`, matching CLAUDE.md's own documented command. The
  superseded Desktop-level `graphify-out/` flagged last session turned out
  to already be gone -- nothing left to do there.

### Next session
- Confirmed via `/grill-me`: extend annual parallax (`piE_N`/`piE_E`) *and*
  the Student-t robust likelihood into the 2L1S track
  (`scratch/fit_2l1s.py` + `scratch/mcmc_fit_2l1s.py`), explicitly crossing
  the boundary CLAUDE.md previously drew ("not the `scratch/` 2L1S code, a
  separate track") -- both changes now apply everywhere.
  - Both `fit_2l1s.py`'s multi-start Nelder-Mead point estimate *and*
    `mcmc_fit_2l1s.py`'s MCMC get `piE_N`/`piE_E` (not just the MCMC seeded
    from a non-parallax point estimate) -- decided this way specifically
    because the existing multi-start step exists to avoid false minima, and
    seeding an MCMC that includes 2 new free parameters from a point
    estimate that never saw them risked starting in the wrong basin.
  - Applies to both the joint (OGLE+MOA) fit and the MOA-only control fit
    (`run_fit_moa_only()`/`run_mcmc_moa_only()`) -- MOA-only exists
    specifically as an independent check on the joint fit, so it needs to
    stay comparable once the joint fit's model changes.
  - Explicit decision: add parallax (+ Student-t) on top of the *current*
    2L1S search as-is, accepting the existing "near-miss cusp solution"
    risk for now (still only catchable via the image-count check, not chi2
    alone) rather than also trying to fix the search's robustness in the
    same session -- keeps the two problems (new physics vs. search
    reliability) from getting conflated if something looks wrong
    afterward. Search-robustness stays a separate, still-open problem.
  - The "MOA-2019-BLG-008 mag_err rescaling" and "resume the 2L1S search
    problem" backlog items were both considered and explicitly deferred in
    favor of this -- still backlog, not scheduled.

## 2026-09-23 — session 10

### Built
- Completed session 9's confirmed goal: extended annual parallax
  (`piE_N`/`piE_E`) + Student-t robust likelihood into the 2L1S scratch
  track (`scratch/fit_2l1s.py`, `scratch/mcmc_fit_2l1s.py`), crossing the
  boundary CLAUDE.md previously drew around it. `lc_models.binary_trajectory()`
  gained `piE_N`/`piE_E`/`delta_sN`/`delta_sE` params, mirroring
  `trajectory()`'s own `delta_tau`/`delta_beta` math exactly, no
  flag/default. `fit_2l1s.py`'s `chi2()` now wraps a new `residuals()`
  (extracted, returns the raw per-point standardized-residual array);
  `mcmc_fit_2l1s.py`'s real MCMC adds `scale`/`dof` and a Student-t
  log-likelihood mirroring `mcmc_fit.fit_parallax_pspl_mcmc()`'s existing
  pattern (Gaussian chi2 for the point-estimate stage only, Student-t for
  the real posterior).
- User wrote most of this by hand per CLAUDE.md's usual mode; Claude's role
  was reviewing each iteration against a live run and catching bugs before
  they silently corrupted results -- six were caught this way, not by
  inspection alone: `residuals()` returning a bare tuple for the joint
  branch (crashed immediately), a pre-squared scalar for the MOA-only
  branch (chi2 silently squared again), unpacking its own theta in a
  different param order than every other call site used (silently swapped
  `s`/`q` with `piE_N`/`piE_E`), `plot_fit()`'s caustic-panel trajectory
  reusing a stale, wrong-length `delta_sN`/`delta_sE` against a freshly
  resampled plotting grid (shape-mismatch crash, fixed twice -- missed one
  call site the first pass), the Student-t log-likelihood keeping the old
  Gaussian `-0.5*` scaling factor and missing the `-log(scale)` Jacobian
  term after the switch, and a stale 6-item print-label list silently
  mislabeling `piE_N`/`piE_E`'s printed values as `s`/`q` in console output
  (real `s`/`q` never printed at all -- only recoverable from the saved
  plot's caustic-panel title).
- Reshaped `fit_2l1s.py`'s `plot_fit()`: full multi-year baseline panel
  replaced with an "event season" window (HJD 2700-3000, matching
  `compare_2l1s_fits.py`'s existing convention), caustic geometry moved
  from its own subplot into a square inset
  (`mpl_toolkits.axes_grid1.inset_locator.inset_axes`, physical inches --
  `Axes.inset_axes()`'s fraction-based sizing doesn't give a square box
  against a non-square parent) inside the zoomed panel, and a raw-residual
  panel added beneath it (per-instrument real error bars, same convention
  as `zoom_utils.plot_fit_panels()`, hand-rolled here since that helper has
  no MOA-only mode). Gained a `tag` kwarg so a second fit to the same
  `use_ogle` mode doesn't overwrite the first's plot.
- Built a direct chi2-vs-Student-t MCMC comparison for the 2L1S track
  (`mcmc_fit_2l1s.run_mcmc_chi2()`/`log_probability_chi2()`, plain
  `-0.5*chi2`, no `scale`/`dof` -- a deliberate diagnostic, not wired into
  `__main__`) to make concrete a hypothesis raised mid-session: does chi2's
  unbounded quadratic penalty drag the whole fit toward one extreme point.
- Investigated the SLURM cluster path: recommended the CPU partition over
  GPU (the `Pool()` parallelism is per-walker OS processes each doing a
  small, sub-GPU-batch-sized calculation -- many processes sharing one GPU
  context would serialize, not speed up), drafted
  `scratch/submit_mcmc_2l1s.sbatch`, and fixed `run_mcmc()`'s `Pool()` to
  read `SLURM_CPUS_PER_TASK` explicitly rather than the default
  `cpu_count()` (which reads the physical node's core count, not what
  SLURM's cgroup actually allocated -- oversubscribes on a shared node).
- Found and fixed a real, independent bug while building a Bond et al.
  2004 comparison table: `preprocess_binary_data.py`'s hardcoded
  `COORDS = SkyCoord("18h05m16.35s -28d53m42.0s")` had the wrong RA --
  both raw OGLE and MOA files' own `\RA` header lines say `18h01m16.35s`,
  4 arcmin of RA (~1 degree on sky) off, silently corrupting every
  O-03-BLG235 parallax calculation made to date, this session included.
  Ran `/grill-me` to scope the fix rather than guess: replaced the
  hardcode with a new `preprocess_binary_data.load_coords()` that parses
  each raw file's own header and raises if OGLE's and MOA's disagree,
  deliberately scoped to O-03-BLG235 only (O-05-BLG086's `.dat` file has
  no header to parse at all; MOA-2019-BLG-008's raw file isn't downloaded
  yet, so scoping any further was guessing).
- Re-ran the full O-03-BLG235 chain (`preprocess_binary_data.py` ->
  `mcmc_fit_binary.py` -> `fit_2l1s.py` -> `mcmc_fit_2l1s.py`) with the
  corrected coordinates to get valid post-fix numbers.

### Learned & open questions
- The chi2-vs-Student-t comparison's result was concrete, not just
  theoretical: under chi2, the model curve visibly distorted into a
  spurious double-peak trying to reach one extreme real MOA
  caustic-crossing point -- and still missed it by ~8 magnification units
  even so -- while the residual panel's scale grew ~3x across the *rest*
  of the light curve as the cost of that chase. Under Student-t, the model
  didn't bend toward that point at all and fit everything else cleanly.
  Conclusion reached together: a single point neither likelihood can
  explain by parameter tuning alone (even chi2's maximal chase falls short)
  is more consistent with a single-epoch photometric anomaly or an
  unresolved finite-source/cusp effect than with something this trajectory
  model family can capture -- not worth chasing via the image-count check.
- The coordinate bug's fix shifted real numbers, not just cosmetics:
  joint MCMC's `alpha` moved from 74.7 deg (Bond: 223.8 deg -- way off) to
  217.5 deg (within 6 deg) after the fix; `piE_N`/`piE_E` dropped from
  being pinned at the prior's +/-2 boundary to modest `-0.109`/`-0.024`.
  Plausible reading: the boundary-pinned parallax values seen
  pre-fix were the wrong coordinates forcing the fit to explain away
  geometric error as spurious parallax signal, not a real detection --
  though this isn't proven, just newly plausible.
- `alpha`'s posterior bimodality was checked quantitatively (KDE
  peak-finding on the saved chains, not eyeballing the corner plot) and
  turned out to be ~78-108 deg apart across both joint and MOA-only
  chains -- not the ~180 deg mirror-image degeneracy assumed at a glance.
  More consistent with genuinely separate local chi2 minima in the
  still-unresolved search landscape (CLAUDE.md's "near-miss cusp" problem)
  than with one clean, well-understood symmetry.
- The MOA-only control fit still disagrees substantially with the joint
  fit on topology even post-fix (`s=1.098`/`q=0.322` vs.
  `s=1.537`/`q=0.0079`) -- predates and is unrelated to the coordinate
  bug, still open.
- Two bugs this session were caught only by actually running the code and
  reading its output against expectations (a saved plot's title, a
  Bond-comparison table) -- not by code review, and not close calls either
  time. Reinforces this repo's own stated convention (CLAUDE.md, "Setup and
  commands": correctness "judged by inspecting the plot/printed fit it
  produces") over static inspection alone.
- Known naming gap, not fixed this session (see Next session): `run_fit()`
  and `run_mcmc()` both default to `plot_fit(..., tag="")`, so whichever
  ran most recently silently overwrites the other's output at
  `scratch/O-03-BLG235_2l1s.png`. Pre-dates this session; became concrete
  while running the chi2-vs-Student-t comparison side by side.

### Next session
- Confirmed via `/grill-me`, scoped to the 2L1S track only (single-lens
  PSPL stays on Student-t as-is -- already validated, and there's no
  physical reason for a spatially-varying statistic there):
  1. **File naming cleanup**: drop `plot_fit()`'s `tag=""` default (make it
     required) and give every 2L1S call site a method-identifying tag
     (e.g. `_nelder_mead`, `_mcmc_studentt`, `_mcmc_chi2`) so different
     fitting methods stop silently overwriting each other's plots/corner
     plots/chain files.
  2. **Better-statistic exploration**: try Huber loss first -- a
     well-documented, widely-used approach -- before anything custom. A
     "joint statistic combining Student-t and chi2" idea was raised too,
     explicitly deprioritized until Huber (and other established options)
     have been tried.

## 2026-09-24 — session 11

### Built
- **File-naming fix** (closes session 10 goal #1): `fit_2l1s.py`'s
  `plot_fit()` dropped its `tag=""` default -- keyword-only, required now.
  Every 2L1S call site passes its own method-identifying tag:
  `run_fit()` -> `"_nelder_mead"`, `run_mcmc()` -> `"_mcmc_studentt"`
  (`run_mcmc_chi2()`'s `"_chi2"` was already distinct pre-session-11, left
  as is), `run_mcmc_huber()` -> `"_huber"` (see below). No more silent
  overwrite between methods' plots.
- **`TwoL1SParams` refactor** (landed mid-session, in parallel): a
  `NamedTuple` holding the 8 physical params in one canonical order.
  `seeds`, `residuals()`, `_fit_one_seed()`, `run_fit()`, and `plot_fit()`
  in `fit_2l1s.py` all unpack through it now instead of each re-deriving
  the order by hand -- directly closes the bug class session 10 hit
  (`residuals()` silently swapping `s`/`q` with `piE_N`/`piE_E`).
  `mcmc_fit_2l1s.py`'s `LABELS`/`LABELS_CHI2`/`LABELS_HUBER` are now
  derived from `TwoL1SParams._fields` rather than three hand-typed lists
  that could drift apart. `residuals()` also now always returns an
  ndarray (`np.inf`-filled on an unphysical/degenerate trial) instead of
  sometimes a bare scalar -- callers simplified their `np.isscalar(resids)
  or ...` guard down to just the finite check. The three near-identical
  likelihoods' bound-checks and walker-seeding were deduplicated into
  `_physical_log_prior()`/`_sample_physical_prior()`.
- **Better-statistic exploration** (closes session 10 goal #2, Huber tried
  first as planned): implemented a Huber-loss likelihood for the 2L1S
  track (`huber()`, `log_prior_huber()`, `log_probability_huber()`,
  `sample_prior_huber()`, `run_mcmc_huber()`). `DELTA=1.345` fixed, not
  fit, so it needs no normalizing-constant correction of its own; `scale`
  stays free with the same `-log(scale)` Jacobian term `log_probability()`
  already has. Six real debugging passes went into getting this right,
  including a missing `delta` argument to `huber()` and a `sample_prior`
  that didn't include a `scale` column for the sampler's dimensionality.
- Fixed the caustic-geometry inset plot not actually rendering square:
  `inset_axes(width=1.8, height=1.8, ...)` requested a square box, but
  `set_aspect("equal")`'s default `adjustable="box"` was silently
  reshaping that box to match the data's own aspect ratio. Fixed with
  `set_aspect("equal", adjustable="datalim")`.
- Fixed docstring/style inconsistencies across `mcmc_fit_2l1s.py` (missing
  space in tuple-unpack lines, trailing whitespace, inconsistent blank-line
  spacing between defs, a stale copy-pasted docstring on `log_prior_huber`,
  missing docstrings on `log_probability()`/`log_probability_huber()`/
  `sample_prior_chi2()`).
- Cleaned `scratch/`: removed 3 files with zero code references, all last
  touched in the very first pre-parallax/pre-weighting 2L1S commit
  (`O-03-BLG235_2l1s_refined_theta.npy`, `fit_2l1s_run.log`,
  `mcmc_fit_2l1s_run.log`), plus 3 stale plot outputs that no current call
  site produces filenames for any more post-naming-fix
  (`O-03-BLG235_2l1s.png`, `O-03-BLG235_2l1s_moa_only.png`,
  `O-03-BLG235_2l1s_studentt.png`), plus `__pycache__`. Deliberately kept
  `compare_2l1s_fits.py`/`fit_2l1s_moa19008.py` (documented as
  intentionally frozen/incomplete, not dead) and the
  `cross_check_mulensmodel*.py`/`derive_binary_quintic.py` provenance
  scripts.
- Widened the search to reach more extreme topologies: `mcmc_fit_2l1s.py`'s
  `S_RANGE` (0.7-1.8 -> 0.5-2.0) and `LOG_Q_RANGE` (1e-4-1.0 -> 1e-5-1.0)
  priors, and `fit_2l1s.py`'s Nelder-Mead multi-start seed grid. The seed
  grid went through two revisions: first expanded to 6x4x16=384 seeds,
  which on this machine's 6 physical cores (`ProcessPoolExecutor` defaults
  to `os.cpu_count()` workers) was a real ~3x wall-clock jump; a two-stage
  coarse-then-refine search was implemented as a fix, then deliberately
  reverted in favor of simply widening the grid spacing and cutting seed
  count back down -- single-stage, 96 seeds (`s_list=[0.5,1.0,1.5,2.0]`,
  `q_list=[0.001,0.03,1.0]`, 8 `alpha` values), same overall range as the
  384-seed attempt, just sparser.
- Ran all six joint/MOA-only x chi2/Student-t/Huber combinations for real,
  post-refactor -- the first time every one of them has had a genuine
  end-to-end run under current code (previously only unit-level checks
  and one earlier joint-Huber run existed). All six completed without
  exceptions.

### Learned & open questions
- **All three statistics (chi2, Student-t, Huber) fail to fit the obvious
  caustic spike.** None actually captures the sharp caustic-crossing
  feature -- they just differ in how much they tolerate or chase it as an
  apparent outlier. This effectively answers (and closes, for now) the
  three-way "which loss function is best" comparison session 10 planned:
  the answer is none of them, so it's not currently a likelihood-shape
  question.
- **More fundamental finding**: the six runs' fitted parameters disagree
  with each other far more than a likelihood-shape difference alone should
  cause -- joint `alpha` ranges 6.60 rad (Nelder-Mead) -> 2.96 rad
  (Student-t) -> 1.34 rad (chi2 MCMC), with `s`/`q` moving comparably.
  Consistent with the older, still-open "near-miss cusp" search-landscape
  problem (session 2's BIC-vs-PSPL verdict, blocked since before this
  session) being the dominant issue right now, not the loss function.
- Two smaller loose ends, flagged but not investigated: MOA-only
  Nelder-Mead's `piE_N` landed exactly on `PIE_RANGE`'s `2.0` boundary (a
  prior-boundary pin, not a converged interior value); Huber MOA-only's
  MCMC run took 24:33 at only 43% CPU vs. 2-10 min at 400-500% for every
  other run this session -- looks like a resource-contention artifact, not
  genuinely more computation.
- Statistics alternatives discussed but not implemented: whether Poisson
  statistics would suit the heavy tails better than Huber/Student-t
  (concluded no -- Poisson-vs-Gaussian is about noise shape at low photon
  counts, not applicable to this bright-bulge photometry, and not
  implementable anyway without raw counts, which OGLE/MOA's published
  magnitudes/relative fluxes don't provide); a Sivia & Skilling
  good-and-bad-data mixture likelihood; an additive jitter term
  (`sigma_eff^2 = sigma_reported^2 + sigma_jitter^2`) as a physically-closer
  alternative to the current multiplicative `scale` for systematics that
  don't scale with the reported error. Finite-source effects (2L1S+FS)
  were also raised as the physical explanation for why *no* point-source
  loss function can consistently fit a caustic spike -- not evaluated
  against the alternatives above yet.
- Two full `/grill-me` rounds were run this session trying to scope the
  statistic-comparison work methodically; the user found the back-and-forth
  unproductive once the real run batch had already answered the practical
  question. Worth remembering: once actual results are in hand, re-deriving
  next steps from first principles via further questioning has diminishing
  returns -- a direct decision from the person who just saw the results is
  faster and no less valid than another interview round.

### Next session
- Confirmed directly (not via further `/grill-me` -- see note above):
  explore rescaling the reported per-point error bars (e.g. an additive
  jitter term, per "Learned" above, or another recalibration approach) and
  re-fit with plain Gaussian chi2, rather than continuing to tune the loss
  function's shape.
- Huber loss is explicitly parked -- not considered the right next step
  for the caustic-spike problem.
- Not scheduled, but still open and unresolved: the near-miss-cusp
  search-landscape/basin-disagreement question, the `piE_N` boundary pin,
  Huber MOA-only's timing anomaly, and the finite-source-effects idea.

### Planned roadmap (post-session addendum, papers + ordered next steps)
User-supplied reading list and implementation order for the 2L1S track,
recorded ahead of starting the work so intent is on record before code
changes begin. Order as given, error-bar rescaling first (already the
confirmed "Next session" item above):
1. **Error bar rescaling** (in progress next -- see "Next session" above).
2. **Finite source effects (`rho*`)** -- extend the point-source 2L1S model
   to account for finite source size, the deferred step `lc_models.py`'s
   own docstring already flags (see "O-03-BLG235's PSPL-vs-2L1S model
   comparison" above) and the leading candidate explanation raised in
   session 11's "Learned" section for why no point-source loss function
   fits the caustic spike.
3. **Caustic parametrisation** -- explore Cassan (2008)'s curvilinear
   abscissa parametrisation of the caustic curve, as groundwork for the
   genetic-algorithm step below.
4. **(d, q) grid search** -- grid over separation/mass-ratio, chi2-fit
   caustic entry/exit times, entry/exit points, and `rho*` at each grid
   point to determine caustic geometry -- directly targets the still-open
   near-miss-cusp/basin-disagreement problem (session 2 onward) by
   replacing multi-start Nelder-Mead's ad hoc seed grid with a
   geometry-driven search.
5. **Genetic algorithm** (Charbonneau 1995) -- explore entry/exit points on
   the parametrised caustic and entry/exit times, seeded/checked by eye;
   MCMC refinement afterward, following the same point-estimate-then-MCMC
   pattern already used elsewhere in this repo (see "Annual parallax +
   robust likelihood" above).
6. **Anomaly vs. outlier test** (added 2026-09-25, session 13; order
   relative to steps 1-5 not yet decided) -- adopt Dominik et al. (2007)'s
   SIGNALMEN criterion to decide whether a deviation from the ordinary
   (PSPL) model is real signal or a bad point: an anomaly needs >=5 recent
   points deviating to the same side, >=3 of them significantly
   (`DEV_SIG=2` sigma, scatter-adjusted), no contradicting non-deviant
   points in between, and no "zig-zag" (more than one change of direction
   => likely photometry failure). A lone deviant point is only a "check",
   not an anomaly. First use: the single MOA point at HJD~2843 that no
   2L1S fit reaches -- is it signal or an outlier? (vs. the persistent
   departure from HJD~2835, which already looks anomaly-shaped). Test
   against the ordinary model only -- SIGNALMEN's bisquare down-weighting
   rejects exactly the large residuals a caustic fit needs, so it isn't a
   2L1S likelihood. Formulas/defaults were read via a summarised fetch of
   the arXiv HTML; verify against the PDF before implementing.

**References**:
- Charbonneau (1995) -- genetic algorithm for fitting (step 5).
- Cassan (2008) -- curvilinear abscissa parametrisation of the caustic
  curve (step 3).
- Kains (2009) -- a real dataset applying the Cassan (2008)/genetic-
  algorithm methodology end to end; reference implementation to check
  this repo's own approach against once steps 3-5 are underway.
- Dominik et al. (2007), MNRAS 380, 792 (arXiv:0706.2566) -- SIGNALMEN
  anomaly detector (step 6).

### Long-term pipeline direction (post-session addendum, via `/grill-me`)
User described wanting this repo to eventually become a real pipeline, not
just a two-event playground -- a genuine philosophy shift not previously
recorded anywhere, so run through a full `/grill-me` round for consensus per
CLAUDE.md rule 3 before any code changed. No code changed this round; this
is a direction decision only.
- **Vision**: config-driven, not fully automatic. A new event = a config
  (raw file paths, coordinates, instrument format if it matches the existing
  OGLE/MOA-style parsing, model choice, initial guesses) rather than a
  system that auto-detects formats, auto-picks PSPL vs. 2L1S, or
  auto-generates initial guesses -- explicitly ruled out as a much bigger,
  more open-ended project than the config-driven version.
- **Sequencing**: this is a later, separate goal. The physics/logistics
  roadmap logged above (error-bar rescaling -> finite source effects ->
  caustic parametrisation -> (d,q) grid search -> genetic algorithm)
  continues uninterrupted; pipeline conversion doesn't start until that
  work is further along -- generalizing plumbing around a model that
  doesn't yet fit the one hard case in hand (O-03-BLG235's caustic) risks
  building the wrong abstraction before it's clear what "general" needs to
  support.
- **Output bar**: whatever the pipeline eventually produces per event must
  match the full treatment the two current datasets already get -- MCMC
  posterior, corner plots, best-fit light curve overlay, derived physical
  quantities (mass distribution, blend fraction, etc.) -- not a reduced
  version.
- **Claude's role unchanged**: still a guide, not an implementer, per
  CLAUDE.md rule 6 -- but with a standing consideration added going
  forward: favor implementation patterns that stay convertible later
  (parameterized functions over hardcoded per-event constants scattered
  inline, proper module structure) over anything better suited to
  notebook-style exploration, without starting pipeline work itself yet.
- A corresponding note was drafted for CLAUDE.md's "What this is" section
  (not applied without the user's explicit sign-off on wording, per its own
  rule 1).

## 2026-09-24 — session 12

### Built
- Diagnosed why every current 2L1S fit method (Nelder-Mead, Student-t/chi2/
  Huber MCMC) fails to produce a trustworthy fit, by actually looking at the
  fit-overlay plots rather than reasoning from chi2 numbers alone:
  Nelder-Mead's point estimate produces a razor-thin, physically implausible
  A~27 spike chasing a single outlier MOA point at HJD~2843, not a real
  caustic crossing. The three MCMC runs each look locally plausible (small
  residuals, a real double-hump structure) but land on substantially
  different (s,q) geometries (Student-t: s=1.64,q=0.106; chi2:
  s=0.97,q=0.0034; Huber: s=1.64,q=0.085) and none of them reach up to match
  that same extreme point -- confirming this is the search-landscape/
  near-miss-cusp problem (open since session 2), not something error-bar
  rescaling could fix (rescaling only reweights residuals at a given
  trajectory, it doesn't change which basin the search finds).
- User identified, by eye, that the caustic entry point is around HJD~2835
  (where the data persistently departs above the single-lens model) -- a
  concrete anchor the current (t0,u0,tE,alpha,s,q) parametrisation has no
  direct way to use, since entry/exit time is only an indirect, emergent
  property of that parametrisation rather than a fittable quantity. Decided
  directly (not via `/grill-me`, given results were already in hand) to
  implement Cassan (2008)'s curvilinear-abscissa caustic parametrisation
  next -- ahead of session 11's error-bar-rescaling roadmap item, since
  rescaling only matters once there's a trustworthy trajectory to rescale
  around.
- Reorganized `scratch/`'s 2L1S outputs into
  `scratch/2l1s/{nelder_mead,chi2,huber,studentt,stylecheck}/` (previously
  ~25 files flat in `scratch/`), and updated `fit_2l1s.py`'s `plot_fit()`
  and `mcmc_fit_2l1s.py`'s three `run_mcmc*()` functions to write into those
  subfolders going forward (tag -> folder mapping in `plot_fit()`, `KeyError`
  on an unregistered tag -- same "no silent default" reasoning as `tag`
  itself having no default). Already committed by the user (`d369ff1`,
  "added scratch folder layers").
- Started implementing the Cassan parametrisation's prerequisites in
  `lc_models.py` (uncommitted, still in progress):
  - `caustic_curve()` now orders its 4 roots-per-`phi` into continuous
    branches via nearest-neighbor continuation
    (`scipy.optimize.linear_sum_assignment` on the pairwise distance matrix
    between consecutive `phi` steps) -- previously each `phi` step's 4 roots
    were returned in whatever arbitrary order `np.roots()` gave, fine for
    the existing scatter-plot-only caller but meaningless for defining arc
    length along the curve. Also added a closed-curve check (`phi` now
    sampled with `endpoint=True` specifically so `phi=0`/`phi=2*pi` can be
    compared; matched via the same assignment approach, compared with a
    tolerance rather than `==`, since two independent `np.roots()` calls at
    mathematically-identical `phi` values won't be bit-identical).
  - `equidistant_caustic()`: resamples each of the 4 ordered branches to be
    evenly spaced *in arc length* (not `phi`) -- cumulative arc length via
    `np.diff`/`np.cumsum` along the `phi` axis, normalized per-branch
    (deliberately not sharing one normalization constant across branches),
    then interpolated (`np.interp` on real/imaginary parts separately,
    recombined) at a uniform `zeta` grid. This is a numerical answer to the
    concern that a naive chord-based method under/over-resolves
    high-curvature regions like cusps -- raised when the user pointed out
    Cassan's own paper derives an analytic `d(zeta)/d(phi)` via implicit
    differentiation for exactly this reason. Worked out the analytic route
    too (`d(zeta)/d(phi) = dz/dphi + e^(-i*phi) * d(zbar)/dphi`, following
    directly from conjugating the critical curve equation already in this
    file's docstring -- no need for `m1/m2/z1/z2` in that step at all) but
    decided to go numerical instead, deferring the analytic derivative
    rather than implementing it now.

### Learned & open questions
- Confirmed the failure mode across all six existing 2L1S fits is real, not
  a rescaling-fixable likelihood-shape issue -- visual inspection of the
  fit-overlay plots (not just the chi2/parameter numbers already in session
  11's notes) was needed to see this clearly, particularly Nelder-Mead's
  unphysical spike, which isn't visible from its `chi2` value alone.
- Two validation gaps in the new `caustic_curve()`/`equidistant_caustic()`
  code, not yet checked: (1) whether the closed-curve check actually passes
  for all 4 branches at a real `(s,q)` (or whether some need the
  cross-branch permutation-stitching case flagged during development, which
  isn't implemented); (2) whether `equidistant_caustic()`'s output distances
  are actually uniform (the sanity check suggested wasn't run before the
  session ended).
- Deliberately deferred: the analytic `d(zeta)/d(phi)` derivative (formula
  above) in favor of the numerical resampling approach, on the reasoning
  that the numerical route is simpler to get right immediately and should
  already resolve the cusp-clustering concern, given the underlying `phi`
  sampling (n_phi=600) is dense enough. Revisit the analytic route only if
  the numerical resampling turns out not to be accurate enough in practice.
- CLAUDE.md's "O-03-BLG235's PSPL-vs-2L1S model comparison" section
  (documenting `lc_models.py`'s binary-lens functions) was deliberately NOT
  updated to describe `caustic_curve()`'s new behavior or
  `equidistant_caustic()` this session -- both are still unvalidated
  (see gaps above), and documenting unvalidated behavior risks committing to
  a description that changes once actually checked. Fold into CLAUDE.md once
  validated, not before.

### Next session
- Not yet confirmed via `/grill-me` -- session ended on a time constraint,
  picking up exactly where this one stopped rather than re-opening the
  direction question:
  1. Run the two validation checks flagged above (closed-curve check passes
     per-branch; equidistant output is actually evenly spaced) before
     trusting either function further.
  2. Pick which of the (possibly multiple, topology-dependent) disjoint
     caustic branches is the physically relevant one for an existing
     solution (e.g. Student-t's `s=1.641, q=0.106`), cross-checked against
     that solution's own caustic-inset plot.
  3. Build the actual reparametrisation function: `(zeta_entry, zeta_exit,
     t_entry, t_exit)` + fixed `(s,q)` -> `(t0, u0, tE, alpha)`, via the two
     caustic points' implied velocity.
  4. Validate in `scratch/cassan_caustic.py` (created this session, still
     empty): fix `(s,q)`, pick `zeta_entry`/`zeta_exit` by eye,
     `t_entry~=2835` (the user's visual anchor) plus a guessed `t_exit`, run
     one Nelder-Mead refinement, sanity-check the resulting light curve
     before building the full `(d,q)` grid search on top.
- `/graphify --update` not run this session -- the new caustic-geometry code
  is still mid-implementation/unvalidated, so deferred until this track is
  further along rather than rebuilding the graph around unfinished code.

## 2026-09-28 — session 13

### Built
- **Cassan (2008) caustic parametrisation, end to end** (session 11
  roadmap item 3; session 12's "Next session" steps 1-4). Most of the
  code and every output under `scratch/2l1s/cassan/` date from 2026-09-25
  (file timestamps); committed 2026-09-28 in `a261e54` ("cassan mcmc
  implemented") on top of session 12's `a2eb25d` ("mid-update on the
  cassan caustic implementation"). Only the SIGNALMEN roadmap addendum
  below was logged at the time -- this entry backfills the rest.
- `lc_models.py`:
  - `caustic_curve()` now returns a **list of closed caustics** (1
    resonant, 2 wide, 3 close) instead of a raw `(n_phi, 4)` array. The
    critical-curve quartic is solved in Cassan's frame (`m1` at 0, `m2` at
    `-s`) and mapped back to `binary_trajectory()`'s frame via
    `-conj(z) + z1`. Per-`phi` root ordering keeps session 12's
    `linear_sum_assignment` continuation; the 4 resulting phi-pieces are
    then stitched into closed curves by matching each piece's `phi=2pi`
    end to some piece's `phi=0` start (same assignment trick), and it
    **raises `ValueError`** if any join is off by more than `tol` (1e-5)
    instead of printing a check. This closes session 12's validation gap
    #1: a non-closing caustic is now an error, not a silent print, and the
    cross-piece stitching that session flagged as unimplemented is exactly
    what the new code does.
  - `equidistant_caustic()` rewritten to take **one** closed curve (an
    element of `caustic_curve()`'s list) and resample it evenly in arc
    length *including the closing segment* back to the first point --
    the old version worked on all 4 branches at once, each open-ended.
  - New: `cassan_caustic(s, q, idx=0)` (one caustic, rolled to start at
    its rightmost point, forced counter-clockwise via the shoelace sign,
    then equidistantly resampled -- so abscissa `sigma` in [0, 1) is
    Cassan's curvilinear abscissa rescaled, with an origin/direction that
    don't depend on `np.roots`' ordering); `caustic_point(caustic, sigma)`
    (periodic interpolation); `cassan_to_standard()` (`sigma_in`,
    `sigma_out`, `t_in`, `t_out` -> `t0`, `u0`, `tE`, `alpha` for the
    straight, parallax-free trajectory through both caustic points -- every
    trial is a genuine crossing by construction); `standard_to_cassan()`
    (inverse: every `(sigma, t)` where a given trajectory crosses the
    caustic, time-sorted, empty on a miss).
  - `torch.set_num_threads(1)` at import -- stops each spawned emcee
    worker also spinning up a full torch thread pool.
  - Uncommitted (the only `git diff`): dropped the now-unused `SkyCoord`
    import.
- `scratch/cassan_caustic.py` (empty at end of session 12, now 152
  lines): `CassanParams` NamedTuple `(sigma_in, sigma_out, t_in, t_out,
  s, q)`; `__main__` first round-trips Bond et al. 2004's published
  solution standard -> Cassan -> standard and prints both chi2s, then
  runs `fit()` from two starting `(s, q)` -- Bond's (1.120, 0.0039) and
  session 11's Student-t basin (1.641, 0.106) -- each a 20x20 `sigma`
  grid x 5 `t_out` values at `t_in=2835` (the by-eye anchor; `t_out`
  gridded, not assumed), Nelder-Mead on the best 5 grid points with
  `(s, q)` fixed, then a final 6-param Nelder-Mead with `(s, q)` free.
  The better of the two seeds `run_mcmc()`: emcee, 32 walkers x 3000
  steps, spawn-context pool, Gaussian `-0.5*chi2` under flat priors
  (`t_in < t_out` inside `T_WINDOW` 2820-2870, `S_RANGE`/`LOG_Q_RANGE`/
  `TE_RANGE` reused from `mcmc_fit_2l1s.py`, resonant topology only).
  Chain saved to `scratch/2l1s/cassan/O-03-BLG235_2l1s_cassan_mcmc_chain.npz`.
- `scratch/fit_2l1s.py`'s `plot_fit()`: gained a rotated per-instrument
  residual histogram (`ax_hist`, sharing the residual panel's y-axis,
  zoom window only; figure widened to 10.5in), and three new tag ->
  folder entries (`_cassan_from_bond_sq`, `_cassan_from_studentt_sq`,
  `_cassan_mcmc` -> `scratch/2l1s/cassan/`). It and
  `compare_2l1s_fits.py`/`fit_2l1s_moa19008.py` now
  `np.concatenate(caustic_curve(...))` for their scatter-only insets.
- `requirements.txt`: `tqdm==4.70.1` (emcee's `progress=True`).
- Roadmap addendum: item 6, the SIGNALMEN anomaly-vs-outlier test
  (Dominik et al. 2007), was added to session 11's "Planned roadmap" on
  2026-09-25, during this same session -- the "session 13" label there
  refers to this entry.

### Learned & open questions
- **First Cassan-parametrised result is a genuine resonant-caustic
  crossing near Bond et al.'s solution.** MCMC best sample: `s`=1.108,
  `q`=0.0079 (Bond: 1.120, 0.0039 -- `s` close, `q` ~2x higher), which
  maps to `t0`=2847.72, `u0`=0.135, `tE`=60.9 d, `alpha`~214.6deg (Bond:
  2848.06, 0.133, 61.5, 223.8deg). The `alpha` gap to Bond narrows from
  session 6's ~15deg to ~9deg. Best-sample chi2 = -2*max(log_probs) =
  **1765.98**. Posterior (16/50/84 percentiles, 4800 samples after
  discarding 750 steps and thinning by 15):
  `sigma_in` 0.1064 +0.0120/-0.0100, `sigma_out` 0.7370 +0.0073/-0.0068,
  `t_in` 2832.61 +0.61/-0.29, `t_out` 2842.075 +0.012/-0.008,
  `s` 1.1096 +0.0078/-0.0069, `q` 0.00775 +0.00102/-0.00096.
- The Bond-seeded Nelder-Mead fit (`_cassan_from_bond_sq`: s=1.113,
  q=0.0087) is essentially the same solution the MCMC then explored; the
  Student-t-seeded fit (`_cassan_from_studentt_sq`) stayed near its old
  geometry (s=1.640, q=0.0772), grazing one end of an elongated
  caustic, with large structured residuals -- a clearly worse fit.
  Neither run's printed chi2 was saved, and neither was the Bond round-trip
  check's output, so the round trip is implemented but its result isn't on
  record.
- **The caustic-exit spike lands on the single MOA point at HJD~2842**
  (`t_out` = 2842.075) that every earlier 2L1S fit treated as an outlier
  (session 12: Nelder-Mead's implausible A~27 spike chased it, the three
  MCMC runs all missed it). Under this parametrisation it reads as the
  exit caustic crossing, not a bad point -- directly relevant to roadmap
  item 6's stated first use case ("is the HJD~2843 point signal or an
  outlier?"), which this result now argues is signal. SIGNALMEN would
  still be a useful independent check, but the question it was meant to
  settle first has a strong model-based answer already.
- The model's caustic **entry is at ~2832.6**, inside a data gap, slightly
  earlier than the user's by-eye anchor of ~2835 (which was only ever
  `fit()`'s grid starting point, not a constraint). The entry spike is
  therefore unconstrained by any point sitting on it.
- **Point-source spikes are razor-thin** (both crossings in the fit plot
  are near-vertical lines peaking far above any data) -- physically
  implausible for a real source of finite size, and the natural next thing
  to fix.
- **chi2 comparison with session 6's best**: 1765.98 vs. the previous best
  validated genuine crossing, chi2=1825.35 (session 6, joint MCMC best
  sample tight-refined). Comparable on paper: both are the same
  flux-profiled Gaussian chi2 (`fs_ogle`/`fb_ogle`/`fs_moa` solved per
  trial, introduced in session 6), both joint OGLE+MOA against raw flux,
  both parallax-free with 6 free trajectory params (session 6 predates
  parallax; session 10's RA fix only touches parallax terms, which vanish
  at `piE`=0). On that basis this is ~59 lower, and ~187 below Bond's own
  1952.90. Not re-evaluated under current code this session, so the
  1825.35 figure is from the session 6 log, not a fresh recomputation.
- **Session 12's validation gap #2** (whether `equidistant_caustic()`'s
  output is actually evenly spaced): no numerical check found anywhere --
  `scratch/scratchpad.ipynb` only plots resampled caustics as `+` markers
  (including an `ipywidgets` (s, q) explorer), which is at best a visual
  check. **Still unverified.**
- Known limitations of the current Cassan fit:
  - **Parallax-free** (`piE_N`=`piE_E`=0): the two-point -> straight-line
    mapping is only exact without parallax.
  - `cassan_caustic()` picks the caustic by **list index** (`idx=0`):
    unambiguous at fixed topology, but the index can point at a different
    caustic once `(s, q)` crosses a topology boundary -- hence the MCMC
    prior's resonant-only restriction (`len(caustic_curve(...)) == 1`,
    with `ValueError` at a boundary also rejected).
  - The MCMC starts from a **tight ball around the Nelder-Mead best**
    (1e-3 in `sigma`/`s`, 0.05 d in `t`, 1% in `q`), so it explores that
    one solution's posterior -- not a global search, and says nothing
    about other crossing geometries.
  - Likelihood is **Gaussian chi2**, not Student-t -- no `scale`/`dof`.
- `caustic_curve()`'s docstring still describes the old formulation
  (`m1/(z-z1)^2 + m2/(z-z2)^2`, coefficients via `np.convolve`); the code
  now solves the Cassan-frame quartic directly. Stale, not yet fixed.

### Next session
- Roadmap reordered by the user (Cassan parametrisation, old item 3, is
  done):
  1. **Finite-source effects (`rho*`)** -- starting now; motivated
     directly by the razor-thin point-source spikes above.
  2. **Error-bar rescaling** -- pushed to second.
  3. The rest unchanged: **(d, q) grid search**, then the **genetic
     algorithm** (Charbonneau 1995). The SIGNALMEN anomaly test's
     position is still undecided.
- For the user to fold in at "save state" (not fixed here): CLAUDE.md
  doesn't yet document the Cassan functions in `lc_models.py` or
  `scratch/cassan_caustic.py` (deliberately deferred in session 12 until
  validated -- gap #1 is now resolved, gap #2 still isn't); CLAUDE.md lists
  a `scratch/submit_mcmc_2l1s.sbatch` that doesn't exist on disk; and
  `scratch/scratchpad.ipynb` exists but isn't listed.

## 2026-09-28 — session 14

### Built
- Session 13's CHANGELOG entry (written this session, by a subagent, from the
  commits and saved outputs). Roadmap reordered by the user: **finite source
  (`rho*`) first, error-bar rescaling second**, the rest unchanged.
- **Finite-source 2L1S magnification**, `lc_models.binary_magnification_fs(zeta,
  s, q, rho, n=4000, gate=5)`, written by the user with guidance. Went through
  three sampling designs:
  1. Equal-area rings at edge radii `sqrt(k/n)` -- corrected to midpoint
     radii `rho*sqrt((k+0.5)/n)` (samples on the edges bias outward and leave
     the centre unsampled), and `rho` confirmed as the source *radius*, not
     diameter (literature convention; a factor-2 error would break both the
     analytic and MulensModel checks).
  2. Rings with a per-ring angular stagger -- worked, but a sample-point plot
     showed inner rings grossly oversampled (same `n_theta` on every ring)
     and a hole inside the innermost ring.
  3. **Fibonacci/sunflower spiral** (`r_i = rho*sqrt((i+0.5)/n)`, `theta_i =
     i * golden angle`): one radius per point, uniform density, no central
     hole, no spoke alignment. Kept.
- **Gating**: plain point-source everywhere, disk average only for points
  within `gate*rho` of any caustic point (min distance to
  `np.concatenate([equidistant_caustic(c) for c in caustic_curve(s, q)])`,
  caustic spacing ~0.29 rho at `n_phi=1000` -- `caustic_curve`/
  `cassan_caustic` defaults raised from 600 to 1000). Final filter is
  `A[mask] = _disk_average(zeta_arr[mask], ...)`, deliberately not
  `np.where` (which would evaluate the expensive branch for every point).
- **Threaded `rho` through the 2L1S track**: `TwoL1SParams` gains `rho` (9
  fields); `fit_2l1s.residuals()`/`plot_fit()` switch to
  `binary_magnification_fs` and reject `rho <= 0`; seeds use `rho=1e-3`
  (not gridded -- the seed grid is for topology, not source size).
  `mcmc_fit_2l1s.py`: `RHO_RANGE=(1e-5, 0.1)`, `rho` bounded in
  `_physical_log_prior` and drawn log-uniformly in `_sample_physical_prior`,
  and every hardcoded `theta[:8]`/`theta[8]`/`theta[9]` replaced by `N_PHYS =
  len(TwoL1SParams._fields)`. `cassan_caustic.py`: `CassanParams` gains
  `rho`; `fit(s, q, rho, ...)` runs its grid + fixed-`(s, q)` stages at
  `GRID_RHO=1e-6` (~point source, 0.06 s/chi2) and frees `(s, q, rho)` only
  in the final Nelder-Mead (finite source ~0.8 s/chi2); MCMC ball and prior
  gain `rho`; Bond check uses Bond's own `rho=0.00096`.
- `scratch/scratchpad.ipynb`: a cell plotting every disk sample
  `binary_magnification_fs` evaluates, coloured by `log10(A_PS,i / A_FS)`
  (captures `binary_magnification`'s real inputs/outputs by temporarily
  wrapping it, rather than re-deriving the grid).
- Ran both `cassan_caustic.fit()` starts with finite source (MCMC stage not
  run). Outputs overwrite `scratch/2l1s/cassan/*_from_{bond,studentt}_sq.png`
  (point-source versions recoverable from `a261e54`).

### Learned & open questions
- **Bond et al. 2004's Table 1, read from the arXiv PDF** (not previously
  recorded in this repo): best fit q=0.0039(+11/-7), **rho=0.00096(11)**,
  s=1.120(7), alpha=223.8(1.4) deg, u0=0.133(3), t0=2848.06(13),
  tE=61.5(1.8) d, chi2=1390.49 on 1267 dof (their reduction -- not
  comparable to ours in absolute terms). Also an **"early caustic"**
  alternative: q=0.0070, rho=0.00104, s=1.121, alpha=218.9 deg, tE=58.5,
  chi2 +7.4. Bennett et al. 2006 quote t*=0.059(7) d (= rho*tE, consistent).
- **Finite source recovers Bond's best fit.** Cassan fit from Bond's
  `(s, q)`, `rho` free: **chi2=1650.06**, s=1.1223, q=0.00390, rho=0.00097,
  alpha=224.4 deg, t0=2848.03, u0=0.123, tE=65.1 d, caustic entry/exit
  2834.26/2842.07 (entry near the user's by-eye ~2835 anchor). 116 below
  session 13's point-source best (1766), which, in hindsight, had matched
  Bond's *early-caustic* solution (q=0.0079, alpha~214.6, entry ~2832.6)
  rather than the best one. The high MOA points at the exit (HJD~2842) are now
  fitted by a finite-height spike rather than chased or missed. A few MOA
  points just after the entry (~2835) sit ~2-3 below the model.
- At Bond's published geometry, chi2 vs rho: 1952.90 (rho=1e-5, ~point
  source) -> **1776.24 (rho=0.00096)** -> 1889.83 (rho=3e-3) -- a clean,
  independent confirmation of both the finite-source code and Bond's rho.
- Fit from session 11's Student-t `(s, q)`=(1.641, 0.106): stuck,
  chi2=3304.85 (worse than its own point-source stage, 3267.99), tE=214 d
  (outside the MCMC prior's 10-150), rho unmoved from its start. A wrong
  basin, not a competitor (Delta chi2 ~1655).
- **Open**: in the winning fit, q finished at exactly its start (0.00390) and
  rho moved only 0.00096 -> 0.00097. Could be genuine (Bond's rho
  uncertainty, 0.00011, is about Nelder-Mead's initial 5% step) or an
  under-explored simplex -- only an MCMC posterior will tell.
- **Validation of `binary_magnification_fs`** (VBBL check saved to the repo,
  the rest were one-off scratchpad scripts):
  - rho->0 matches `binary_magnification` to ~1e-13.
  - Point lens, source centred (exact `A=sqrt(1+4/rho^2)`): error -0.302/sqrt(n_r)
    with rings -- matches the analytic midpoint-rule error on the 1/sqrt(u)
    singularity to three digits, i.e. the method's limit, not a bug.
  - vs MulensModel VBBL (source stepped along the caustic normal at the
    session-13 fit's exit point), saved as
    `scratch/cross_check_mulensmodel_fs.py`: ~1e-6 away from the caustic;
    straddling (|d|<1 rho) up to 2.6% at n=1000, **0.3-1.6% at n=4000**,
    0.5-0.9% at n=16000 -- ~1/sqrt(n), noisy. Hence the n=4000 default
    (below MOA's few-% errors). The gate edge (d=+5 rho) costs 0.1%.
  - Outside the caustic the finite-source effect vanishes by d~1 rho;
    inside a fold it decays slowly (~9% at 1 rho, ~1% at 2, ~0.3% at 4, ~0.05%
    at 8) -- hence `gate=5` (worst gate miss ~0.15%; `gate=3` measured
    0.57%).
- **Speed**: ungated disk average on 1800 points = 16 s at n=1250 / 97 s at
  n=4000; gated = 1.4 s; point source = 0.13 s; caustic computation inside
  the gate = 0.02 s. One finite-source chi2 on the real data ~0.8 s -> a
  32x3000 Cassan MCMC is hours even on 6 cores.
- Why source-plane brute force converges slowly near caustics: the
  integrand jumps and diverges along the caustic line. The standard
  alternatives work in the image plane or avoid the full integral
  (hexadecapole, Gould 2008 / Pejcha & Heyrovsky 2009; contour integration,
  Gould & Gaucherel 1997 / Dominik 1998 / Bozza 2010 VBBinaryLensing) --
  discussed, not implemented; the brute-force version stays as the
  reference either way.
- Minor: a VS Code Jupyter kernel desync (cell "running", kernel idle in its
  message loop) cost some time; fixed by restarting/reloading, not a code
  issue.
- Still stale/unverified from session 13: `caustic_curve()`'s docstring;
  `equidistant_caustic()` spacing never numerically checked (though the gate
  measured max caustic-point spacing 0.29 rho at `n_phi=1000`, which is
  indirect evidence).

### Next session
Confirmed with the user (quick question round, per session 11's note that
long `/grill-me` rounds add little once results are in hand):
1. **Finite-source Cassan MCMC** (first): `cassan_caustic.run_mcmc()` around
   the chi2=1650.06 fit, for real posteriors on `rho` and `q` -- settles
   whether Nelder-Mead actually explored them (see "Open" above). Hours at
   ~0.8 s/chi2; a cluster candidate. It will overwrite the point-source
   `O-03-BLG235_2l1s_cassan_mcmc_chain.npz` with 7 columns -- the notebook
   cells that unpack 6 values from it need a `, rho` added then.
2. **Error-bar rescaling** (roadmap item 2): additive jitter, Gaussian chi2
   refit, now that there's a trustworthy trajectory to rescale around.
- Not scheduled but discussed: seeding a finite-source fit from Bond's
  early-caustic solution to reproduce their Delta chi2 (+7.4); a
  hexadecapole / contour-integration speed-up; fixing `caustic_curve()`'s
  stale docstring.

## 2026-09-29 — session 15

### Built
- **Revived `scratch/compare_2l1s_fits.py`**, broken since session 10 made
  `binary_trajectory()` take `piE_N, piE_E, delta_sN, delta_sE`. Its four
  calls now pass `0, 0, 0, 0`. Every candidate in it was a pre-parallax,
  point-source fit, so this gives exactly their old trajectories instead of
  backfilling parallax values they were never fit with. It runs and writes
  `scratch/O-03-BLG235_2l1s_comparison.png` again. CLAUDE.md's two
  "broken" notes about it were updated to match.

### Learned & open questions
- The comparison still omits session 14's finite-source Cassan fit
  (chi2=1650.06, the current best). Its candidate list and recorded chi2
  values are all point-source. Adding it would need a finite-source curve
  (`binary_magnification_fs`) for that one entry.

### Next session
Not yet set -- to be confirmed at "save state". Session 14's plan still
stands: the finite-source Cassan MCMC first, then error-bar rescaling.

## 2026-09-29 — session 16

### Built
- **`slurm/`**: one `.sbatch` per job (`pspl_086`, `pspl_235`, `2l1s_fit`,
  `cassan`, `cross_checks`, and `2l1s_mcmc [chi2|huber]` -- one file for all
  three likelihoods via `run_mcmc${1:+_$1}`), plus `submit_all.sh`, which
  submits all of them with the 2L1S jobs `afterok` on `pspl_235`
  (`fit_2l1s.py` reads its `fit_summary.dat` at import) and `cross_checks`
  also on `cassan` (its `_fs` check reads the chain). Parallel jobs export
  `PYTHON_CPU_COUNT=$SLURM_CPUS_PER_TASK` (Python 3.13+), since
  `ProcessPoolExecutor()`/`Pool()` otherwise size to the node's 96 cores, not
  the 24 allocated. User added `PYTHONUNBUFFERED`, a torch CUDA-warning
  filter, and a separate `slurm/errors/` for stderr.
- MulensModel installed into `.venv` (it had gone into conda's Python).
- **Error-bar rescaling** (roadmap item 2): `fit_2l1s.error_rescaling()`,
  written by the user; `K_OGLE`=1.189 / `K_MOA`=1.001 applied at load time in
  `fit_2l1s.py`. Derivation in `scratch/scratchpad.ipynb`.
- `LOG_RHO_RANGE` replaces `RHO_RANGE` in `mcmc_fit_2l1s.py` (upper bound
  0.1 -> 0.01) and `cassan_caustic.py`; `_physical_log_prior` guards
  `rho <= 0` before the log (source of the "invalid value in log" warning spam
  in the MCMC logs).

### Learned & open questions
- **Full regeneration run** (`submit_all.sh`, original errors): both PSPL
  pipelines ~1 min each; all four cross-checks pass unchanged (2L1S 1.7e-9,
  finite source vs VBBL <=1.5% straddling a fold at n=4000, parallax 2.7e-7);
  the three 2L1S MCMCs were cancelled after ~1.5 h (user). `2l1s_fit`
  (96-seed finite-source Nelder-Mead, joint + MOA-only) was still running at
  4 h: its final refine per mode is a single serial Nelder-Mead, leaving 23
  of 24 cores idle. Joint result: chi2=1987.64 with `rho`->0 -- the known
  wrong-basin search problem, not a competitor to Cassan's 1650.
- **First finite-source Cassan MCMC** (original errors): best sample
  chi2=1643.22, `rho`=0.00097(+11/-12) (Bond: 0.00096(11)), `s`=1.1197(5),
  **`q`=0.0058(+18/-22)** -- spans both of Bond's solutions (best q=0.0039,
  early-caustic 0.0070), so session 14's worry that Nelder-Mead never moved
  `q` was justified: `q` is weakly constrained, `rho` is not. `t_in` loose
  (+1.4/-0.9 d; the entry is sparsely sampled), `t_out` tight (+/-0.006 d).
- **Error rescaling**: k from chi2/dof=1 per instrument at the Cassan
  finite-source best fit, `n_params` = own flux params (2 OGLE, 1 MOA).
  OGLE k=1.19, MOA k=1.00 -- nothing like MOA-2019-BLG-008's 16-49x. `e_min`
  chosen by cumulative chi2 vs brightness rank: the brightest ~50 OGLE points
  already sit *under* the y=x line, and floors up to 0.01 mag change nothing
  (0.02 only pushes the bright end further under), so **no floor**. The
  excess chi2 comes in steps at intermediate brightness (ranks ~55-130) and
  the faint end -- single |z|~3-4 points or local misfit, not an error floor
  (a floor can't fix it; Student-t would be the tool for isolated outliers).
  A magnitude floor is undefined for MOA's zero-point-free DIA flux, hence k
  only there.
- Units trap: a magnitude floor in flux space is 0.4 ln10 F e_min, not a
  constant -- avoided by rescaling `ogle_mag_err` before `mag_to_flux`.
- Cluster: `tqdm` is in `requirements.txt` but not installed in `.venv`, so
  emcee runs silently in SLURM logs. The notebook kernel runs on the login
  node (fine for single chi2 calls, not for grids/pools).
- A Cassan rerun on the rescaled errors (job 4872304) was in flight at
  session end; it overwrites the chain summarised above.

### Next session
Confirmed with the user (quick question round):
1. **PSPL vs 2L1S verdict**: session 2's BIC comparison, blocked until now for
   lack of a validated 2L1S fit. Needs both models' chi2 on the *same*
   rescaled errors and the same raw-flux data (the PSPL pipeline fits the
   frozen `data/processed` magnification, so it can't be compared as it stands).
2. **Early-caustic `q` degeneracy**: seed a finite-source Cassan fit from
   Bond's early-caustic solution (q=0.0070, rho=0.00104, s=1.121, alpha=218.9
   deg) and check whether the broad `q` posterior is really two modes, and
   whether Bond's Delta chi2 = +7.4 is reproduced.
3. **Rescaled Cassan posterior**: read job 4872304's chain (rescaled
   errors), compare with this session's `q`/`rho` posterior. Feeds 1 and 2.
- Not scheduled: MOA-2019-BLG-008 rescaling (data still not downloaded);
  `pip install tqdm` in `.venv`; parallelising `fit_2l1s`'s serial final
  refine; `caustic_curve()`'s stale docstring and `cassan_caustic.py:89`'s
  `RHO_RANGE` mention.

## 2026-09-30 — session 17

### Built
- **Housekeeping** (session 16's "not scheduled" list): `tqdm==4.70.1`
  installed into `.venv`; `caustic_curve()`'s docstring rewritten to match the
  code (hardcoded quartic in Cassan's frame, `linear_sum_assignment` branch
  matching, piece-chaining), and CLAUDE.md's "stale" note dropped;
  `cassan_caustic.log_probability`'s docstring now says `LOG_RHO_RANGE`;
  `fit_2l1s.py`'s import-time `t0_par` print guarded by
  `multiprocessing.parent_process() is None`, so spawned pool workers don't
  repeat it (they still re-run the setup `fit_joint_pspl`, a few s each).
- **`fit_2l1s.flux_residuals(A_ogle, A_moa)`** (user): the model-agnostic half
  of `residuals()` -- profile fs/fb, standardized residuals -- split out so a
  PSPL chi2 goes through the same code. `plain_fit`'s chi2 function kept as
  `plain_chi2_fn` (was discarded as `_`).
- **`scratch/compare_pspl_2l1s.py`** (user, with fixes): `run_pspl()` (3-param
  Nelder-Mead from `plain_fit`), `run_2l1s()` (Nelder-Mead polish of the
  rescaled Cassan chain's best sample, initial simplex = chain std per
  parameter), BIC with k=6/10. `slurm/compare.sbatch` (1 CPU, 4 h), added to
  `submit_all.sh` `afterok` on `pspl_235` and `cassan`.
- **`compare_pspl_2l1s.plot_comparison()`** (written by Claude, layout agreed in
  a quick question round): event season + zoomed peak with both fits overlaid,
  then one raw-residual row per model (shared y-limits) ->
  `scratch/2l1s/compare/O-03-BLG235_pspl_vs_2l1s.png`. Data converted to A
  with the 2L1S fit's profiled fs/fb; PSPL's predicted *flux* re-expressed on
  that scale, one curve per instrument (OGLE: `(fs_p A_p + fb_p - fb_2)/fs_2`,
  MOA: `1 + (fs_p/fs_2)(A_p - 1)`) -- each model calibrates the data
  differently, so "the data in A" is model-dependent.
- CLAUDE.md: new "Login node vs compute nodes (hypatia)" subsection under
  Setup and commands (what's safe on the login node, which imports secretly
  fit, the `srun --partition` line, which `.sbatch` to copy). A matching rule 7
  rewrite was drafted for the user, not applied (rules are user-only).

### Learned & open questions
- **Rescaled Cassan MCMC** (job 4872304, session 16's): best sample
  chi2=1521.45 (not comparable to 1643 -- different errors), `q`=0.0069
  (+12/-20), `rho`=0.00098(+12/-11), `s`=1.1196(+56/-54), `t_out` still
  +/-0.006 d. The `q` median moved onto Bond's early-caustic value (0.0070);
  `s`'s width grew ~10x, far more than a 1.19 error rescale explains. Only
  4800 samples (the full 3000 steps: 32 walkers x 2250 post-burn-in / thin 15 --
  corrected session 19, was misread as ~200 steps) but no autocorrelation
  check -- the posterior shape is weak evidence so far.
- **PSPL on the 2L1S footing** (srun, rescaled errors, no parallax):
  chi2=2121.61, t0=2847.815, u0=0.2145, tE=46.45 d. `fit_joint_pspl`'s own
  chi2 (OGLE in mag space, fs/fb free) at `plain_fit` = 2121.76 -- the
  flux-vs-mag-space linearization in `profile_flux()` costs 0.15 in chi2,
  negligible. Against the unpolished 2L1S best sample, Delta chi2 ~600 vs a
  BIC penalty difference of 4 ln N ~30: PSPL should lose decisively.
- The BIC is only as honest as its shared footing: same N points, same
  (rescaled) errors, same profiled flux, same (no) parallax. The existing
  PSPL pipeline's `fit_summary.dat` fails all but the last, which is why a
  new PSPL fit was needed. Caveat: K_OGLE/K_MOA were set at the 2L1S best fit
  (chi2/dof=1 there), so they scale Delta chi2 by ~1/k^2 but can't flip it.
- scipy's default Nelder-Mead initial simplex steps 5% of each value -- ~140 d
  for `t_in`/`t_out` ~2840. Fine from a grid, wasteful (0.8 s/eval) and
  basin-hopping-prone from an MCMC sample; use the chain's std instead.
- Cluster: plain `srun` fails ("No partition specified") -- pass
  `--partition=small-short`.
- **Verdict: 2L1S, decisively** (job 4883427): N=1535, chi2 PSPL 2121.61 vs
  2L1S 1520.70 (polished), BIC 2165.63 vs 1594.06, **Delta BIC = 571.6** in
  favour of 2L1S -- far past the ~10 "very strong" threshold. The penalty
  difference is only 4 ln N = 29.4. Still parallax-free on both sides.
- **The polish moved `q` onto Bond's best solution**: from the chain's best
  sample (chi2 1521.45) to `q`=0.00386, `rho`=0.00094, `s`=1.1195, `t_in`
  2833.3 -> 2835.19, for only 0.75 in chi2 -- Bond's 0.0039, not the
  chain median's early-caustic 0.0069. The likelihood is nearly flat along
  `q` here, consistent with the broad `q` posterior and the short chain not
  having converged.
- **The plot localises the Delta chi2**: PSPL's misfit sits almost entirely in
  HJD ~2835-2843 -- the caustic exit spike at 2842 (MOA to A~13, PSPL
  residuals up to ~+7) and the raised plateau between the two crossings (OGLE
  points above the PSPL curve). Outside it the two models' residual rows are
  near-identical. The two PSPL calibration curves nearly overlap, so PSPL's
  fs/fb end up close to 2L1S's.
- Housekeeping bug caught in review: `np.abs(bic_pspl - bic_2l1s)` would have
  thrown away the sign, i.e. the verdict itself; and `{a:.2f - b:.2f}` is a
  runtime format-spec error, not a subtraction.

### Next session
Confirmed with the user (quick question round):
1. ~~**Finish the PSPL vs 2L1S BIC verdict**~~ -- done later in session 17
   (Delta BIC = 571.6, see Learned). Original plan: read job 4883407's two chi2
   values, add the missing BIC / Delta BIC print to `compare_pspl_2l1s.py`,
   check the polished 2L1S params didn't drift from the chain's best sample,
   and write up the verdict with its caveats (the circularity in the error
   rescaling, no parallax in either model).
2. **Parallax in both models** (secondary): redo the BIC with parallax on for
   both, the strongest PSPL null. Blocked on the Cassan fit gaining parallax
   (`to_standard()` hardcodes `piE_N=piE_E=0`).
- Not scheduled: early-caustic `q` degeneracy (session 16's item 2); an
  autocorrelation check on the rescaled Cassan MCMC; moving
  `fit_2l1s.py`'s setup `fit_joint_pspl` out of import time.

## 2026-10-02 — session 18

### Built
- `compare_pspl_2l1s.plot_comparison()` saves at `dpi=300` (was 150); rerun as
  job 4894776 (5:22). Fit results identical to job 4883449 (Delta BIC 571.57),
  so the pipeline is deterministic end to end.
- **`fit_2l1s.py` no longer fits at import** (Claude, user-approved):
  `plain_pspl()` (`@cache`) runs the `fit_joint_pspl` bootstrap on first call,
  and `delta_s(t, piE_N, piE_E)` returns zeros when parallax is off. That's
  exact, because `delta_s` only enters multiplied by `piE`, so parallax-free
  callers (all of Cassan, the compare script) never trigger the fit.
  `_data_delta_s()` caches the data-epoch ephemeris. The `plain_fit`,
  `plain_chi2_fn`, `t0_par` and `delta_s*_{ogle,moa}` globals are gone, and
  `compare_pspl_2l1s.run_pspl(x0)` takes `plain_pspl()`'s fit.
- `plot_comparison()` prints both models' `(fs_ogle, fb_ogle, fs_moa)`.
  Verified by job 4895118: every chi2/BIC unchanged.

### Learned & open questions
- **Why the compare plot has two PSPL curves but one 2L1S curve**: the data
  are put into A with the 2L1S calibration, and PSPL's predicted *flux* is
  mapped back through it. The mapping differs by instrument. For OGLE it's
  affine, `(fs_p/fs_2) A_p + (fb_p - fb_2)/fs_2`: a scale plus an offset. For
  MOA it's a pure scaling about A=1, `1 + (fs_p/fs_2)(A_p - 1)`, so MOA is
  pinned at baseline because DIA flux has no blend term. If PSPL described
  both instruments with one consistent A(t), the two dashed curves would
  overlap, so the gap between them measures that inconsistency. Two sources:
  the blend-tE degeneracy (PSPL tE=46.5 d vs 2L1S ~65 d splits OGLE's
  baseline flux between fs and fb differently), and the per-instrument fs
  being free, since MOA samples the caustic spike and OGLE mostly doesn't. The
  gap is a few percent at the peak, so calibration isn't where Delta BIC comes
  from. The residual rows are a fair comparison: both models' display
  residuals are (flux residual)/fs_2, one shared denominator.
- **Calibrations, quantified**: PSPL `fs_ogle`=0.380, `fb_ogle`=-0.079,
  `fs_moa`=1019.8; 2L1S 0.225, +0.074, 616.3. PSPL's source is ~1.7x
  brighter in *both* instruments (fs ratio 1.685 OGLE, 1.655 MOA), the
  blend-tE degeneracy (shorter tE, less blending). Because the ratio is
  nearly the same for both, the two dashed curves overlap. PSPL's OGLE blend
  is *negative*, a mildly unphysical sign of the wrong model.

### Next session
Confirmed with the user (grilling rounds, 2026-10-02). The user writes the code,
and Claude guides and tidies up with ponytail afterwards.

1. **Rescaled Cassan MCMC on the cluster**: the full 3000-step run on rescaled
   errors (session 19: job 4872304 already was one -- see session 17's
   corrected note; only the autocorrelation check is missing). Submit it first, then work
   on 2 while it runs.
2. **Generic config-driven pipeline** (the main goal; it absorbs "parallax in
   both models"):
   - **Config**: one TOML per event (`configs/<short>.toml`, stdlib
     `tomllib`) giving data paths, coordinates, instruments, limb darkening and
     grid ranges. *No literature initial guesses.*
   - **Instruments**: a list. Each has a `kind` (`mag` -> fs+fb profiled; `dia`
     -> fs only), its own error rescale `K`, and a fixed linear limb-darkening
     coefficient. `profile_flux()`/`flux_residuals()` loop over the list
     instead of hardcoding OGLE/MOA.
   - **Models**: FSPL (`t0, u0, tE, rho, piE_N, piE_E`) vs 2L1S (those plus
     `s, q, alpha`), finite source + parallax + LD in both, fs/fb profiled.
     **Finite source via VBBinaryLensing** (new dependency); our own
     `binary_magnification_fs` stays as a cross-check. No lens orbital motion
     and no xallarap for now.
   - **Search, fully blind**: (i) an automatic FSPL fit; (ii) a 2L1S grid over
     `log s` in [-1, 1] step 0.05 x `log q` in [-6, 0] step 0.25 (1025 cells,
     these defaults overridable in the config). Both families run in each
     cell: Cassan (inner grid over sigma_in/sigma_out/t_in/t_out, times
     spanning the FSPL t0 +/- a few tE, looping over *every* caustic rather
     than a hardcoded index) and standard (16 alphas, t0/u0/tE/rho seeded from
     FSPL, local Nelder-Mead). Grid stage uses rho fixed at FSPL's rho, not
     point source. (iii) Distinct local minima of the Delta chi2(s, q) map ->
     full refinement with everything free. (iv) MCMC on every refined minimum
     within Delta chi2 <~ 10 of the best, so degeneracies show as separate
     modes. (v) Plot the Delta chi2(s, q) map.
   - **Likelihood**: Gaussian chi2 on rescaled errors throughout (O-03-BLG235
     convention), `K` derived at the best 2L1S fit; also report Delta BIC with
     `K` derived at the FSPL fit (the circularity matters for a ~2% signal).
   - Generalised code **graduates out of `scratch/`** (code and outputs
     together). Old O-03-BLG235-only scripts (multi-start,
     `compare_2l1s_fits.py`) stay in `scratch/` as history. The old PSPL
     pipeline (`mcmc_fit*.py`, `preprocess_binary_data.py`) is left alone,
     to be retired once O-05-BLG086 also runs as a config.
   - **Regression test**: O-03-BLG235 as a config must recover Bond's
     solution and a large Delta BIC (571.6 under the old point-source-PSPL
     footing; expect it to shrink somewhat against FSPL).
3. **OGLE-2005-BLG-169** (`O-05-BLG169`) through the generic pipeline:
   - Gould et al. 2006 data: 4 NASA Exoplanet Archive tables (Clear 74, I 341,
     I 137, R 31 points) for 5 telescopes, so one is missing or merged. Check
     this on download.
   - Bennett et al. 2015 data (Stanek MDM + SoDoPHOT CTIO V/I/H): the user is
     requesting it from the authors. It becomes a second config when it
     arrives.
   - Analyse both. Done = full FSPL and 2L1S fits plus the BIC verdict. The
     user is sceptical of the planet.
   - Literature (validation only, *not* seeds): s~1.02, q~6-8e-5, tE~42 d,
     t*~0.020 d (rho~5e-4), A_max~800, three near-degenerate alpha minima
     (~118, 88, 103 deg), and only the caustic exit is covered, by MDM's
     10-s cadence, with a ~2% signal.
- On the back burner: MOA-2019-BLG-008. Dropped for now: the early-caustic
  `q` degeneracy.

## 2026-10-05 — session 19

### Built
- **Autocorrelation check** in `scratch/cassan_caustic.run_mcmc()` (prints tau
  per parameter and nsteps/max(tau); saves the unflattened `chain` too). Rerun
  as job 4912132.
- **Config-driven pipeline, M1-M5 written** (see CLAUDE.md's new section):
  `input/O-03-BLG235.toml` (user), `event.py` (loader + per-instrument flux
  calibration: user-written, Claude-fixed; parallax offsets + error rescaling:
  Claude), `search.py` stages (i)-(v) (Claude, at the user's request),
  `slurm/search.sbatch`.
- **VBBinaryLensing 3.7.0** wrappers in `lc_models.py`
  (`fspl_magnification`, `binary_magnification_vbbl`), pinned in
  `requirements.txt`.
- `.vscode/settings.json`: default interpreter `.venv/bin/python` (Pylance had
  been on RHEL's system Python 3.9: no `tomllib`, no astropy).

### Learned & open questions
- **Session 17's "only ~200 steps" was a misreading**: 4800 samples = 32
  walkers x 2250 post-burn-in / thin 15, so job 4872304 was a full 3000-step
  run. Corrected in place (sessions 17/18 entries, CLAUDE.md).
- **The Cassan chain isn't converged**: tau ~110-230 steps (job 4912132), so
  3000 steps ~ 13 tau (want > 50). Same q median as before (0.0071), so the
  early-caustic-q posterior is still unquotable. search.py's MCMC defaults to
  12000 steps because of this.
- **M1 passed**: point-source PSPL at session 17's (t0, u0, tE) through the new
  loader gives chi2 = 2121.61 exactly. Treating OGLE's times as "Geocentric
  JD" (+light-travel correction, +7.4 min on the caustic-exit night) gives
  2121.53 -- PSPL can't tell; the 2L1S caustic exit (t_out +/- 8.6 min) can.
  The config now uses "Geocentric JD", as the archive header says.
- **VBBL conventions (M2)**: `BinaryMag2`'s frame = `binary_trajectory()`'s
  (COM origin, heavier mass left; 1e-13 vs `binary_magnification()`, no
  shift). `a1` is the u convention, I = I0 (1 - a1 (1 - sqrt(1 - r^2/rho^2))).
  `ESPLMag2` needs `LoadESPLTable(<pkg>/data/ESPL.tbl)` or returns 0 near the
  lens. Limb darkening does change `BinaryMag2` (MOA peak 12.09 -> 12.34 at
  a1 = 0.5). vs `binary_magnification_fs`: median 2e-15, max 5.4%.
- **Why VBBL is ~107x faster** (subagent, measured): ours spends ~90% on 20
  near-caustic points x 4000-point disk average x 14.5 us torch eigvals
  (~50 ms/point); VBBL contour-integrates the image boundary adaptively
  (~40 us/point, tens of root solves, polished roots in C++). Our caustic +
  gate overhead alone (80 ms) is ~9x VBBL's whole light curve. No cheap fix;
  ours stays a cross-check only.
- **M3 works** (1 s, 2123 FSPL chi2 calls): no parallax chi2 = 2296.81
  (t0 2847.79, u0 0.209, tE 47.6 d, rho 1.5e-4); parallax chi2 = 2289.21
  (piE_N 0.48, piE_E -0.37, u0 0.239, tE 43.5 d). k_FSPL = 1.42 (OGLE),
  1.17 (MOA). Cassan time candidates included 2835.7, 2840.8, 2842.0 --
  the anomaly-residual trick finds Bond's entry/exit blind.
- **M4 cost unknown**: one grid cell ran > 4 min single-core (Cassan inner grid
  ~3000 caustic-crossing trajectories per caustic is the suspect). Test job
  4913305 prints calls and ms/call per cell. The full run went out anyway:
  1025 cells / 24 cores is hours, not days.
- Cluster: `small-short` rejects 32 CPUs per job (`QOSMaxCpuPerJobLimit`);
  24 works. `/tmp` isn't visible from compute nodes (pipe scripts via stdin or
  keep them in the repo). `srun` output is block-buffered unless `python -u`.
- `time_fmt` typo traps caught in review: `"data\raw"` in a TOML basic string
  is a carriage return, and Windows backslash paths don't exist on Linux.

### Next session
Confirmed with the user (quick question round):
1. **Validate M3-M5 on O-03-BLG235** from job 4913330's output
   (`slurm/output/slurm-search-4913330.out`, `results/O-03-BLG235/`): map
   minimum near Bond's (s, q) ~ (1.12, 0.004)? refinement recovers his
   solution? MCMC converged (nsteps/tau > 50)? Delta BIC vs FSPL (expect
   below 571.6)? Fix what it surfaces; if cells were too slow (test job
   4913305 prints calls and ms/call), trim the Cassan inner grid first.
2. **Then M6: OGLE-2005-BLG-169 through the pipeline** to a 2L1S vs FSPL
   verdict: download the 4 NASA Exoplanet Archive tables (check the 5
   telescopes vs 4 tables), write `input/O-05-BLG169.toml`, submit
   `slurm/search.sbatch`. Literature (s~1.02, q~6-8e-5, ~2% signal on the
   caustic exit) is for validation only.

## 2026-10-06 — session 20

### Built
- **`search.py` grid fixed** (Claude): job 4913330 ran 16.5 h without finishing
  one cell and was cancelled. Cassan trials whose tE is outside 0.1-10x FSPL's
  now score inf before any chi2, and the Nelder-Mead polish skips all-inf starts.
  `run_grid()` uses `imap_unordered` (cell index passed through), so progress
  prints count finished cells, not the first-in-order one.
- **`search.py --stage=raw`** (Claude): `plot_raw()` -> `results/<short>/raw_lc.png`
  (full baseline + OGLE-derived zoom; `"mag"` instruments in their own relative
  mags, `"dia"` on a twin flux axis), then exit -- no fitting, login-node safe.
  The full run writes it first too.
- **OGLE-2005-BLG-169 data** (`O-05-BLG169`): `download_data.py` gains 4 NASA
  Exoplanet Archive tables (UID 0300030, Gould et al. 2006; user, Claude
  tidied -- files named by telescope, `NASA_BASE` double slash fixed);
  `dataset_names.txt` mapping (user); `input/O-05-BLG169.toml` (Claude).
- Submitted: O-03-BLG235 search (job 4922475) and O-05-BLG169 search (job 4922480).

### Learned & open questions
- **Why the grid hung** (srun timing, jobs 4922439/4922466): chi2 cost scales
  with the tE a Cassan start implies. Bond's cell: tE 4-527 d, 10-79 ms/call.
  Wide (0.8, -3)'s 1e-4 caustic: tE 1.6e4-1.6e6 d, 9.5-256 **s**/call (the
  source disk sits on the caustic at every epoch). (-1, -6)'s 1e-6-1e-8
  caustics: not one call in 20 min. Standard starts: 3 ms everywhere. With the
  guard, whole cells take 111 s (Bond), 340 s (wide), 171 s (corner); ~2.5 h
  for 1025 cells on 24 cores, and the first 250 cells came back in 5 min.
- At the extreme cells, best chi2 = 1536.0, i.e. N under FSPL-rescaled errors:
  those (s, q) are FSPL-equivalent, as they should be. Bond's cell is 1456.9
  before refinement (rho still FSPL's 1.5e-4, parallax off).
- **O-05-BLG169 data**: Auckland 0.35 m unfiltered (74 pts, one night), FTN
  2.0 m R (31, HJD 3491-3497), MDM 2.4 m I (137, ~one night), OGLE I (341,
  2001-2005 baseline at I ~ 19.4). Gould's 5th telescope (SMARTS, 22 pts) isn't
  on the archive; MDM's 137 vs the paper's 1025 images is probably binning
  (unverified) -- which matters, MDM carries the ~2% caustic-exit signal.
  Bennett 2015's re-reduction (requested from the authors) would help.
- **FTN's mags aren't total-flux magnitudes**: it fades 2.8 mag over HJD
  3493.1-3497.1 where OGLE fades 1.45 and PSPL allows <= ~1.6 (blending only
  shallows a fade). F_FTN ~ 8.6 F_OGLE - 6.9 (negative implied baseline flux):
  difference-imaging-like, reference frame taken while magnified. `kind="mag"`
  absorbs it via a free-sign fb (`flux_residuals` only rejects fs <= 0);
  `"dia"` would wrongly force A_ref = 1. Expect FTN's fitted fb < 0.
- `ld` for O-05-BLG169 is rough (0.53 I, 0.62 R, 0.60 clear, ~G-dwarf), not
  from the source colour.
- Cluster: piping srun output through `grep` block-buffers it (nothing showed
  for 25 min); don't. `scancel` is blocked for Claude by the auto-mode
  classifier -- the user cancels jobs.

### Next session
Confirmed with the user (grilling rounds, 2026-10-06). Claude writes the new code
directly this time.
1. **Read O-03-BLG235 first** (job 4922475, `slurm/output/slurm-search-4922475.out`,
   `results/O-03-BLG235/`). Done = a correctly converged minimum passing every
   diagnostic below, plus a light-curve fit that looks passable by the user's eye.
   Literature values are *not* a criterion.
2. **New diagnostics in `search.py`**: `plot_fit()` (each instrument's data in A via
   its own profiled fs/fb, best FSPL and best 2L1S overlaid, peak zoom, one residual
   row per model -- `compare_pspl_2l1s.plot_comparison()`'s layout, generalised to any
   instrument list); per-parameter chain trace plots; nsteps/tau > 50 and acceptance
   0.2-0.5 (already printed); corner plots (already written); each refined mode's
   Nelder-Mead chi2 agrees with its MCMC best sample to within ~1; per-instrument
   fs/fb printed with an fb-sign check.
3. **Then O-05-BLG169** (job 4922480) against the same done-check, including FTN's
   fitted fb < 0.
4. **Sensitivity test**: if the full O-05-BLG169 run completes with no bug, submit
   four drop-one runs in parallel (no OGLE / no MDM / no Auckland / no FTN), each as
   its own TOML with its own `short_name`.
5. **Follow-up**: check whether MDM's 137 archive points are binned from Gould's
   1025 images; keep chasing Bennett 2015's data.
- Not scheduled: `ld` from the source colour; a peak-night panel in `plot_raw()`.

## 2026-10-06 — session 21

### Built
- **Grid made constant-cost** (Claude, ponytail): `binary_magnification_vbbl(..., rho=0)` ->
  VBBL `BinaryMag0` point source; `chi2_binary` accepts rho = 0; `grid_cell()` scores point
  source (Binary still carries FSPL's rho to start refinement); Cassan abscissae offset half a
  step off the on-axis cusps; tE guard (session 20) removed; every finished cell checkpointed to
  `grid_partial.npz` (write-then-rename), resumed on restart, dropped when grid.npz is written.
- **Calibrated raw light curve**: `plot_raw()` now runs after the FSPL fit and shows every
  instrument in magnification via its own fs/fb (`event.profile_flux()` split out of
  `flux_residuals()`, new `event.to_magnification()`); log A only when max A > 50.
  `--stage=raw` therefore needs srun now (~1 min).
- **Output layout unified**: old `raw_lc/`, `fit_lc/`, `hist_plots/`, `corner_plots/` ->
  `results/<short>/pspl/{raw_lc,fit_lc,hist,corner}[_ogle_only].png`; `results/` gitignored;
  existing PNGs moved; README/CLAUDE.md/pspl_086.sbatch updated.
- **Diagnostics `(vi)`**: `diagnose()` / `--stage=diagnose` (reads refined.npz + chains, refits
  only FSPL): per mode nsteps/tau, acceptance (from the saved chain), Nelder-Mead vs MCMC-best
  chi2, `mcmc_mode*_trace.png`; per-instrument fs/fb with fb < 0 flagged; `plot_fit()` ->
  `fit_lc.png` (peak + anomaly zoom centred on the largest per-point chi2 gain). Also called at
  the end of every full search.
- **`distinct_modes()`**: tolerance-based mode dedup (0.02 dex s, 0.1 dex q, same u0 sign).
- **Concurrent MCMC modes** (optimization subagent, worktree, merged by Claude): refinement
  starts as separate Pool tasks; all modes' samplers on one shared Pool, one thread each;
  `save_mcmc()` split out.
- **Drop-one configs**: `input/O-05-BLG169-no{OGLE,MDM,Auckland,FTN}.toml`; variant-suffix note
  in dataset_names.txt. Submitted as jobs 4923976-79 (`search-no<X>`).
- graphify rebuilt (full, not incremental: `.graphify_python` pointed at a Mac path; now the
  conda install).
- Jobs: O-03-BLG235 search 4923458 + diagnose 4923690 done; O-05-BLG169 search 4923340 (old
  code, 5 serial modes, one a duplicate) still running, diagnose 4923689 queued afterok.

### Learned & open questions
- **Why the grid was slow (again)**: finite-source VBBL cost is heavy-tailed. On O-05-BLG169
  (FSPL rho = 1.8e-6, A ~ 800) < 1% of calls -- Cassan trials straight down the binary axis
  through the on-axis cusps (sigma = 0 / 0.5 pairs), tE 150-420 d, chi2 ~ 4e5 -- took 0.5-109 s
  each, ~half of every cell's time; cells 50-800 s vs 84-106 s on O-03-BLG235. Point source:
  ~11 s/cell, whole grid ~14 min. Per-event cutoffs like the tE guard are whack-a-mole; the
  fix is a bounded-cost model in every search stage. Proposed for automation: a `--stage=probe`
  that times ~20 random cells before any sbatch (not built).
- py-spy can't attach on the compute nodes (ptrace denied); it's still in .venv, unused.
- Bigger partitions don't help: emcee parallelism is nwalkers/2 = 16; large-short was full.
- **O-03-BLG235 search (new code) fails every done-check**: nsteps/tau 7-12 (tau ~ 600-1600),
  acceptance 0.08-0.21, and each mode's MCMC best is 30-155 below its Nelder-Mead chi2 --
  refinement stalls far from the minimum and the chains haven't converged (trace: drift in
  tE/alpha, alpha split into two walker groups, stuck walkers). Best sample chi2 = 1123.9 at
  s = 1.118, q = 0.0043, rho = 4.4e-4, tE = 123 d with piE_N = -0.94 (parallax-tE trade).
  Delta BIC (FSPL - 2L1S) = 281 / 231 even at the poor Nelder-Mead best. `fit_lc.png` draws
  refined[0] (Nelder-Mead), which misplaces the caustic peak -- should draw the overall best.
- **O-05-BLG169 refinement**: best family q ~ 1.0e-5, close/wide pair s = 1.34 / 0.75 (both u0
  signs), chi2 ~ 433.5 vs FSPL ~ 570; rho (1e-10..1e-5) and piE unconstrained. Anomaly panel:
  MDM's FSPL residuals bump at HJD 3491.93-3491.95 (the caustic exit), flattened by 2L1S.
- **Not only FTN is offset-scaled**: at the best 2L1S, MDM (fs 0.14, fb -0.93) and Auckland
  (fs 0.055, fb -0.25) also have fs + fb < 0, i.e. their archive mags aren't total-flux mags
  either. The free-sign fb absorbs it; their fs can't be read as source flux.
- Optimization agent: per-call time is all inside VBBL `BinaryMag2` (nothing to gain in
  Python); loosening RelTol shifts chi2 by 1.5-8 (rejected); concurrent modes 1.97x (2), 3.29x
  (4 modes) on O-05-BLG169, 2.49x on O-03-BLG235.
- **Pipeline vs Bond-seeded O-03-BLG235, same footing** (search.py chi2, FSPL-rescaled errors,
  VBBL with ld; plots `scratch/2l1s/compare/O-03-BLG235_{bond_seeded,pipeline_best}_fit.png`):
  session 17's Cassan polish converted and NM-polished = chi2 1102.3 (no parallax) / 1099.9
  (parallax, piE (0.45, -0.23)); pipeline MCMC best polished = 1119.7 (u0 0.051, tE 123 d,
  piE_N -1.23, alpha 211.6 deg), 1172.1 with parallax off. Same (s, q) (1.115 vs 1.118, 4.3e-3
  vs 3.9e-3), same caustic times (in ~2835.2, out ~2842.1), but a blended, long-tE trajectory
  propped up by large parallax -- ~20 chi2 worse. results/.../fit_lc.png shows refined[0]
  (q = 0.0196), which has no caustic entry at all. Acceptance test for goal 1: the unseeded
  pipeline reaches chi2 ~ 1100 on O-03-BLG235.

### Next session
Confirmed with the user (2026-10-06), in priority order:
1. **Fix refinement + MCMC convergence** in `search.py`: polish each mode from its MCMC best
   sample (Nelder-Mead stalls 30-155 chi2 short); `fit_lc.png` and the BIC use the overall best
   (refined or MCMC); emcee move mix (e.g. `DEMove` + stretch) and/or longer chains (concurrent
   modes make ~50k steps affordable). Rerun O-03-BLG235 until every done-check passes.
2. **Read the O-05-BLG169 runs**: full run 4923340 (old code; diagnose 4923689) and drop-one
   runs 4923976-79 (`results/O-05-BLG169-no*/`, logs `slurm/output/slurm-search-no*-*.out`):
   which instruments carry the q ~ 1e-5 signal; done-checks (expected to fail until 1 lands).
3. **`--stage=probe`**: time ~20 random grid cells / chi2 calls on one core before any sbatch,
   warn on a heavy tail or long projected wall-clock.
4. **Data follow-ups**: MDM binning (137 archive points vs 1025 images), Bennett 2015's data,
   and note in `input/O-05-BLG169.toml` that MDM/Auckland are offset-scaled like FTN.
- Housekeeping: py-spy in .venv is unused (uninstall); none of session 21 is committed.

## 2026-10-08 — session 22

### Built
- **Why the session-21 jobs hung, and the fixes** (Claude, ponytail): VBBL segfaulted in pool
  workers; `multiprocessing.Pool` respawned them and lost their tasks, so `map` waited forever
  (full O-05-BLG169 and noOGLE idle ~40 h). Fuzzing VBBL in subprocesses: NaN/inf inputs **hang**
  it forever (no segfault reproduced in isolation); noOGLE's FSPL rho had collapsed to 4e-15.
  Fixes: `search.pool()` = `ProcessPoolExecutor` (raises `BrokenProcessPool`); every chi2 rejects
  non-finite theta, rho < `RHO_MIN` = 1e-5 (rho = 0 allowed in 2L1S), |piE| > 5 (was MCMC-only),
  (s, q) outside the config grid box; VBBL wrappers return NaN on non-finite input; MCMC chains
  checkpointed every 200 steps and resumed (same mode only, `start` stored); grid/refined caches
  keyed on a config hash + `plain` + inner-search settings + K, stale chains deleted; grid errors
  cancel queued cells; asserts on empty minima/modes, finite FSPL chi2 and K.
- **Two review agents** (optimizer + architect, read-only), 4 rounds until both reported no
  remaining bugs: also fixed `event.load_instrument` validation (drop bad rows, sort, time sanity),
  `find_zoom_window` on no significant points, lazy torch import, BLAS threads = 1 in
  search.sbatch, `mcmc_fit.nelder_mead` (moved from search.py) now used by the old pipeline too,
  old-pipeline parallax fits no longer `abs(u0)` (prior -5 < u0 < 5; A_max/t_eff use |u0|).
  `scratch/check_search.py` self-check (guards, dead worker raises, checkpoint + resume).
- **Readable outputs**: `diagnose()` writes `summary.txt` (run identity, FSPL + best 2L1S with
  +/- from the nearest mode's chain, chi2, both BICs, K, fs/fb, all modes, done-checks) and a
  reworked `fit_lc.png` (caustic inset, text strip); BIC moved into `diagnose()`; overall best =
  refined or any chain's best sample (`overall_best()` folded in). `search.sbatch` takes `$2` =
  stage, so diagnose can be a dependent job (8 CPUs).
- **Parallax-only null searched properly** (`parallax_search()`): FSPL on a 0.25-step
  (piE_N, piE_E) grid x both u0 signs, best 3 minima refined; `fspl_parallax_map.png` with
  1/2/3-sigma contours and an MCMC-needed verdict.
- **Fair `fit_lc.png`** (after several wrong turns, below): all instruments in OGLE I magnitude,
  aligned by the 2L1S fit (published convention), both models as predicted OGLE magnitudes,
  residual rows in mag each aligned by its own model, shared axis.
- Grid inner search 8/2/300 -> 16/5/600 (`N_SIGMA`, `N_POLISH`, `STD_MAXFEV`); `N_REFINE` 10 ->
  30 -> back to 10. Configs `input/O-03-BLG235-fineq.toml`, `input/O-05-BLG169-fineq.toml` (log q
  step 0.1). Pipeline explainer page: https://claude.ai/artifact/HoAGxWtDdMs6dREayZ2a5a
- Jobs: O-05-BLG169 full/noMDM/noAuckland/noFTN and O-03-BLG235 rerun on the new code (noOGLE
  dropped: parallax unconstrained without OGLE's baseline, pins on |piE| = 5); diagnoses
  backfilled. Running at save: noMDM 4950111 (two modes stalled ~1 h each on single VBBL calls,
  diagnose 4950156 queued), O-03-BLG235-fineq 4954934 (grid ~6 h, diagnose 4955513 queued),
  O-05-BLG169-fineq 4955514 (diagnose 4955515 queued).

### Learned & open questions
- **Verdicts (conservative Delta BIC, K at FSPL; all MCMC unconverged)**: O-05-BLG169 131.8
  (chi2 575.0 vs 424.1, best s = 0.813, q = 3.5e-5, a close/wide x +-u0 family within 0.6 in chi2),
  noFTN 125.7, noAuckland 136.7 -- the planet signal survives dropping FTN or Auckland.
  O-03-BLG235 319.0, but its best is s = 1.18, q = 4.1e-4, *not* Bond's solution.
- **Why the grid missed Bond on O-03-BLG235**: Bond's trajectory scores chi2 1201 at the grid's
  own point-source footing (1104 with finite source) -- better than every one of the 1025 cells
  (best 1291) -- but the nearest cell (log q -2.5 vs Bond's -2.38) scores 1457 and is no local
  minimum. 16/5/600 alone changed no real cell (2.8x cost); 30 refinements found nothing (all
  best results from minima ranked 0-7). Log q step 0.1 *plus* 16/5/600: the cell at log q -2.4
  scores 1283 and refines to s = 1.126, q = 0.0042, alpha = 224.6 deg (Bond 1.120, 0.0039, 223.8)
  at chi2 1176 -- both changes are needed. The grid chi2(s, q) surface is noisy (60-80 between
  neighbours): the per-cell local search, not physics.
- **Parallax alone does not explain O-05-BLG169**: the gridded parallax-only fit improves on the
  two-start one (raw chi2 779.1 vs 790.8) and Delta BIC barely moves (131.3 -> 131.8). Its map is
  one long flat valley in piE_N (piE_E ~ -0.2) trading off with tE; the "N separate minima"
  verdict counts ripples along it and over-states multimodality.
- **Magnification is model-dependent** (blending degeneracy): the parallax-only FSPL has OGLE
  fs = 0.025, fb = 0.255, 2L1S fs = 0.107, fb = 0.173 -- same baseline (0.280) and peak flux,
  A differing ~4x. Plotting data "in A" therefore picks a model; the chi2 itself is in observed
  flux and fair. Cross-instrument alignment differs by ~0.04 mag between models (see Future
  developments).
- **O-05-BLG169's 2L1S leaves correlated MDM residuals**: in the anomaly window, runs test z =
  -4.2, lag-1 autocorrelation +0.59, chi2/pt 0.20 (MDM errors ~2.2x too large), the same wave as
  FSPL's at ~1/3 the amplitude. Candidates: a missed resonant solution (literature: s ~ 1,
  q ~ 6-9e-5, from memory -- check), MDM binning/smoothing (137 archive points vs 1025 images),
  rough limb darkening. The fineq run tests the first.
- **Why MCMC doesn't converge**: tau ~ 800-1400 steps (rho, alpha, q, u0, s slowest) vs 12000;
  curved degeneracies (u0 tE, rho tE at high magnification; s-q-alpha), linear sampling of
  decade-spanning q/rho, starts below the minimum (MCMC beats Nelder-Mead by 3-8 on O-05-BLG169,
  25-97 on O-03-BLG235), and on O-03-BLG235 split walker groups (acceptance 0.08-0.10).
- BIC caveats discussed: it penalises parameters, not the search (look-elsewhere), assumes
  independent correct errors (correlated residuals), and K at 2L1S is circular.
- Mistakes this session (Claude): reported the full run's Nelder-Mead best as 485 (it was the
  worst refinement printed; best 428.4); called magnification "different units"; drew the FSPL
  curve through one instrument's calibration, then raw, before the fair magnitude plot.

### Next session
Confirmed with the user (2026-10-08), in priority order:
1. **Read the two fine-q runs** (cheap, and decides the rest): O-03-BLG235-fineq (search 4954934,
   diagnose 4955513) -- goal 1's acceptance test, does the unseeded pipeline reach chi2 ~ 1100 in
   Bond's basin?; O-05-BLG169-fineq (search 4955514, diagnose 4955515) -- does it find the published
   resonant caustic (check the literature values first), and does the MDM residual wave go away?
2. **MCMC convergence** (session 21's goal 1, still open): polish each mode from its MCMC best,
   sample log q / log rho / log s, add DE moves to the stretch move, then longer chains.
3. **MDM residual wave**, if the fine-q runs don't remove it: free or colour-derived limb
   darkening; check whether MDM's archive points are binned/smoothed.
4. Housekeeping: resubmit noMDM (two modes stalled on single VBBL calls; resume works) instead
   of building a VBBL watchdog without a reproducer; make the parallax map's "N separate minima"
   merge ripples along one valley (require a chi2 barrier between minima); `--stage=probe` (grids
   now take ~6 h); uninstall py-spy from .venv.
- The shared source-flux ratio (Future developments below) stays future work, after convergence.
- None of session 22 is committed (session 21 was, at session start); suggested commits given to
  the user in chat.

### Future developments
- **Shared source-flux ratios across models (cross-instrument constraint).** Today every model
  profiles each instrument's fs/fb independently, so the source's flux ratio between instruments
  is a free number per model -- on O-05-BLG169, fs_OGLE/fs_MDM = 0.700 (FSPL + parallax) vs 0.672
  (2L1S). Physically it is one number (the same star through two telescopes/filters). The 4%
  freedom shifts MDM's OGLE-aligned points by ~0.04 mag between the two models' alignments, about
  twice the anomaly amplitude (+-0.02 mag), which is why `fit_lc.png`'s light-curve row can only be
  aligned by one model (2L1S) and each residual row aligns by its own. Fix: tie the ratio across
  models -- from a measured source colour (as published analyses do), or by requiring a common
  ratio in both fits. Gives one model-independent multi-instrument axis and stops either model
  absorbing residuals through that freedom. A model change, not a plotting tweak: `/grill-me` first.

## 2026-10-09 — session 23

### Built
- **Convergence, part 1** (Claude, ponytail ultra): `mcmc_fit.polish()` (Nelder-Mead restarted with a fresh simplex
  until a pass gains < 0.1), used by `search.refine()`; emcee samples `to_mcmc()` coordinates (t0, t_eff = u0 tE, tE,
  t_star = rho tE, piE, log s, log q, alpha) with a -2 log tE Jacobian (flat in u0, tE, rho; log-uniform in s, q --
  a prior *change* vs pre-23 chains, flat in s, q); DEMove 0.8 / DESnookerMove 0.2. Chains still saved physical.
- **Crossing vs near miss** (grilled): grid cells keep both families' best (`fam_chi2`/`fam_theta`); both refined
  at every minimum (+ mirrors); `track()` + `caustic_crossing()` classify by outcome (source centre crosses a caustic
  in the data span; closest approach / rho for near misses); class splits `distinct_modes()`; summary.txt: one
  overall line + one per refined minimum, MCMC crossing fraction; self-check covers it.
- Scratch: `ld_test.py` (free per-band LD), `probe_fs_grid.py` (fully finite-source cell cost). One-off checks
  (noFTN solution on all data, point- vs finite-source at fixed (s, q)) ran from the scratchpad, not kept.
- **Not merged -- worktree `.worktrees/fs-grid/`** (holds all of the above + these; jobs re-read search.py when they
  spawn pools, so it waits): finite-source grid (`finite_grid(plain)`: rho >= |u0|/10; point-source Cassan screen,
  every polish fits rho from t_star/tE; per-cell call timing in the progress line, grid.npz and summary.txt);
  `chi2_binary`: 0 <= rho < RHO_MIN = exact point source, rho > RHO_MAX = 0.1 rejected (grid, refinement, MCMC);
  modes table `psfrac`; alpha bounded to (alpha0 - pi, alpha0 + pi] in `log_prob`. Self-check passes on it.
  `scratch/_fs_cell_test.py` there is temporary (don't merge). Merge once 4967231 and 4967233 have spawned their
  refinement pools (~16:30 on 2026-10-09), then remove the worktree.
- noMDM: cancelled 4950111 (modes 0/12 stalled ~23 h on VBBL calls) and its broken diagnose; session 22's diagnose
  (`git show f605789:search.py`) run on the saved outputs instead.
- Jobs at save: 4967231 O-03-BLG235-fineq two families (stretch only -- it loaded search.py 34 s before the DE
  edit); 4967206 O-05-BLG169-fineq convergence-only rerun -> backup 4967232 (to `session23a/`) -> 4967233 two
  families + DE (point-source grid, the user's choice); 4967458 finite-source cells at the exact (s, q) (see below).
  Session-22 fine-q outputs backed up in `results/<short>/session22/`, 4967205's in `results/O-03-BLG235-fineq/session23a/`.

### Learned & open questions
- **Restarted Nelder-Mead works**: O-03-BLG235-fineq Nelder-Mead 1166 -> 1101.3 (MCMC best 1100.1); the +u0 mirror
  is now a real second mode (1102.2). Burn-in gone (median chi2 flat from the first tenth, best + 7.6). But mixing
  is still slow and uniform: tau 500-1200 on *every* parameter, acceptance 0.14-0.19, no stuck walkers, q unimodal
  (0.0032-0.0050, no early-caustic) -- the curved posterior the stretch move handles badly; t_eff/t_star didn't help
  this low-magnification event. DE moves untested so far. N_eff ~ 550 already; 50 tau is about trusting tau.
- **O-05-BLG169's planet rests on MDM alone**: noMDM Delta BIC -5.5 (K at FSPL) / -2.7 vs +131.8 with all data
  (noFTN 125.7, noAuckland 136.7); without MDM the 2L1S fits OGLE baseline noise (q 2e-5..9e-3).
- **Limb darkening isn't the MDM wave**: free per-band LD gains 2L1S 3.1 (3 params), runs z -4.18 -> -4.19, I-band
  a1 -> 0.125 (unphysical: absorbing something else); FSPL's run to the bound. Binning stays the lead (MDM's 137
  points are a near-uniform 1.5 min cadence vs 1025 images in the paper; chi2/pt ~0.2, lag-1 ~0.5).
- **The full-data search missed a better solution**: noFTN's resonant crossing (s 0.995, q 4.4e-6, rho 3.6e-4),
  polished on *all* data: chi2 422.28 vs the full run's 424.14 (near miss, 0.87 rho). FTN prefers the near miss
  (+4.7), MDM the crossing (-5.7). The MDM wave shrinks (runs z -3.8 -> -2.8, lag-1 0.59 -> 0.47) but stays.
  A crossing and a near miss within 2 chi2: "close" by today's rule.
- **Why the grid missed it -- point source is wrong for this event**: at fixed (s, q), parallax off, from the true
  trajectory: finite 422.8 / point 829.7 (crossing), 424.6 / 1035.3 (control); the grid scored them 512.8 / 498.3
  by distorting trajectories, ranking the wrong way round. rho ~ u0 here, so the whole peak is finite-source.
  O-03-BLG235 (u0 ~ 100 rho) was the wrong event to validate the point-source grid on (session 21).
  FSPL t_star isn't a clean observable: 0.0045 d (plain) vs 0.014 (parallax FSPL) vs 0.014-0.040 (2L1S).
- **Finite-source grid, first test** (worktree code, nearest grid cells): ~5.5 min/cell (5.5x point source, no heavy
  tail: longest call 1.3 s; full O-05-BLG169 grid ~9.5 h on 24 cores), but cells scored 534.5 / 477.6 vs truths
  422.8 / 424.6 -- the cells sit at neighbouring (s, q) (s 1.000 vs 0.995), so search failure and grid spacing
  aren't separated yet: 4967458 reruns at the exact (s, q). **And `finite_grid()` returns False on O-05-BLG169**
  (rho/|u0| = 0.0854 < 0.1): the threshold must change before the switch does anything here.
- MCMC parametrisation checked: proposal, likelihood and prior consistent (likelihood invariant, -2 log tE is the
  right Jacobian); alpha's flat unbounded prior was improper (hence noMDM's +/-80000 deg) -> bounded in the worktree.
- noMDM's fit_lc.png colours by instrument *position*: Auckland inherits MDM's orange (open: colour by name).
- Mistake (Claude): quoted t_star = 0.014 d as "the" FSPL value (parallax FSPL) when the grid would use plain's
  0.0045 d; caught by the probe's first line. Also crashed ld_test's first submit on an untested summary parser.
- `finite_grid()` threshold set to rho >= |u0| / 20 in the worktree (user, at save).
- graphify not refreshed: session 23 added functions inside existing files; refresh once after the worktree merge.

### Next session
Confirmed with the user (2026-10-09), in priority order:
1. **Merge `.worktrees/fs-grid/`** into the main tree (if not done on 2026-10-09 after ~16:30: check 4967231 and
   4967233 have spawned their refinement pools), drop `scratch/_fs_cell_test.py`, `git worktree remove`, then
   graphify `--update`.
2. **Validate the finite-source grid**: read 4967458 (finite cells at the exact (s, q); truths 422.8 / 424.6). If
   cells still miss, improve the per-cell search (polish budget, more screen candidates) before a ~9.5 h grid; then
   full O-05-BLG169-fineq (pass: the resonant-crossing cell is a local minimum and refines to <~ 423 unaided) and
   O-03-BLG235-fineq as the regression test (Bond's basin, ~1100).
3. **Read today's reruns**: 4967231 (O-03-BLG235 two families: crossing report), 4967206 (O-05-BLG169 convergence
   change), 4967233 (two families + DE: does it reach the 422 crossing?); rerun O-03-BLG235's MCMC alone with the DE
   moves (grid/refined cached) as the clean A/B.
4. **MDM**: is the unbinned MDM photometry (Bennett et al. 2015) available? Gould et al. 2006's s, q, and does their
   source cross the caustic?
5. **Convergence part 2** (after 3): does O-05-BLG169's 2L1S need parallax (refit with it off); 64 walkers /
   longer chains; nested sampling (dynesty) as the principled multimodal + evidence option -- `/grill-me` first.
6. Housekeeping: colour instruments by name in fit_lc.png; uninstall py-spy; commits (user).
- Stretch, if time: start the codebase improvement plan -- not yet scoped, `/grill-me` it first.

## 2026-10-09 — session 24

### Built
- `scratch/ld_test.py --scan`: 2L1S geometry fixed at the session-22 fine-q best, one LD coefficient shared by every
  instrument scanned over [0, 1] (step 0.05; fs/fb profiled); per-instrument chi2 table, MDM night-1 wave stats,
  `scratch/ld_test/O-05-BLG169_ld_scan.png` (MDM flux + models at a = 0, 0.25, 0.45, 0.75, 1, and model minus best
  in sigma). `--free0`: the 2L1S + per-band-LD polish alone, LD started from 0 (`..._mdm_residuals_free0.png`).
- **Merged `.worktrees/fs-grid/`** (session 23 goal 1) into the main tree after 4967233 entered refinement:
  the worktree's diff vs 8464027 applied cleanly as a patch on top of the uncommitted inset-placement change;
  check_search.py passed; graphify code graph refreshed (`graphify update .`; docs not re-extracted). The
  worktree directory (Claude made it in session 23, not the user) is still there: Claude's `git worktree remove --force
  .worktrees/fs-grid` was blocked by the permission classifier (irreversible); only `scratch/_fs_cell_test.py`
  (meant to be dropped) is unmerged.
- **Free LD in search.py** (as agreed below): `Event.ld_prior` ((band, mean, sigma) per free band, from optional
  per-instrument `ld_sigma`; `load_event` raises if one band's instruments disagree), `event.with_ld()` /
  `ld_penalty()`. A fit is a *vector*: model fields then one LD per free band (`as_fspl()`/`as_binary()`,
  `labels()`, `ld_start()`); fspl_A/binary_A/chi2_* slice it, a bare FSPL/Binary keeps the config's LD (so the
  grids, fit_fspl and fspl_cell are unchanged). chi2_* stay data-only and reject LD outside [0, 1];
  refine_fspl/refine minimise chi2 + LD prior, log_prob adds it; refined.npz chi2 and chain log_prob carry the
  prior term, summary/BIC chi2 don't. to_mcmc/from_mcmc take/return arrays with LD appended; chains save their
  `labels`, which save_mcmc/plot_trace/diagnose read; distinct_modes returns fit vectors; BIC k = len(fit vector).
  `ld_sigma = 0.1` added to all six O-05-BLG169 configs. check_search.py: case 5 (free LD). Smoke run:
  `scratch/ld_smoke/O-03-BLG235-ldsmoke.toml` (3x3 cells around Bond, n_alpha 4, LD free; outputs in
  scratch/ld_smoke/out/ via short_name "../scratch/ld_smoke/out"), job 4967727.
- **Every search output regenerated** (user's call, overriding the agreed wait for goal 2 on the O-05 configs):
  all 7 configs (noOGLE stays dropped) recompute their grids -- O-05-BLG169's keys changed (ld_sigma), O-03's
  grid `settings` gained the finite flag. Each search is `afterok` on the smoke run 4967727 and on a backup of its
  folder's top-level files to `results/<short>/pre24/` (4967743; O-05-BLG169-fineq's 4967735 waits `afterany` on
  4967233, which writes that folder). Searches: O-03-BLG235 4967744, -fineq 4967745, O-05-BLG169 4967746,
  noAuckland 4967747, noFTN 4967748, noMDM 4967749, fineq 4967742. O-05 grids are finite source (~4 h / 1025
  cells, ~9.5 h fineq on 24 cores) and may need redoing after goal 2 (per-cell search missed a control solution:
  468.7 vs 424.6, 4967458). The clean O-03-BLG235 DE A/B (MCMC alone on cached grid/refined) is no longer
  possible: its grid recomputes.
- `scratch/mdm_systematics.py`: MDM night-1 fractional residuals at the session-22 best vs airmass (Kitt Peak) and
  reported error, wave stats after removing a linear trend in each, Lomb-Scargle (`..._mdm_systematics.png`).

### Learned & open questions
- **Fixed geometry**: best shared a = 0.45 (MDM alone also 0.45), total 423.70 vs 424.14 at the config's 0.53; a = 0
  428.75, a = 1 446.49. The MDM wave survives every a (runs z <= -3.8, lag-1 >= +0.59). LD's model change has fixed
  nodes (~3491.902, .947, .976) and a ~0.09 d period; the data wave is ~0.045 d, peaking near an LD node -- no linear
  LD can make it.
- **LD free with geometry free is start-dependent**: from 0 -> chi2 419.67, LD (I, clear, R) = (0.003, 0.06, 0.049);
  from the config (session 23) -> 420.87, (0.125, 0.545, 0.674). LD is unconstrained here and trades against rho
  (0.98e-3 vs 1.02e-3) and s; < 4 chi2 for 3 parameters. Runs z -3.5: the wave stays.
- **MDM wave vs systematics**: 127 points at a uniform 1.46 min cadence (no gaps > 1.6 min), airmass 2.18-2.62 all
  night (smooth, minimum ~3491.955). Residual rms 0.45% vs reported errors ~1.00% (nearly constant, 0.94-1.04%:
  carry no seeing information; errors ~2.2x too large, hence chi2/pt 0.2). corr with airmass -0.09, with error
  -0.12; removing a linear trend in either leaves runs z -4.2 / -3.7, lag-1 +0.59: not airmass-driven. Lomb-Scargle
  peak 70.7 min (FAP 4e-12 is meaningless: white noise assumed, only ~2.5 cycles in 3 h). Seeing-dependent blending
  at airmass > 2.2 in a crowded bulge field can't be tested without a seeing column. The uniform 1.46 min cadence
  also weakens session 23's "binned" reading of MDM's 137 points.
- **Binary-source orbital motion (xallarap) can't make a ~1 h wobble**: a K5 dwarf's minimum (Roche-filling)
  period is ~6.4 h for any companion mass. Ignoring that, a 2% wobble needs ~0.04 R_sun of reflex (~0.06 rho; the
  light curve's slope is ~340 ln F per theta_E), i.e. M2 ~ 0.07 M_sun at a separation of 0.46 R_sun -- inside the star.
- Auckland's chi2 jitters ~0.5 between neighbouring a at fixed geometry: VBBL RelTol noise floor.

### Free-LD design (agreed via grilling 2026-10-09; implemented above)
1. Optional `ld_sigma` per `[[instruments]]` entry: LD free iff set, one coefficient per `band`, Gaussian prior
   (mean = config `ld`, sigma = `ld_sigma`), bounded [0, 1]; instruments in one band must agree (load_event raises).
2. Both grids ((s, q) and the FSPL parallax grid) keep LD fixed at the config values; cache key stays the whole-file
   hash.
3. LD free in the parallax FSPL's all-free refinement (so K is derived with LD free -- grid recomputes), 2L1S
   refinement (Nelder-Mead on chi2 + prior penalty) and MCMC (penalty in log_prob, LD appended to the MCMC
   coordinates). Reported chi2 data-only; BIC k counts the LD parameters in both models; summary, modes table and
   corners show them. check_search.py gets a case for the coordinates and the prior.
4. `ld_sigma = 0.1` in every O-05-BLG169 config (base, fineq, drop-one); O-03-BLG235 stays fixed.
5. First full run together with the finite-source grid (session 23 goal 2), not on the point-source grid --
   superseded by the user at save: all 7 configs rerun now (Built).
- Smoke run 4967727 at save: parallax FSPL refinement with LD, K, grid and refinement (I-band LD 0.5 -> 0.592 in
  one start) all ran; MCMC + diagnose still running -- not yet verified end to end.
- Ideas from brainstorming, not pursued: a binary source (2L2S) can add one bump of width ~ t_star (= 0.04 d here,
  the wave's scale) but not a train of oscillations; 1L2S (no planet) is the classic alternative to a planetary
  anomaly (Gaudi 1998) -- a separate, blind-search question.

### Next session
Confirmed with the user (2026-10-09), in priority order:
1. **Smoke run 4967727**: MCMC + diagnose with free LD (summary LD lines, `ld_*` corner/trace columns, modes table).
   If it failed, the 7 reruns never start (afterok): fix, resubmit them.
2. **Read the 7 reruns** as they land: O-03-BLG235 / -fineq (regression: Bond's basin ~1100 under current code;
   -fineq vs 4967231 is a near-clean DE vs stretch comparison -- same point-source grid settings bar the finite
   flag); O-05-BLG169-fineq = goal 2's pass test (resonant-crossing cell a local minimum, refines to <~ 423
   unaided), do the LD posteriors leave their priors / trade with rho, does the MDM wave survive; drop-one configs:
   is the planet still MDM-only with free LD?
3. **Read 4967233** (two families + DE, point-source grid; backed up in `results/O-05-BLG169-fineq/pre24/`): did it
   reach the 422 crossing?
4. **If O-05-BLG169-fineq misses**: improve the finite-source per-cell search (polish budget, screen candidates),
   rerun the O-05 configs.
5. **MDM**: periodogram check (`scratch/mdm_systematics.py`) on the 422 crossing solution; the original MDM
   photometry with seeing (Gould et al. 2006 / Bennett et al. 2015)?
6. **Proper LD priors**: Claret coefficients from the source colour instead of the rough 0.53/0.60/0.62.
7. **Convergence part 2** (from session 23): does O-05-BLG169's 2L1S need parallax; 64 walkers / longer chains;
   dynesty -- `/grill-me` first.
8. Housekeeping: Claude -- remove its session-23 worktree (`git worktree remove --force .worktrees/fs-grid`,
   blocked this session: needs the user's approval), colour instruments by name in fit_lc.png, uninstall py-spy;
   user -- commits.
- Stretch: **1L2S** (binary source, no planet) as the alternative to O-05-BLG169's planet -- `/grill-me` to scope.
- Stretch: the codebase improvement plan (not yet scoped, `/grill-me` first); today's fit-vector refactor
  (`as_binary(...)` throughout diagnose()) is a natural candidate to tidy.

## 2026-10-10 — session 25

### Built
- **Why the O-05 grids stalled** (diagnosis, no ptrace on compute nodes: `ptrace_scope = 3`, py-spy can't attach):
  `scratch/stall_probe.py` (one grid cell in-process, every chi2's theta logged before the call) and
  `scratch/vbbl_point_probe.py` (one theta's VBBL calls timed point by point); logs + `one.py` / `variants*.sh`
  (single BinaryMag2 call under `timeout`) in `scratch/stall_probe/`. Two causes, see Learned.
- **Fixes** (user's choice, Claude implemented): every O-05-BLG169 config `log_s = [-0.7, 0.7, 0.05]` (s 0.2-5; was
  0.1-10 -- also bounds s in refinement/MCMC via the grid box); `Event.tE_max` (default inf) = `TE_FACTOR` (5) x the
  parallax-free FSPL tE (~210 d), rejected in `chi2_binary` -- Cassan screen starts past it score inf and are dropped
  before polishing (the "skip absurd-tE starts" fix comes free); `TE_FACTOR` joins the grid's `settings`.
  `run_grid()` uses `pebble.ProcessPool` (new dependency, 5.2.3): a cell past `CELL_TIMEOUT` = 1800 s is scored inf
  (logged by (log s, log q)), its worker killed and respawned; a dead worker still raises. Other pools unchanged.
- `check_search.py` case 6 (tE ceiling; a 2 x 2 grid with a 2 s timeout times out every cell and returns); case 5
  fixed (broken since session 24: the config's own `ld_sigma` made the test's TOML a duplicate key). Passes.
- Cancelled (user) every running job: 4967746-49 (O-05 base/noAuckland/noFTN/noMDM, grids stuck at 1015/999/1016/49
  of 1025 cells), 4967233 (fineq two families + DE: refinement silent 25 h), and the pending 4967735 / 4967742.
  Backed up each O-05 folder's top-level files to `results/<short>/pre25/`; resubmitted 4981641 (O-05-BLG169),
  4981642 (noAuckland), 4981643 (noFTN), 4981644 (noMDM), 4981645 (fineq), all on the new code + configs.
- O-03-BLG235 configs trimmed to s 0.2-5 too (user, at save); backed up to `pre25/`, resubmitted 4981646 (O-03-BLG235),
  4981647 (-fineq): grids recompute (key + `settings` changed).
- Read before cancelling: smoke run 4967727 finished end to end with free LD (session 24 goal 1); O-03-BLG235 /
  -fineq (4967744/45) both land in Bond's basin (s 1.121, q 0.0041/0.0042, rho 0.00095/0.00097, alpha ~224.8 deg),
  MCMC NOT CONVERGED; not compared further.

### Learned & open questions
- **Not memory, not a gradual slowdown**: median cell flat (~240-265 s) the whole run, workers flat ~250 MB RSS at
  99% CPU (state R). Single cells hang; `as_completed` hides them until only they remain, and each one takes a worker
  for good (noAuckland's middle stretch slowed as workers were lost). Stuck cells were all extreme topologies:
  s ~ 9-10, or s ~ 0.18-0.25 at large q; noMDM's large rho (2.1e-3) put all 24 workers on close cells at once.
- **VBBL hang (wide)**: s = 10, q = 5.6e-4, rho 9.7e-5, source ~0.7 rho from the primary (A ~ 2e4): BinaryMag2
  never returns at RelTol 1e-3 (also 2e-3, 3e-3, 5e-3; Tol up to 1 irrelevant), returns in 0.4 s at 1e-2. Same
  geometry vs s: 0.055 s (5), 0.19 (7), 0.67 (8), 4.0 (9), hang (10); a little farther from the primary, instant;
  mirrored to s = 0.1, 0.03 s. Reading (not verified in VBBL's source): the error estimate has a precision floor that
  grows with s and VBBL 3.7's contour refinement has no iteration cap.
- **Cassan tE runaway (close)**: noMDM cell (s 0.1, q 0.03): 98% of chi2 calls had tE > 500 d (up to 2.3e6 d), rho
  pushed to ~RHO_MIN, ~2 s per call -- a tiny caustic crossed in ~1 d implies an enormous tE. Slow, not hung.
- Not yet probed: the base run's stuck close cells at q = 1 (s ~ 0.18) -- assumed the tE mechanism.
- Refinement and MCMC have no timeout (a hung VBBL call there still blocks to the 2-day limit); 4967233's silent
  refinement may have been one.
- Mistake (Claude): ran `find /` on the login node looking for VBBL's source (stopped after ~2 min).

### Next session
Confirmed with the user (2026-10-10), in priority order:
1. **Read the 7 reruns** (4981641-47): any `[grid] ... timed out` cells (which, how many); did any job stall after
   the grid; O-05-BLG169-fineq = session 23's pass test (resonant-crossing cell a local minimum, refines to <~ 423
   unaided); free-LD posteriors (leave their priors? trade with rho?); MDM wave; drop-one configs: is the planet still
   MDM-only with free LD; O-03-BLG235 / -fineq: still Bond's basin (~1100) under the s trim + tE ceiling.
2. **Keck mu recheck**: `scratch/keck_mu_check.py` on the new outputs (memory: keck-mu-check-pending); if t* still
   disagrees with Keck's 0.0230 +/- 0.0022 d, the off-by-default proper-motion prior experiment (refinement/MCMC only).
3. **Timeout for refinement**, only if a rerun stalls after the grid: refine()'s pool to pebble with a per-start
   timeout (MCMC stays checkpoint-bounded).
4. **Carry-overs** (sessions 22-24, still open):
   - finite-source per-cell search (polish budget, screen candidates) if fineq misses the 422 crossing;
   - MDM: periodogram (`scratch/mdm_systematics.py`) on the 422 crossing; original MDM photometry with seeing
     (Gould et al. 2006 / Bennett et al. 2015)?; Gould 2006's s, q and does their source cross the caustic?;
   - proper LD priors: Claret coefficients from the source colour;
   - convergence part 2: does O-05-BLG169's 2L1S need parallax (refit with it off); 64 walkers / longer chains;
     dynesty -- `/grill-me` first; O-03-BLG235's MCMC is still NOT CONVERGED;
   - parallax map's "N separate minima": merge ripples along one valley (require a chi2 barrier); `--stage=probe`;
   - housekeeping: Claude -- remove `.worktrees/fs-grid/` (needs the user's approval), colour instruments by name in
     fit_lc.png, uninstall py-spy (useless here: ptrace_scope = 3); user -- commits (sessions 23-25 uncommitted).
- Stretch: **1L2S** (binary source, no planet) as the alternative to O-05-BLG169's planet -- `/grill-me` to scope.
- Stretch: the codebase improvement plan (`/grill-me` first; the fit-vector `as_binary(...)` calls in diagnose()
  are a candidate).
- Future (session 22): shared source-flux ratios across models (cross-instrument constraint) -- a model change,
  `/grill-me` first.
- graphify not refreshed: session 25 changed one function (`run_grid`) and added a field; no architecture change.

## 2026-10-12 — session 26

### Built
- **VBBinaryLensing 3.7 -> VBMicrolensing 5.6.1** (grilled; Claude implemented): `lc_models._VBM`,
  `binary_magnification_vbm` (renamed, one caller), same `RelTol` 1e-3 and ESPL table; requirements pinned;
  `search.py`'s cache `key` also hashes the VBM version (a backend change recomputes). Gate
  `scratch/vbm_check.py` (job 4985221): VBBL's s = 10 hang returns in 6.2 s under VBM (identical A at s 5-9);
  point-source frame vs our numpy solver 1e-11-1e-6; chi2 of the top 3 refined solutions of 5 searches VBM vs
  VBBL |diff| <= 0.004 (VBBL reproduces the stored chi2 exactly), same speed; check_search passes.
  VBBinaryLensing then uninstalled (vbm_check.py and stall_probe/one.py no longer run). No refinement timeout
  (session 25 goal 3): VBM returned on the hang case.
- **Finite source always on in the grid polish**: `finite_grid()` deleted (the user: finite by default, only
  active near caustics -- which BinaryMag2 does per point). Under VBM the parallax-free FSPL refit landed on
  rho 2.7e-5 vs 1.06e-4 (chi2 795.77 vs 795.82), flipping O-05-BLG169 to a point-source grid.
- `TE_FACTOR` 5 -> 2 (user): a resonant Cassan polish ran ~5 s/call at tE 187 d (< 5 x 42 d) under VBM.
- `CELL_TIMEOUT` 1800 -> 7200 s; grid caches record `timed_out` per cell and a larger limit retries exactly
  those cells (pre-26 caches: both families inf = killed at 1800 s). check_search case 6 covers retry + reload.
- `plot_fit()`: anomaly window centred on the gain-weighted median time (was the single best point -- one OGLE
  point left of all MDM data); `anomaly=(lo, hi)` override; the FSPL residual row draws 2L1S - FSPL per
  instrument (black = reference). `zoom_utils.save_fig()`: every plot (18 call sites) stamps "generated <time>".
- `scratch/drop_one_with_all.py` (generalised from noftn_with_ftn.py): `--dir`, `--xlim`, `--t0-par`, `--polish`
  (search.refine() on all data, one start); outputs in scratch/drop_one/. `scratch/stall_probe.py` reuses the
  run's own `plain` and applies the tE ceiling.
- Jobs: cancelled 4981643/45 (noFTN/fineq, refinement silent 23-33 h). Backed up every results folder to
  `pre26/`; reran all 7 configs (O-03 4985284/85; O-05 4985286-90, dependency on O-03 dropped). Base and noFTN
  cancelled after their grids (12 / 16 cells timed out, 5-6 of them in the resonant core) and resubmitted on
  the retry code: 4985716 (O-05-BLG169), 4985717 (noFTN). Running at save: those two, 4985287 (noAuckland,
  ~13 h of grid left), 4985290 (fineq, ~5 h of grid left, not yet at the core), self-check 4985704.

### Learned & open questions
- **VBBL's timeouts sat on the solution**: the session-25 reruns timed out 189 (base) / 445 (fineq) / 196
  (noFTN) cells, incl. every resonant-core cell around the known crossing. Under VBM + TE_FACTOR 2: base 12,
  noFTN 16, noMDM 0 -- but the core cells (log s +-0.05, log q -5.25/-5.0) still pass 30 min: slow
  finite-source resonant calls (longest 50-70 s), not hangs. Hence the 2 h retry.
- **The resonant family beats the near miss on all data**: noFTN's session-22 solution polished on all four
  instruments -> chi2 421.35 (s 0.995, q 4.3e-6, rho 3.5e-4, tE 40.0) vs the full run's best 423.78 (near
  miss, s 0.796, q 4.4e-5). Per instrument (2L1S): OGLE 302.5 / MDM 27.5 / Auckland 73.1 / FTN 18.2 vs
  304.3 / 32.3 / 73.5 / 13.7. MDM night-1 runs z -3.47 (near miss -4.54): the wave shrinks, not gone.
- **noAuckland's crossing (s 1.003, q 2.9e-6) removes the MDM wave but Auckland rejects it**: frozen, all data
  471.2 (MDM 19.1, runs z -0.07; Auckland 133.9/74); polished 437.8 (Auckland 94). Its caustic exit puts a
  ~0.05 mag shoulder at ~3492.12-3492.18 that Auckland's points run through without following.
- **Literature** (both papers read): Gould et al. 2006: q = 8e-5, b = 1.02, rho 4.4e-4, tE 42.3, OGLE blend
  I_b = 19.8 (source ~20.64); Bennett et al. 2015 (HST): s 1.019 / 0.983, q 5.9e-5, I_s = 20.592. Our 2L1S:
  I_s 20.40, I_b 19.93 (close); our FSPL + parallax: I_s 21.57, I_b 19.04 (far off -- why its alignment
  differs ~0.04 mag between instruments). **Our resonant q (3-4e-6) is 15-20x below theirs**; their MDM is a
  1025-image reduction vs our 137 archive points. Both papers plot 1L as the planet model with the planet
  removed (same t0, u0, tE, rho and fs/fb): one exact curve, no blending conflict.
- **O-03-BLG235 base (log q step 0.25) missed Bond's basin** this run: s 0.935, q 0.0112, 1107.3 (session 25:
  Bond's, ~1100.1). -fineq still finds it (s 1.121, q 0.0043, 1101.4). Not diagnosed.
- noMDM (done): best 2L1S is the resonant family (s 0.991, q 3.2e-6, 424.7), Delta BIC -3.0 / +6.1: still no
  planet without MDM.
- Commits 61326d8..9aa909b exist under the user's identity without a Claude trailer; the user says they never
  committed -- origin unknown (IDE?). `.worktrees/fs-grid/` verified fully superseded by master (only
  `_fs_cell_test.py` unmerged); removal still needs the user.
- Mistake (Claude): called the core "free of timeouts" from a grid only half way through (cells run in
  ascending s). Embedded plots as markdown images (render as [image] for the user; memory saved).
- At save: fineq 4985290 cancelled mid-grid (680/1769, 10 timed out) and resubmitted on the retry code as
  4985753 (resumes from grid_partial.npz). Running: 4985716 (base), 4985717 (noFTN), 4985753 (fineq),
  4985287 (noAuckland, old code, left alone). graphify code graph refreshed (566 nodes, 32 communities;
  25 community names auto-renamed by hub -- `graphify label` not run).

### Next session
Confirmed with the user (2026-10-12), in priority order:
1. **Read the reruns** 4985716 (O-05-BLG169), 4985717 (noFTN), 4985753 (fineq), 4985287 (noAuckland): did
   the retried core cells finish under 7200 s; **pass test**: the grid finds the ~421 resonant solution
   (s ~ 0.995, q ~ 4e-6) unaided -- a local minimum refining to <~ 422; free-LD posteriors, MDM wave, and
   whether the planet is still MDM-only (noMDM: Delta BIC -3.0 / +6.1).
2. **Plot styles, both kept**: add the papers' convention (residuals vs the 2L1S with the planet removed --
   same geometry and fs/fb, q -> 0 -- one exact curve) next to today's per-instrument 2L1S - FSPL curves;
   settle the switch (TOML `[plot]` key vs CLI flag; a TOML key changes the cache key unless excluded).
- Not pursued (user): the Gould 2006 / Bennett 2015 solutions -- ignore for now. O-03-BLG235 base missing
  Bond's basin: the known cause (log q step 0.25 too coarse, sessions 21-22), -fineq is the regression test.
- Carry-overs: Keck mu recheck (memory: keck-mu-check-pending); Claret LD priors from the source colour;
  convergence part 2 (64 walkers / longer chains / dynesty -- `/grill-me` first; every MCMC still NOT
  CONVERGED); finite-source per-cell search if fineq misses; MDM original photometry with seeing; parallax
  map minima merging; housekeeping -- remove `.worktrees/fs-grid/` (user approval), commits (user), uninstall
  py-spy, colour instruments by name in fit_lc.png.
- Stretch: 1L2S (binary source, no planet) -- `/grill-me` to scope; the codebase improvement plan.

## 2026-10-13 — session 27

### Built
- **Read session 26's reruns** (all finished): 4985716 base, 4985717 noFTN, 4985753 fineq, 4985287 noAuckland
  (old 1800 s code: 309 timeouts, its grid incomplete). Retried core cells: base 5 of 12 timed out again (edges),
  noFTN 7 of 16 (one core cell, log s +0.05 / log q -5.25), fineq 13 incl. the four core cells at log s +-0.05,
  log q -5.4 / -5.3 -- where the known solution sits.
- **Grid rho start** (user wrote, Claude reviewed): `T_STAR` = 0.03 d replaces plain's rho tE in `grid_cell()`'s
  polish, in the grid `settings` (every grid cache recomputes). The comment on `T_STAR` is still empty.
  `scratch/stall_probe.py` gained an optional t_star argument (now overrides `search.T_STAR`).
- **`plot_fit(planet_removed=True)`** (session 26 goal 2, Claude): `fit_lc_noplanet.png` next to `fit_lc.png` from
  every diagnose -- the papers' convention, 2L1S-aligned data minus the 2L1S with the planet removed, one curve
  for the planet's signal; no TOML/CLI switch. Regenerated for O-05-BLG169 (4989460).
- **2L1S explorer** in `scratch/scratchpad.ipynb` (grilled; Claude): ipywidgets sliders (redraw on release) over
  t0, u0, tE, rho, piE_N/E, s, q, alpha, LD, fs, fb + point-source toggle + instrument dropdown; `CONFIG` /
  `SHOW_DATA`; starts at the run's best refined 2L1S; full (+-1.5 tE, or a short instrument's own span) / peak
  zoom / source plane; residual strips; chi2 (chosen instrument at the slider fs/fb, all instruments profiled,
  config errors -- reproduces refined.npz's 426.79 to 0.02 on the search's K). `ipywidgets` 8.1.9 in .venv only.
- **Injection-recovery** (grilled; Claude): `search.py --stage=refine` (stop after (iv), + fspl.npz);
  `scratch/inject.py` make / tally. Batch 1: O-03-BLG235-fineq's best single lens, 16 planets (log s -0.5..0.5,
  log q -5..-1.5, alpha uniform, noise-free Delta chi2 >= 50: 16 of 59 draws, all q >= 7e-4) + 4 nulls, noise =
  errors x K at 2L1S (not K at FSPL as first agreed: that carries the real planet's misfit), each searched on
  the 0.25 and 0.1 log q grids: 40 jobs 4990114-53, running at save.
- **Sensitivity map** (grilled; Claude; job 4990451 at save): `scratch/sensitivity.py` + `slurm/sensitivity.sbatch` --
  Delta chi2 (FSPL + parallax refit vs noise-free 2L1S) over log s -0.7..0.7 (0.05) x log q -6..-1 (0.1) x 24
  alphas, median over alpha with contours, the user's choice over a detected/not efficiency map.

### Learned & open questions
- **The pass test failed**: no run's grid found the ~421 resonant solution unaided. Base 422.6 / fineq 422.9 are
  near misses (s ~0.81-0.83, q ~3e-5); the resonant crossing appears only as an MCMC mode (423.6-423.7).
  noFTN (397.9, s 0.996, q 3.0e-6, Delta 5.8 "close") and noAuckland (334.7, s 1.003, q 3.2e-6, crossing preferred
  by 11) do find it. Free LD: posteriors = the priors (+-0.09-0.10), data don't constrain it. MDM's K at 2L1S
  0.50-0.64 vs 1.29 at FSPL: the 2L1S fits MDM better than its error bars (overfitting MDM, or MDM errors too big).
- **The s = 1.00 grid row is 50-130 worse than its +-0.05 neighbours** in every run (490-560 vs ~430), though the
  solution (s 0.995) is inside that cell. **Rho start**: plain's rho is 2.7e-5 in base/noFTN (13x below the
  solution's 3.5e-4), 7.8e-4 in noAuckland -- the run that found the crossing. Probe (one cell in-process, base
  K): log q -5.5 standard family 527.7 (old) -> 456.5 (t* 0.014 d) -> 456.6 (0.03 d); log q -5.25 532.4 -> 491.3
  -> 490.0. A better rho start helps by 40-70 but the row stays ~25 above its neighbours, polishes end at rho ~1e-3
  (3x the solution's), and a cell costs 6-8x (329 s -> 2573 s at 0.03 d). **Don't rerun grids on T_STAR yet.**
- **Refinement stops early**: Nelder-Mead minima 3-9 above the MCMC best of the same mode (426.8 vs 423.4).
  Cassan-family refinements score 5000-38000 (bad starts, not minima). Refined minima pile up at s ~0.87 / 1.15
  (s <-> 1/s twins of one near miss).
- **Direction change (user)**: the per-symptom knobs (TE_FACTOR, CELL_TIMEOUT, s range, log q step, N_SIGMA,
  T_STAR) were tuning the search toward one known answer -- not self-sufficient. Knobs are judged by
  injection-recovery rates from now on (memory: blind-search-no-literature-seeds updated).
- **Injections, first 5 runs (0.25 grid)**: 3 found, 2 missed, 2 detected (Delta BIC > 10). inj01/02 (wide,
  Delta chi2 149/54 noise-free): the search beats the truth by 20-24 elsewhere (s ~1.1-1.26, q ~1e-4) and Delta BIC
  ~ -10: undetected -- the noise-free Delta chi2 vs the planet *removed* overstates detectability (the refit FSPL
  absorbs it). inj05 (s 0.87, q 0.022, Delta chi2 6549) **missed by 1082**, found at the s = 5 box edge, Delta BIC
  -200 (the 2L1S below the FSPL). inj03 (s 0.97, q 0.013) missed by 11.
- **Literature sensitivity maps**: the method is Gaudi & Sackett 2000 / Rhie et al. 2000; OGLE-III 2003-08 maps
  (arXiv:1602.02519, OGLE data only, Delta chi2 25/50/100); O-05-BLG169 in Gould et al. 2010 (arXiv:1001.0572,
  per-event efficiencies; Gould 2006: ~complete for Neptune q at s 0.6-1.6). Ours differ in data: validation only.
- **Sensitivity cost** (corrected after save): the timing test's > 25 min was srun queue wait. One cell (24 alphas)
  at the real planet's (s, q): 24.6 s, median Delta chi2 305 vs the planet removed, 218 vs the refit FSPL (the refit
  absorbs ~30%); log q -6: 0.1 s (all below SKIP). Full map ~10 CPU-h: submitted at save.
- Someone/something staged the session's files (`git status`: A), incl. every injection output (npz, data) and the
  ~25k-line stall_probe logs -- gitignore scratch/injections/*/inj*/out_* and the logs before committing (user).
- graphify not refreshed: one new stage, two scratch scripts, no architecture change.

### Next session
Confirmed with the user (2026-10-13), in priority order:
1. **Read the O-03-BLG235 injection batch** (4990114-53): `scratch/inject.py tally scratch/injections/O-03-BLG235-fineq`;
   recovery on the 0.25 vs 0.1 log q grid; diagnose the failures (inj05: found at the s = 5 box edge, Delta BIC
   -200 -- the 2L1S scoring worse than the FSPL).
2. **Read the O-03-BLG235 sensitivity map** (submitted at save; already affordable, ~25 s per cell) against the
   injections and the literature (OGLE-III maps); switch inject.py's Delta chi2 >= 50 cut from "vs the planet
   removed" to "vs a refit FSPL" (inj01/02: the former overstates it).
3. **O-05-BLG169 injection batch** (low q, which O-03-BLG235 can't test) once goal 1 shows the harness works:
   ~8 planets + 2 nulls (~15x the cost per injection).
4. **Knobs judged by recovery rate**, one O-03-BLG235 injection batch each, `/grill-me` first: `T_STAR` vs the old
   plain-rho start; the refinement optimiser (Levenberg-Marquardt or a short MCMC burn vs Nelder-Mead) -- ordered by
   what goal 1's failures point to.
- Carry-overs: user -- the empty `T_STAR` comment, gitignore injection outputs + stall_probe logs, commits; Claude --
  Keck mu recheck (memory: keck-mu-check-pending), Claret LD priors, MCMC convergence (every mode still NOT
  CONVERGED), MDM original photometry with seeing, remove `.worktrees/fs-grid/` (user approval), uninstall py-spy.
- Stretch: 1L2S (binary source) -- `/grill-me` to scope; the codebase improvement plan.

## 2026-10-15 — session 28

### Built
- **Read session 27's O-03-BLG235 injection batch** (40 jobs, all done) and its sensitivity map (job 4990451).
- **tE ceiling trigger** (grilled; user wrote, Claude tidied): `search.K_MAX` = 2 -- when max k at FSPL exceeds it,
  `Event.tE_max` = `TE_FACTOR` x the reference instrument's `find_zoom_window` width instead of x plain's tE (set
  after k_fspl now). `search.reference()` (longest-baseline "mag" instrument) shared with `plot_fit()`. Fires only
  on inj05 (k 2.66, ceiling 1.84 -> 206.8 d) and inj14 (k 4.43, 13 661 -> 203.7 d); every other run <= 1.51, so no
  real result or cache changes. Reruns 4 refine-stage jobs: 5014005 (inj05), 5014006 (inj14), old fine-grid outputs
  moved to `out_pre28_O-03-BLG235-fineq/`.
- **`inject.py`**: `dchi2()` (noise-free Delta chi2 vs the planet removed and vs an FSPL + parallax refit, shared with
  sensitivity.py -- reproduces the stored map exactly); `make` keeps draws by the refit (goal 2), records
  dchi2_removed, `--log-s` / `--log-q` (saved in truth.npz with the seed); noise = errors x max(1, K at 2L1S)
  (O-05-BLG169's MDM K 0.64). `tally`: `outcome()` (found / wrong fit / missed / not claimed / null ok / false
  positive, see Learned), truth Delta BIC, `tally_<grid>.npz`, `--plot` (fit_lc.png = search best, fit_lc_truth.png
  = injected, planet-removed view); `montage` (one image per grid, tiles framed by `OUTCOMES` colour, injected and
  found s, q, alpha in each title).
- **`sensitivity.py`**: one panel per tally file with every injection marked by outcome (wrong fits: a line to the
  found (s, q)); cells below SKIP drawn as one floor colour.
- `plot_fit()`: magnitude error bars as |1.0857 sigma_F / F| -- a fit with negative fs (inj01's search best) crashed it.
- `T_STAR` comment (user's carry-over, Claude wrote); `.gitignore`: injection outputs, sensitivity npz, stall_probe logs.
- **O-05-BLG169 sensitivity map** (grilled, base = O-05-BLG169-fineq, K floor 1): timing 32-180 s/cell (O-03-BLG235
  25 s), job 5014294 submitted (est. 1.5-3 h on 24 CPUs).

### Learned & open questions
- **inj05's miss was a pipeline bug**: a dominant anomaly (noise-free Delta chi2 6549) broke the blind FSPL (plain
  u0 21, tE 0.92 d vs 57.8; FSPL + parallax rho 5.9, |piE| on the bound), so the tE ceiling (1.84 d) pinned every
  refinement; K at FSPL 2.66 also flattens the landscape -- not fixed (scope: ceiling only). inj14 broke the other way
  (plain tE 6831 d) and was found anyway.
- **Outcomes** (final rule: claimed = Delta BIC > 10; right planet = s or 1/s within 0.15 dex, q 0.2, |u0| 0.2, alpha
  20 deg vs -alpha when u0 flipped): fine grid 6 found, 1 wrong fit (inj11, q 0.23 dex off at the detection limit), 7
  not claimed, 0 missed (inj05, inj14 pending); coarse 5 found, 3 wrong fits (inj03, inj11, inj12), 7 not claimed, 1
  missed (inj05); nulls 0 / 4 false positives on both. **The fine grid characterises better**.
- **The "false discoveries" are single-lens mimics**: wide planets (s 2-3) the refit FSPL absorbs (truth Delta BIC -12
  to -34) "found" as close binaries (inj09: s 0.43, q 0.67) beating the truth by 15-25 on noise; Delta BIC rejects all.
  session 27's "found" verdict (chi2 only) overstated recovery -- outcome() replaces it.
- **The (-u0, -alpha) mirror is real**: inj03 (both grids), inj12 coarse, inj04 flip u0 sign with alpha within 0-9 deg
  of -alpha; same-sign fits sit within 4 deg of alpha.
- **The map predicts the injections**: at each injection's (s, q, alpha) cell, every detected planet has map Delta chi2
  55-2700 vs the refit, every undetectable one 0-12; the refit absorbs a median 94% of Delta chi2 vs the planet
  removed (cells > 50). Detection ~ Delta chi2 32 vs the refit (Delta BIC 10 + 3 params x ln 1535). O-03-BLG235 has the
  Gaudi & Sackett wedge: Delta chi2 50 reaches log q -3.2 at s = 1, ~+-0.3 dex in s at q 0.01, no planetary-caustic
  sensitivity in the alpha median. The session-27 map's sharp lower-right edge was the SKIP cut, not physics.
- Literature comparison (OGLE-III maps, Gould et al. 2010) still qualitative only: their numbers not pulled.
- Mistakes (Claude): carried "remove `.worktrees/fs-grid/`" forward for 5 sessions -- it was deleted long ago, dropped
  now. Set Q_TOL 0.5 to pass inj12 (tuning the criterion toward an answer, user caught it). A stale editor buffer
  overwrote the T_STAR comment and deleted search.py's refine branch (restored from HEAD).
- **At save, git's index stages every tracked file as deleted** (a `git rm -r --cached .` without the `git add .`):
  `git add .` before committing (user).
- graphify not refreshed: one helper in search.py, scratch scripts only.
- Running at save: 5014005 (inj05 rerun, grid ~1 h left), 5014006 (inj14), 5014294 (O-05-BLG169 map).

### Next session
Confirmed with the user (2026-10-15), in priority order:
1. **Read the inj05 / inj14 reruns** (5014005/06): does the tE ceiling recover inj05? `inject.py tally --plot`,
   `montage`, `sensitivity.py <npz>` replot. If still missed: K at FSPL 2.66 from the broken blind FSPL is next --
   a robust FSPL for dominant anomalies (out of scope today; `/grill-me` first).
2. **O-05-BLG169 injection batch**: read the map (5014294) against Gould et al. 2010 / 2006; round 2 of the grill --
   the draw box (sensitivity edge vs deep inside); `make` 8 planets + 2 nulls on O-05-BLG169-fineq, 10 fine-grid
   refine jobs (~10-15 h each on 24 CPUs).
3. **Knobs by recovery rate** (O-03-BLG235 batch each, `/grill-me` first): the refinement optimiser (LM or a short
   MCMC burn vs restarted Nelder-Mead -- today's failures are characterisation, not detection) and `T_STAR`.
- Carry-overs (checked 2026-10-15): user -- `git add .` before committing (index stages everything deleted), commit;
  Claude -- Keck mu recheck (memory: keck-mu-check-pending), Claret LD priors, MCMC convergence (every mode NOT
  CONVERGED), MDM original photometry with seeing, uninstall py-spy (0.4.2 still in .venv).
- Stretch: 1L2S (binary source) -- `/grill-me` to scope.

## 2026-10-15 — session 29

### Built
- **Scored the inj05 / inj14 fine-grid reruns** (5014005/06, session 28's tE-ceiling fix): `inject.py tally --plot`
  (srun 5015460, log in `scratch/injections/O-03-BLG235-fineq/tally_s29.log`), `montage`, map replot.
- **`inject.py mismatch()`** (uncommitted at session start, not in session 28's entry): `outcome()`'s right-planet
  checks split out, returning the failed ones (e.g. "q -0.39 dex"); montage wrong-fit tiles print them; tally npz
  carries u0 true/found.
- **O-05-BLG169 sensitivity map read** (5014294, `scratch/sensitivity/O-05-BLG169-fineq.png`).
- **O-05-BLG169 injection batch** (grilled: draw box = the low-q edge): `make input/O-05-BLG169-fineq.toml --grids
  input/O-05-BLG169-fineq.toml --n 8 --nulls 2 --log-s -0.3 0.3 --log-q -5.5 -3.5` (8 kept of 23 draws): s 0.56-1.16,
  q 1.25e-5 - 2.4e-4, Delta chi2 vs the refit 73-1405 (inj03 80, inj04 78, inj06 73 at q 1.25e-5 sit on the cut);
  inj08/09 nulls. 10 refine jobs 5015489-98 (fine grid only), queued at save.
- **Coarse-grid inj05 rerun** on current code (5015641, old output -> `out_pre28_O-03-BLG235/`).
- **`tally` reports only `outcome()`** (Claude, user-approved): the session-27 chi2-only verdict (found / close /
  missed, FOUND / CLOSE) deleted -- the "search" column, its summary line, and fit_lc.png's text strip now say the
  outcome. py-spy uninstalled.

### Learned & open questions
- **inj05 is now detected but a wrong fit** (fine grid): Delta BIC 847 (was missed by 1082 at the s = 5 box edge),
  found s 0.966 / q 0.0104 / u0 -0.122 / tE 77 / rho 6.1e-3 / piE_N 0.99 vs truth 0.872 / 0.0219 / +0.144 / 57.8 /
  1.9e-5 / 0.01 -- right morphology (two-crossing trough), but 35.5 above the truth: parallax and a 300x rho
  compensate the wrong geometry. The ceiling fixed detection; what's left is refinement (goal 3) and the still-broken
  FSPL + parallax (rho 5.9, |piE| on the bound, K 2.66 -- a box-shaped "FSPL" in the plot). inj14 fine: found
  (Delta BIC 1235, 0.4 below truth).
- **O-03-BLG235 tally**: fine grid 7 found, 2 wrong fit (inj05, inj11), 0 missed, 7 not claimed, 4 null ok; coarse 5
  found, 3 wrong fit, 1 missed (inj05 -- **still the pre-28 output**, only fine-grid inj05/14 were rerun), 7 not
  claimed, 4 null ok.
- **O-05-BLG169 map**: Gaudi-Sackett wedge, Delta chi2 50 reaches log q ~ -5.0 at s ~ 1, log s ~ -0.32..+0.2 at log
  q -4 (qualitatively consistent with Gould 2006's "~complete for Neptune q at s 0.6-1.6"). The real planet (log q
  -4.5, s 0.83) sits just inside the 50 contour -- at the event's own detection limit.
- **A notch at exactly log s = 0** on the O-05-BLG169 map: at log q -4.5, refit Delta chi2 137 / 32 / 222 at log s
  -0.05 / 0 / +0.05 (log q -4: 899 / 405 / 993), while vs the planet removed it drops only ~25% -- the refit FSPL
  absorbs more at s = 1. Plausibly physical (a symmetric resonant caustic a fatter FSPL mimics), but the same s =
  1.00 row has scored 50-130 worse in every grid since session 27: worth one check before trusting either.
- Wide side drops sharply at log s ~ 0.35-0.4 for every q: Delta chi2 vs planet removed in the millions, refit
  absorbs ~all (a wide companion = rescaled single lens). Not investigated.
- graphify not refreshed: scratch-only changes.
- Running at save: 5015489-98 (O-05-BLG169 injections, ~10-15 h each), 5015641 (coarse inj05, ~2 h).

### Next session
Confirmed with the user (2026-10-15), in priority order:
1. **Read the O-05-BLG169 injection batch** (5015489-98): `inject.py tally --plot scratch/injections/O-05-BLG169-fineq`,
   `montage`, `sensitivity.py scratch/sensitivity/O-05-BLG169-fineq.npz` replot; low-q recovery vs the map.
   Re-tally O-03-BLG235 too (coarse inj05 rerun 5015641; existing fit_lc.png strips predate the outcome() label).
2. **Refinement optimiser by recovery rate** (`/grill-me` first): LM or a short MCMC burn vs restarted Nelder-Mead,
   judged on an O-03-BLG235 batch (wrong fits: inj05 fine 35.5 above truth, inj11; coarse inj03/inj12); then a robust
   FSPL for dominant anomalies. Goal 1's O-05-BLG169 failures may reorder this.
3. **The log s = 0 notch**: one sensitivity cell at log s = 0 vs +-0.01 (and the s = 1.00 grid row) -- smooth physics
   or a sharp artefact at exactly s = 1, where the real planet sits.
- Carry-overs: user -- `git add .` and commit; Claude -- Keck mu recheck (memory: keck-mu-check-pending), Claret LD
  priors, MCMC convergence (every mode NOT CONVERGED), MDM original photometry with seeing.
- Stretch: 1L2S (binary source) -- `/grill-me` to scope.

## 2026-10-16 — session 30

### Built
- **Re-tallied O-03-BLG235** (srun 5026152, `tally_s30.log`; coarse inj05 rerun 5015641 in): fine grid unchanged (7 found,
  2 wrong fit, 7 not claimed, 4 null ok); coarse 5 found, **4 wrong fit**, 0 missed -- inj05 missed -> wrong fit, 98.2
  above the truth (s 1.088 / q 0.0166 vs 0.872 / 0.0219).
- **O-05-BLG169 injections** (5015489-98) run far past the 10-15 h estimate (median cell 950-1575 s, 3-5x the map's
  timing): `afternotok` resume jobs 5026156-65 queued (resume from grid_partial.npz if killed at 48 h; inj00 forecast ~52 h).
- **`search.py --refine {nm,lm,mcmc}`** (user asked; ponytail full; Claude): `lm()` = bounded trust-region LM (scipy
  `least_squares` trf -- MINPACK lm takes no bounds) on `resid_binary()` (chi2_binary's guards split out as a residual
  vector) + the LD prior terms, Jacobian step 1% of `theta_steps` (the default step sits inside VBM's RelTol 1e-3 noise);
  `burn()` = 32 x 500 emcee from the start (run_mcmc's log_prob and DE moves), lowest-chi2 sample or the start. Both feed
  the same `polish()`; non-nm results in `refined_<method>.npz`; a grid recompute deletes every `refined*.npz`;
  `diagnose(method)`; `search.sbatch` $3; `inject.py tally --refine` -> `tally_<grid>_<method>.npz`; check_search item 7.
  Comparison batch: all 20 O-03-BLG235 injections x both grids x {lm 5026373-412, mcmc 5026413-452}, refine stage, grids
  cached (verified: no recompute); NM results backed up as `backup_s30_refined.npz` per run.
- **Goal 3, the log s = 0 notch**: `scratch/notch_check.py` (O-05-BLG169-fineq footing, log s 0, +-0.001..0.05 x log q
  -4.5 / -4, `scratch/sensitivity/notch_s30.log`) + the s = 1.00 grid row read per family from grid.npz.
- **Plain FSPL sigma-clip** (option 2 of 4 offered; user chose; Claude): when max k at plain > K_MAX, clip > `CLIP` = 4
  robust (MAD) sigma and refit plain, <= 5 passes from all points; the parallax FSPL (null hypothesis) stays on all data.
  **Parked, not applied**: queued comparison jobs import search.py at start, and a changed plain would rebuild their grids
  and delete their refined*.npz. Saved as `scratch/clip_fit_fspl.patch` (`git apply` it). The trigger check (which
  existing runs it fires on) never ran: its srun was orphaned by a session restart, cancelled.
- **Partitions** (user's idea): sbatch scripts -> large-short (no 24-CPU cap), `search.sbatch` -> large-long, 4 days
  (O-05-BLG169 grids pass 48 h); CLAUDE.md sruns and scratch docstrings -> debug (2 h); CLAUDE.md partition guide;
  26 pending jobs moved to large-short with `scontrol update` (still priority-queued there at save).
- **Sensitivity maps resubmitted** (user): 5027941 (O-03-BLG235-fineq), 5027942 (O-05-BLG169-fineq), old npz kept as
  `backup_s30_<short>.npz`; nothing they depend on changed. `sensitivity.py`: x axis stays log10 s, ticks labelled in s
  (user's request; the user's own `10 **` edit was reverted -- it left every marker at log s).

### Learned & open questions
- **inj05's root cause is the broken blind FSPL, not grid resolution**: plain u0 21 / tE 0.92 d (a broad, weak bump,
  u0 tE ~ 19 d) seeds both families. Standard family = 1817 in *every* cell; Cassan times confined to +-2 tE(plain) =
  +-1.8 d of 2851.4 (truth t0 2847.9, tE 57.8). The cell 0.04 dex from the truth scored 2033 (truth ~628).
- **Optimiser comparison (57/80 done at save; tallies not run)**. lm, 40 runs: within 1 of NM in 34, better by > 1 in
  5, worse in 1; median -0.02 -- a better local polish, never a basin change (inj05 coarse -14.6 but *further* from the
  truth). **mcmc burn, 17 runs: better by > 1 in 9, worse in 0, median -1.8 -- it changes basins**: coarse inj03 1269.5
  -> 1254.1 = the fine grid's right planet (mirror); inj05 coarse 726.1 -> 638.5 (s 0.855, q 1.29e-2 -- q 0.23 dex low),
  fine 663.4 -> 638.3 (s 0.849, q 1.62e-2, mirror, alpha 7.6 deg off) -- both still ~10 above the truth. Claude
  predicted mid-session that the burn would not rescue inj05 (wrong) and that the optimiser isn't the bottleneck
  (true for local LM only).
- **The notch is physics, not an s = 1 artefact**: median Delta chi2 (log q -4.5) 329 / 28 / 32 / 34 / 192 at log s -0.01
  / -0.001 / 0 / +0.001 / +0.01 -- smooth across +-0.001, ~0.01-0.02 dex wide, wider at log q -4 (~ the resonant window,
  scaling as q^(1/3)); inside it the alpha spread widens (16th pct 2-6, 84th ~3300) and the refit FSPL absorbs most
  alphas. The 0.05 map samples it at one point.
- **The s = 1.00 grid row is a standard-family problem**: per family its best is +60-70 above the +-0.05 rows (fineq
  492 vs ~430; noFTN 479 vs ~407), Cassan not worse. Likely: standard starts at plain's small |u0| all begin inside the
  big resonant caustic. Unverified; a fix is a knob, judged by injection recovery.
- **Degeneracy direction** (grilled in a parallel session 02e0e886 today; memory degeneracy-catalogue-direction): 3 of
  4 wrong fits have the right planet in refined.npz within Delta chi2 < 3; `inject.py degen` agreed (user writes it):
  alternatives within MODE_DCHI2 of the truth *refit*, labelled close/wide / mirror / other and intrinsic vs noise-induced.
- Mistakes (Claude): the first CLAUDE.md partition edit altered rule 7's text (restored from HEAD, redone with an assert
  that everything before Setup is unchanged); the notch srun first failed on a driver in node-local /tmp; the self-check
  was first piped through `tail` (lost its output and exit code).
- graphify not refreshed: one option on an existing stage, scratch scripts.
- Running at save: 5015489-98 (O-05-BLG169 injections, 2-28 h of grid left), resume jobs 5026156-65 (dependency), 23
  mcmc comparison jobs + 5027941/42 (large-short, priority).

### Next session
Confirmed with the user (2026-10-16), in priority order:
1. **Finish the optimiser comparison**: once the 23 queued mcmc jobs (5026430-452) are done, `inject.py tally
   scratch/injections/O-03-BLG235-fineq --refine lm` and `--refine mcmc`. **Burn becomes the default** if, on O-03-BLG235,
   found >= NM's on both grids, no new false positives, no found -> wrong-fit regressions (cost noted, not blocking:
   ~1.5-3 h per O-05-BLG169 run vs a 25-50 h grid). Burn length stays 500 unless inj05 ends wrong fit / clearly above
   the truth -- then one 2000-step batch on the wrong fits (inj03, inj05, inj11, inj12).
2. **Read the O-05-BLG169 injection batch** (5015489-98; resume jobs 5026156-65 if any hit 48 h): tally --plot, montage,
   map replot; low-q recovery vs the map.
3. **`inject.py degen`** (user writes, Claude guides then tidies; design in memory degeneracy-catalogue-direction).
4. **Plain sigma-clip**, kept regardless of the burn (fixes the seeds, not just the outcome): `git apply
   scratch/clip_fit_fspl.patch` once no comparison job is queued, run the trigger check (max k at each run's stored plain
   > K_MAX: which runs it fires on -- must not touch O-05-BLG169's grids), self-check, rerun inj05 / inj14; judged by recovery.
5. **s = 1 standard-family starts** (the +60-70 grid row): verify the inside-the-caustic explanation, then a knob judged
   by recovery.
- Carry-overs: Claude -- the clip trigger check (lost to the restart), cancel leftover `afternotok` resume jobs once
  the originals succeed, Keck mu recheck (memory: keck-mu-check-pending), Claret LD priors, MCMC convergence (every mode
  NOT CONVERGED), MDM original photometry with seeing; user -- `git add .` and commit this session.
- Stretch: 1L2S (binary source) -- `/grill-me` to scope.

## 2026-10-16 — session 31

### Built
- **Parallax parameterization** (from Dominik's "Parallax effects... mind the pitfalls" talk; grilled; ponytail full;
  Claude wrote it): `search.py --param {omega_E,pi_E}`, **default omega_E** -- Dominik (2009): parallax a scalar,
  proper motion the vector; the MCMC samples (t0, t_w = u0 tE, omega_E_N, omega_E_E, pi_E >= 0, t_star, log s, log q,
  alpha) with a prior flat in Dominik's set (-log tE Jacobian; `JACOBIAN`, `PARAMS`, `OMEGA_FIELDS`). pi_E = the old
  Gould (2004) sampler (coordinate order changed: t_star after piE). Only `to_mcmc`/`from_mcmc`/`log_prob` switch;
  the grid, the refinement and every saved chain stay in Gould's fields (`display()` / `display_labels()` /
  `psi_of()` convert for the corner, trace, summary.txt and the fit_lc strip, + derived u0, tE, psi). **Parked by the
  user**: redoing the parallax grid and refinement in Dominik coordinates (same chi2 minima, no change to the result).
- **Ecliptic frame everywhere**: `lc_models.sky_basis(coords, pole)` (IAU 2006 obliquity; pole (0, 0, 1) = the old
  equatorial basis), used by `_project()` -- every caller, old PSPL pipeline included; field names unchanged.
- **Output layout**: results/<short>/ keeps raw_lc, grid.npz, delta_chi2_map, refined*.npz, fspl.npz; the MCMC +
  diagnose outputs go to results/<short>/{omega_E,pi_E}/. `param_dir()` for scratch readers (inject.py's K at 2L1S,
  drop_one_with_all.py). t0_par + frame in summary.txt, the fit_lc strips (taller: 15 x 14 in) and the parallax map
  titles. `search.sbatch` $4 = --param. check_search item 8 (passes: old basis reproduced, astropy's ecliptic north to
  < 1e-5 rad, both round trips, omega_E density / pi_E's = 1 / (pi_E tE^2) by finite-difference Jacobians, a 3-step
  omega_E MCMC).
- **Full recompute of the 7 real runs in the ecliptic frame** (user's call after the incident): each run's outputs
  archived to results/<short>/pre31/ (the rotated refined.npz / chains included); omega_E search 5030761-67
  (O-03-BLG235, -fineq, O-05-BLG169, -fineq, -noAuckland, -noFTN, -noMDM; O-05 at --time 10 days: ~50 h T_STAR grids +
  MCMC), pi_E MCMC chained on the two fineq (5030768, 5030769: afterok, reuse grid + refinement). Queued behind them
  (afterok): sensitivity 5027941 / 5027942 on the fineq best fits; the 23 O-03-BLG235 comparison jobs on both O-03
  runs (their refined*.npz backed up as backup_s31_*.npz first, 100 files); the 10 O-05-BLG169 resume jobs
  (afternotok:<original>,afterok:5030764). First real grids with session 27's T_STAR.
- **`scratch/rotate_ecliptic.py`**, run once (the user: rotate now, future runs recompute): every results/*/refined*.npz
  and chain rotated by -0.127 deg (O-03-BLG235) / -0.610 deg (O-05-BLG169), old outputs moved to pi_E/ (summary.txt
  marked as equatorial text). Direction verified: rotated piE reproduces the equatorial trajectory to 1e-12 (the wrong
  way: 7e-4).

### Learned & open questions
- **O-05-BLG169's parallax posterior is prior-dominated**: importance-reweighting the existing chains from flat in the
  piE vector to flat in Dominik's set (weight 1 / (pi_E tE^2)) moved pi_E from ~1.7 (+1.4/-1.1) to ~0.57 (+1.1/-0.4)
  in every mode (ESS 13-30%), piE_N's spread +-2.2 -> +-0.9; tE ~1 d lower. O-03-BLG235: 1.11 -> 1.08 (ESS 96%), a real
  detection; O-03-BLG235-fineq 0.53 -> 0.23. The omega_E chains themselves haven't run yet (below).
- **Incident (Claude)**: submitted omega_E search jobs 5030212/14 on the two fineq configs assuming the caches would load
  because `key` was unchanged -- they started recomputing the grid (cancelled after ~7 min) and **deleted both fineq
  refined.npz (no backup)**; the pi_E diagnose jobs 5030213/15 then failed on the missing file. Two independent causes:
  (1) both cached grids predate session 27's `T_STAR` in the settings check (8 entries vs 9) -- *any* search run since
  session 27 would have recomputed them; (2) the ecliptic frame moves O-05-BLG169's weak parallax-only FSPL enough to
  shift K at FSPL (Auckland 1.428 -> 1.415; equatorial reproduces the cached K), which also fails the check. On an
  O-03-BLG235 injection (inj08) K moves 5e-10: those grids stay cached. grid.npz itself is intact in both runs.
- **The session-30 O-05-BLG169 resume jobs couldn't have resumed anyway**: inj00's grid_partial K (4.2246) isn't
  reproduced by today's code even in the equatorial frame (4.2234) -- a resume would restart the grid from zero.
- K at FSPL is exactly reproducible run to run with the same code (both O-05-BLG169-fineq and inj00, twice in one
  process): chained jobs reuse a grid -- **as long as search.py / event.py / lc_models.py / zoom_utils.py aren't edited
  while the queue below runs** (every job imports them at start). inj00's checkpoint-K mismatch is therefore a code
  change since 10-15, moot now: the ecliptic frame moves its K too (4.2246 -> 4.2469), so its resume restarts the grid.
- `zoom_utils.find_zoom_window` padding_fraction 0.2 -> 0.5 is an uncommitted edit not made by Claude this session --
  it moves every zoom window and the K > K_MAX tE ceiling for every job started from now.
- graphify not refreshed: one flag on an existing stage, a helper, a scratch script.

### Next session
Confirmed with the user (2026-10-16), in priority order:
1. **Read the recompute** as jobs finish (5030761-69): the new T_STAR grids vs pre31/, and omega_E vs pi_E on the
   two fineq runs -- does O-05-BLG169's omega_E pi_E land near the reweight's ~0.55, and do the chains converge?
2. **Session 30's list, unchanged**: tally the optimiser comparison (lm / mcmc), read the O-05-BLG169 injection batch,
   `inject.py degen` (user writes, Claude guides then tidies), the plain sigma-clip patch, the s = 1 standard-family
   starts.
- Carry-overs: Claude -- Keck mu recheck (now on omega_E chains; memory keck-mu-check-pending), Claret LD priors, MCMC
  convergence, MDM seeing, cancel resume jobs whose originals succeed; user -- commit sessions 30 and 31. Don't edit
  search.py / event.py / lc_models.py / zoom_utils.py while the queue above runs.

## 2026-11-02 — session 32

### Built
- **Wider anomaly panel in `search.plot_fit()`** (user asked: "is the model only bad in the zoomed part, or around it
  too?"; grilled; ponytail full; Claude wrote it): the gain-defined core window is shaded grey in all three rows and
  cushioned by `pad` core widths each side (first 1.0, raised to **3.0** on the user's request after seeing the plots:
  7x the core). An explicit `anomaly=(lo, hi)` (drop_one_with_all.py --xlim) stays exact, no cushion or shading.
  Reaches fit_lc.png, fit_lc_noplanet.png, `inject.py --plot`, drop_one_with_all.py.
- **Plotting decoupled from the fits** (user: "plotting code should never affect the data reduction"):
  `event.event_span()` = the unpadded span of >= 5 sigma excess points (data logic); `zoom_utils.find_zoom_window()`
  = that span padded (plots only); the K > K_MAX tE ceiling calls `event_span` and pads by half its width in search.py
  itself -- the same window as before. Session 31's padding_fraction 0.2 -> 0.5 edit had silently moved the ceiling.
- Checks (debug srun, `slurm/output/s32_check.log`): new find_zoom_window == HEAD's on every instrument of every
  config at padding 0.5 and 0.3, ceiling windows identical (211.85 d O-03-BLG235, 83.90 d O-05-BLG169, 2.01 d
  noOGLE); `check_search.py` all ok (its pebble-killed-worker FileNotFoundError tracebacks are expected noise).
- Diagnose reruns (omega_E, 8 CPUs, ~3 min): 5331054/55 (pad 1), 5331330/31 (pad 3) on O-05-BLG169 and O-03-BLG235.
  The other five runs' fit_lc*.png still have the old narrow panel.

### Learned & open questions
- **Session 31's recompute read** (all 9 jobs completed; every MCMC NOT CONVERGED): O-03-BLG235 2L1S chi2 1099.8
  (pre31 1107.3), Delta BIC 410, s 1.119, q 4.2e-3, omega_E pi_E 0.85 +0.32/-0.35 (fineq 0.58). O-05-BLG169 410.9
  (pre31 422.6 -- first T_STAR grids, but K at FSPL also moved with the frame, so not like for like), Delta BIC 145,
  s 1.04, q 6.8e-5, **omega_E pi_E 0.64 +1.07/-0.51 -- matches session 31's reweight (~0.57)** (fineq 0.17);
  rho 0.0021, still ~2x Bennett's (Keck recheck pending). **noAuckland jumped to s 1.003 / q 3.1e-6** (chi2 337.9);
  **noMDM: Delta BIC -3.4, no detection without MDM**; noFTN 392.2, q 6.9e-5.
- **What the cushion shows**: on O-05-BLG169 the largest 2L1S - FSPL difference in the panel (~0.1 mag, ~3491.84)
  is *before* MDM starts, constrained by one OGLE point -- the core is defined by where data gain chi2, not where
  the models differ; after the core, MDM's tail and Auckland fit within errors. On O-03-BLG235 the cushion holds no
  data (MOA's nightly gap); the caustic entry at ~2835.2 is unobserved and 7 d away, only the peak panel shows it.
- Job state at session start: O-05-BLG169 injections inj00/inj01 timed out at 48 h twice (originals + resumes) and
  left no grid_partial.npz; inj02-09 have refined.npz (all pre-31 equatorial code except inj05, ecliptic);
  sensitivity 5027942 (O-05-BLG169-fineq) TIMEOUT at 12 h; 5027941 done; all 23 O-03-BLG235 lm/mcmc comparison
  jobs done, tallies not run. Seven `DependencyNeverSatisfied` resume jobs (5026158-60, 62-65): Claude's scancel
  was blocked by the permission classifier -- **user to cancel**.
- Mistakes (Claude), both repeats of session 30: put the srun check script in the node-local /tmp scratchpad (the
  compute node can't see it; fixed by piping it over stdin), and piped the self-check through `tail` (lost its head
  and exit code; rerun with a full log).
- graphify not refreshed: one helper moved between modules, one plot option.
- Running at save: 5331330/31 (pad-3 redraws).

## 2026-12-16 — session 34

(Session 33 was never logged. What it left, uncommitted: `search.peak_window()` -- the peak panels of plot_fit() and
raw_lc.png zoom on the single-lens peak +- 1 FWHM, raw_lc.png redrawn 2026-11-24 -- and `HANDOFF.md`, the 2026-11-27 report
for the new package.)

### Built
- **`scratch/fit_1l2s.py` + `slurm/1l2s.sbatch`** (the 1L2S stretch goal; grilled; ponytail ultra; Claude wrote it): one
  lens, two static sources, no planet, vs FSPL and the saved 2L1S. Agreed: scratch/, any config; one flux ratio per band;
  free second radius, shared LD; **no orbital motion**; blind scan for source 2; verdict rule fixed in advance: |Delta BIC|
  <= 10 at K at FSPL = degenerate, physical plausibility reported apart; validated by injections + O-03-BLG235 as control.
  Magnification = VBM's BinSourceLightCurve to 2e-6; identical sources = FSPL (asserted every run); 0.85 ms per chi2.
- **MCMC burn before refinement** (user): `refine()` = 64 walkers x 1000 steps, then `polish()` from the best sample.
  Pre-burn results kept in `scratch/1l2s/<short>/preburn/`.
- **`scratch/fit_2l2s.py` + `slurm/2l2s.sbatch`** (user: "a quick 2L2S"): planet + second source. Not blind -- started from
  both simpler models' best fits, its two limits. Identical sources = 2L1S exactly; ~1 s per chi2. Scored with BIC and the
  MDM night-1 runs test. No MCMC, no plot yet.
- 1L2S fit_lc.png: the peak column has its own y scales (user).

### Learned & open questions
- **O-05-BLG169: 1L2S fits as well as the planet** (pre-burn run 6035479). K at FSPL: chi2 407.2 vs 2L1S 411.1 vs FSPL
  575.0; Delta BIC (1L2S - 2L1S) **+15.2** -> "2L1S preferred" by the rule, but all of it is the 19.1 penalty for three
  more parameters (t0, u0, radius of source 2 and three qF vs s, q, alpha). K at 2L1S: 559.3 vs 575.0, Delta BIC +3.4,
  degenerate. MDM chi2 22.5 vs 25.0. The models differ most on the rise (3491.70-3491.77), where there are no data.
- **Not a verdict: the search fails its own injections.** Pre-burn 4 of 8 missed (chi2 9-48 above the truth); the real
  run's refinement stopped at 426 and only the MCMC reached ~407. With the burn, refinement alone reaches 408.7 (with the
  LD prior), seed 5 now passes, **seeds 3 and 4 still miss** (6 and 28 above); seeds 6, 7, 10-17 running at save.
  MCMC NOT CONVERGED on O-05-BLG169 (nsteps/tau ~13, acceptance 0.02).
- **Control passes**: O-03-BLG235 Delta BIC +239 for the 2L1S (K at FSPL), +331 (K at 2L1S); its chains converge.
- **The blind FSPL misses large-source single lenses**: both synthetic nulls (O-05-BLG169's single lens, t_star 0.081 d)
  stuck at chi2 ~880 where the truth gives ~580, hence two false positives (Delta BIC 69, 72 for a second source that
  isn't there). fit_fspl() starts rho at 1e-4 only. **The real events barely move**: 108 starts incl. t_star 0.003-0.08 d
  gave 571.3 (saved 575.0) on O-05-BLG169 and 1530.3 (1532.0) on O-03-BLG235 (`slurm/output/fspl_rho.log`), so their
  Delta BICs vs FSPL stand. Other events and the session-27..29 injection tallies may be affected: not checked. Fix on
  hold (user): it can move K, which invalidates every grid.npz.
- **Physical plausibility** (pre-burn best fit, unconverged): projected separation ~1.1 R1 but R1 + R2 ~ 1.65 R1 -- the
  stars would overlap on the sky, outside what two separate static sources describe; any binary this tight orbits in ~1 d
  or less. Source 2 is ~3% of source 1 in I and fainter in R and clear: redder, as a fainter star should be.
- **Runs test** (`slurm/output/runs_1l2s.log`, pre-burn fit): MDM z -9.2 FSPL, -2.1 1L2S, -2.1 2L1S; lag-1 +0.88 / +0.35 /
  +0.42; OGLE, Auckland, FTN consistent with random for both. Doesn't separate them. The 2L1S "wave" is weaker than
  session 23-24's (night 1: -2.0 vs -3.5..-4.5), on the current best fit.
- 2L2S needs chi2 ~48 below the 2L1S (6 parameters) and ~29 below the 1L2S (3) to win by Delta BIC 10. One scan +
  descent from the 2L1S in the smoke test gave 406.9.
- Mistakes (Claude): the first injection batch drew signals up to Delta chi2 184,000 (real: ~160), so passes meant little
  -- now limited to 50-1000; called the source colour suspicious from a one-start test fit, withdrawn after the full fit.
- graphify not refreshed: two scratch scripts, no architecture change.
- Running at save: 6041616 (O-05-BLG169), 6041617 (O-03-BLG235), 6041618 (injections 0-7, 10-17), 6041954 (2L2S, afterok
  on 6041616, up to 36 h). **Don't edit fit_1l2s.py, fit_2l2s.py, ld_test.py, inject.py or the pipeline modules while
  they run.**

### Next session
Confirmed with the user (2026-12-16), in priority order:
1. **Read the reruns**: 1L2S on O-05-BLG169 (6041616) + control (6041617), the 16 injections (6041618), the 2L2S (6041954),
   against the verdict rule above; repeat the runs test on the new best fits; do the two stars still overlap on the sky?
2. **Missed injections**: large-source starts for the primary inside `fit_1l2s.py` only (suspected cause, unverified: the
   1L2S inherits the FSPL's too-small-source basin), once no job is running; judged by the injections and the nulls.
   `search.py`'s FSPL stays on hold -- this is the evidence for deciding on it.
3. Anything after that (`inject.py degen`, the HANDOFF.md package) waits for these results (user).
- **Orbital motion: dropped** (user): the residual wobble's period is ~1 h, far too short for any real source binary
  (session 24: a K5 dwarf's minimum, Roche-filling, period is ~6.4 h). The 1L2S / 2L2S stay static.

## 2026-12-17 — session 35

### Built
- **1L2S plots** (user): a square source-plane inset in `fit_1l2s.plot()` (`plot_source_plane()`: both disks at true size,
  parallel tracks, lens; `search.square_inset()` extracted from `plot_caustic_inset()`, shared); `plot()` generalised (any
  models dict, `main` = the model the data are aligned by, an `inset` callable); `--replot` for fit_1l2s.py and
  fit_2l2s.py; the first 2L2S fit_lc.png (caustics in the inset). `--no-overlap` 1L2S run (disks apart on the sky).
- **Search redesign, bottom-up** (user: "if your current results are garbage, refining garbage has no meaning"; grilled in
  rounds, Q1-Q20; ponytail; Claude wrote it, user reviews per layer). Agreed: (1) a single-lens layer with its own
  injection gate, (2) a 1L2S grid of starts, (3) stratified injections; 2L2S parked; old 1L2S outputs in `<short>/pre35/`.
- **Layer 1, `scratch/single_lens.py` + `slurm/single_lens.sbatch`**: starts on a (t_eff, t_star) grid in days, all four
  of (t0, t_eff, tE, t_star) free from each, no parallax; the best solution per finite-source regime (u0 < rho, < 10 rho,
  point-like) within 10 each through the unchanged `search.parallax_search()`; final `polish()`. Gate: 14 injections.
  **Accepted** (user). search.py still uses fit_fspl.
- **Layer 2, fit_1l2s.py's search rebuilt**: `event.profile_flux` / `flux_residuals` take one magnification row per source
  (backward-compatible; each source its own fs, all > 0); grid of starts (source 2 at every epoch x 8 t_eff_2 x 7 t_star_2,
  source 1 from the single-lens regime starts and, after the first gate run, also t_star 0.01-0.3 d) -> stage A (500-eval
  Nelder-Mead, all 7 free, fluxes profiled, no qF) -> stage B (distinct within 30 polished) -> refine x 4 signs x 2 piE
  starts in the fit vector. Injection PASS = within 1 of the truth's refit. fit_2l2s.py keeps its own scan constants.

### Learned & open questions
- **Session-34 reruns** (pre35/): 1L2S 408.17 vs 2L1S 411.05 vs FSPL 575.0 at K at FSPL, Delta BIC +16.2 (2L1S
  preferred, all of it the parameter penalty); K at 2L1S -1.4 (degenerate). 2L2S 403.51, BIC 30.7 worse than the 2L1S; its
  tiny second source (t*_2 0.0016 d, 1.6% of I) flattens MDM night 1 (runs z +0.15) -- fitting noise, and ~10x the
  primary's surface brightness in I yet redder. Control (O-03-BLG235): Delta BIC +239, chains converge.
- **The old 1L2S search failed exactly where it mattered**: 6 of 16 injections missed, every miss with source 2 over the
  lens (|t_eff_2| <~ t*_2), every pass with it farther; the real best 1L2S is in that regime (t_eff_2 -0.016, t*_2 0.040 d).
  Causes: search.fit_fspl starts rho at 1e-4 (both nulls stuck at ~880 vs ~580), source 1 frozen at that biased FSPL in
  the scan, point-source templates never over the lens, a local refinement asked to move tE / t* by 7-9x.
- **Overlapping disks are allowed** (user: they could be eclipsing; Claude had called it impossible): the real objection is
  that touching/overlapping stars orbit in hours (~45 R1/d for a ~2 R1 orbit vs the lens's ~17 R1/d), so a static model
  can't describe them, and a front star would hide the back one's light (the model adds both full disks). `--no-overlap`
  costs 0.63 (408.80; Delta BIC +16.9 / +0.9): the fit sits on the bound (touching), source 2 0.88 R1 at 3.7% of I.
- **Layer 1 lessons** (3 failed gate runs before the 4th): holding t_eff, t_star fixed per cell at 0.1 dex fails -- a 26%
  step costs hundreds at MDM's precision, so no cell sat near the truth (Claude's design error, agreed in Q7, caught by the
  gate); ranking parallax candidates by chi2 spent every slot on one basin; a "t* < t_eff/3 is point-like" merge swallowed
  the point-source basin on O-05-BLG169 -- the finite-source regime is the right split. VBM's ESPLMag reads its table out of
  bounds for rho > 100 (prints "Source too large!"): now rho <= RHO_MAX in the grid.
- **Layer 1 gate**: 14/14 within 1 of the truth's refit (incl. O-05-BLG169's own single lens: 553.90 vs 553.90, 619.83 vs
  620.02); O-03-BLG235 2287.13 (old 2289.21); O-05-BLG169 783.52 vs the old 781.86 -- two separate minima of its tE-piE_N
  valley (tE 96 / |piE| 4.0 -> 783.5; tE 119 / 3.6 -> 781.3, `slurm/output/s35_valley.log`); polishing can't cross,
  parallax_search lands in either. Why: the peak fixes t0, t_eff, t*, fs*tE but not tE; tE lives in the weak, blended
  wings, where piE's component perpendicular to Earth's acceleration (here piE_N, near the ecliptic) acts symmetrically
  like tE. Accepted as a known limit (user); fixing it means multi-start parallax cells in search.py.
- **Layer 2 gate, first pass** (old starts): 5 of 6 old misses now pass (3, 7, 11, 13, 16; 11 was 90 short, now 2.5
  better than the truth's refit); both nulls fine (Delta BIC -32, -33; were false positives at +69, +72); **seed 4 missed
  by 34** -- source 2's spike biases the single-lens fit to t* 0.001-0.012 vs the truth's 0.081, too far for stage A ->
  T_STAR1 source-1 starts added (Q20). Stage A: 4.5-11k starts in ~3 min on 24 CPUs; runs ~5-6 min. O-03-BLG235's run
  first failed the equal-sources self-check: its FSPL has rho 0.103 > RHO_MAX (outside the 1L2S bounds) -- now skipped.
- Login-node Python stalled ~2 min twice on the shared disk (edits went through).
- graphify refreshed (new single-lens layer).
- **Running at save**: 6066587 (seeds 3, 4, 7, 11, 13, 16 with T_STAR1 starts); 6065690 (real O-05-BLG169) and 6065953 (real
  O-03-BLG235) -- both started before T_STAR1, so rerun them before reading a real verdict.

### Next session (confirmed)

1. Read 6066587: seed 4 must land within 1 of its truth's refit, seeds 3/7/11/13/16 must still pass with the
   T_STAR1 starts. If seed 4 still misses, diagnose that before anything else.
2. Rerun the real O-05-BLG169 and O-03-BLG235 1L2S searches with the T_STAR1 starts (6065690/6065953 used the
   old ones -- don't read them in detail) and only then read a verdict; rescore session 34's 408.17 best
   under the new K, to check the new search does at least as well.
3. Then layer 3: categorised injections through the full pipeline incl. MCMC; the real event's verdict counts
   only if its category recovers >= 90%. The 2L2S rebuild and search.py's fit_fspl swap wait for that design.
4. One-liner alongside 2's replots: a centre dot per source in `plot_source_plane()` so source 2 is visible.
