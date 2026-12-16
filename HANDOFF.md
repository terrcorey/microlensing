# Handoff: from the microlensing playground to a proper package

For: the agent setting up the new microlensing pipeline package. Read it alongside the user's own brief
(direction, rules, versioning, custom commands). That brief is the spec. This report covers what 32
sessions of exploration in `/sharedscratch/gyc1/microlensing` (2026-09-14 to 2026-11-02) learned. The
new package should build on it, not rediscover it. Paths below are relative to that repo. Its `CLAUDE.md`
and `CHANGELOG.md` have the detail behind each point. Search `CHANGELOG.md` for "session N".

---

## 1. What exists and what to reuse

- **Events used as test fixtures** (raw data in `data/`, fetched by `download_data.py` from the NASA
  Exoplanet Archive):
  - **OGLE-2005-BLG-086**: single lens, one telescope. Parallax is detected (piE ~ (0.27, 0.10)).
  - **OGLE-2003-BLG-235**: Bond et al. 2004, the first microlensing planet. OGLE I mags plus MOA
    difference-imaging (DIA) flux. s 1.12, q 0.0039, caustic crossing.
  - **OGLE-2005-BLG-169**: Gould 2006 / Bennett 2015. Four archive tables (OGLE, MDM, Auckland, FTN).
    Neptune-mass q ~ 6-8e-5, a resonant caustic, about a 2% signal. This is the hard case.
- **The current best design** is the config-driven pair `event.py` (loader plus flux model, ~170 lines)
  and `search.py` (blind search, refinement, MCMC and diagnostics, ~1300 lines). The configs are
  `input/<short>.toml`. Each `[[instruments]]` entry gives path, `kind` ("mag" or "dia"), band, `K`,
  limb darkening `ld`/`ld_sigma`, and `time_fmt`. **Port the ideas, not the file.** `search.py` grew by
  accretion and mixes stages, caching, plotting and CLI in one module.
- **Magnification engine: VBMicrolensing 5.6.1** (C++ with Python bindings). It handles point source,
  finite source and limb darkening for 1L and 2L. Cost is ~9 ms per O-03-BLG235 light curve. The
  in-house numpy/torch finite-source code was ~100x slower and is kept only as a cross-check. Earlier
  (VBBinaryLensing 3.7) versions **hung forever on NaN/inf input** and on wide-binary, high-A cases. VBM
  fixed the second; the first is now guarded in our own code.
- **Cross-checks that passed and are worth turning into tests**:
  - Point-source 2L1S vs MulensModel: ~1e-9.
  - Parallax vs MulensModel: 6.8e-7, after two sign bugs were found by brute-forcing all 8 sign
    combinations.
  - VBM vs the old VBBL: chi2 within 0.004 on 15 refined solutions.
  - `scratch/check_search.py`: an 8-item self-check of guards, pool failure, checkpoint/resume,
    coordinate round trips and Jacobians. These are ready-made smoke tests.

## 2. Conventions that cost real debugging (bake them in from day 1)

- **Time**: HJD - 2450000 internally. Some archive tables are "Geocentric JD" and need the
  light-travel correction (up to ~8 min). PSPL can't tell the difference, but a caustic exit timed to
  +/- 9 min can. Loaders should validate times, because a wrong `time_fmt` produces implausible values.
- **Flux model per instrument**:
  - "mag": F = fs*A + fb. "dia": F = fs*(A - 1).
  - fs and fb are profiled analytically, with one weighted least-squares solve per trial, never sampled.
  - **fb must be allowed to go negative.** FTN, MDM and Auckland archive "mags" are offset-scaled
    (difference-imaging-like, with the reference frame taken while magnified), not total-flux mags.
    Only fs <= 0 is rejected.
- **Magnification depends on the model** through the blending degeneracy. On O-05-BLG169 the FSPL and
  2L1S fits give OGLE fs 0.025 vs 0.107 at the same baseline, so the same data "in A" differ ~4x.
  Plot and compare in observed flux or in a reference instrument's magnitudes, never in "A" taken from
  one model.
- **Parallax**:
  - Gould (2004) geocentric frame, with `t0_par` fixed at the parallax-free fit's t0.
  - N/E are **ecliptic** (since session 31; was equatorial). The choice moved O-05-BLG169's weak
    parallax fit enough to change the error-bar scaling K.
  - Ephemeris offsets are precomputed once per dataset (astropy), never inside the likelihood.
- **u0 sign matters once parallax is on.** (u0, alpha) and (-u0, -alpha) are distinct mirror
  solutions. Initial guesses must never be shared across datasets: a reused guess once converged to the
  wrong-sign solution with a falsely tight posterior.
- **Limb darkening**: VBM's linear `a1`, u convention. Free LD (Gaussian prior, sigma 0.1) is never
  constrained by O-05-BLG169's data (posterior = prior) and trades against rho.
- **Error rescaling K** is per instrument, k^2 = chi2 / (N - n_par). Under the FSPL it is conservative.
  Under the 2L1S it is optimistic and circular (it uses the model being tested). MDM's K is 0.5-0.64 at
  2L1S vs 1.29 at FSPL: either the errors are ~2x too big or the 2L1S overfits MDM.

## 3. Timings (24-CPU SLURM jobs on hypatia unless noted)

Per-call costs (single core):

| Operation | Cost |
|---|---|
| 2L1S finite-source chi2, O-03-BLG235 (~1500 pts) | ~10 ms |
| 2L1S finite-source chi2, O-05-BLG169 (~580 pts, A ~ 800) | 100-270 ms (~4 ms per MDM point) |
| Pathological calls (Cassan starts implying tE ~ 1e3-1e6 d; trajectories down the axis through cusps) | 0.5-109 s, and once never returned |
| Blind FSPL fit (~2100 chi2 calls) | ~1 s |
| Old in-house finite-source light curve | ~1 s (vs VBM ~9 ms) |

Search stages:

| Stage | O-03-BLG235 | O-05-BLG169 |
|---|---|---|
| Grid cell, point-source screen | ~30-60 s | ~11 s |
| Grid cell, finite-source polish | ~100 s | ~4-5 min; resonant cells 6-8x more (329 -> 2573 s); some needed a 2 h timeout |
| Full (s, q) grid, 1025 cells (log q step 0.25) | ~0.5 h | ~10 h finite |
| Fine grid, 1769 cells (log q step 0.1) | ~1 h | days |
| **Whole search end to end** (grid, refine, MCMC, diagnose) | 55 min; fine-q 1.5 h | 43 h base; **6.4 days fine-q**; drop-one runs 6-56 h |
| MCMC alone (32 walkers x 12000 steps) | 16 min | 12 h |
| Diagnose/plot stage from saved outputs (8 CPUs) | ~2-3 min | ~2-3 min |
| Sensitivity map (25 x 51 (s, q) x 24 alphas) | 12 min | > 12 h (timed out; 32-180 s/cell) |
| One injection-recovery run (refine stage) | 0.3-2 h | 30 h to > 48 h (two hit the 48 h limit twice) |

Other resource facts:

- Worker memory is flat at ~250 MB RSS. Memory has never been the problem; heavy-tailed CPU time
  per call has.
- MCMC parallelism tops out at nwalkers/2 = 16 processes, so more cores don't help one sampler.
  Running several modes' samplers on one shared pool gave 3.3x for 4 modes.
- **The hot path is already C++** (VBM `BinaryMag2`). Profiling found nothing to gain in Python.
  Loosening `RelTol` 1e-3 -> 2e-3 moves chi2 by more than 1, so it was rejected. C++ in the new package
  pays off only for something VBM doesn't do, not for speed on what it already does. The user's
  "pure Python first" plan is right.
- The cost to beat is **the number of expensive calls the search makes**, plus their heavy tail.

## 4. Engineering failure modes (design against these)

1. **Hangs and segfaults inside the C++ library kill whole jobs.** `multiprocessing.Pool` silently
   respawned segfaulted workers and lost their tasks, and two jobs idled ~40 h. Use
   `ProcessPoolExecutor` (spawn context), which raises `BrokenProcessPool`. For tasks that can hang,
   use `pebble.ProcessPool` with per-task timeouts that score inf, log, and respawn the worker.
   Refinement and MCMC still have no timeout.
2. **Guard every likelihood before the C++ call**: non-finite theta; rho < 1e-5 (FSPL) or > 0.1;
   |piE| > 5; (s, q) outside the box; tE above a ceiling (2 x the FSPL tE). Return inf, never pass
   NaN in.
3. **Caches must be keyed on everything that changes the result**: config hash, library version, search
   settings, *and* derived quantities such as K. One stale-key incident recomputed a 2-day grid and
   deleted refined results with no backup. A recompute must never delete outputs that have no backup.
4. **Checkpoint everything long.** Grid cells (write-then-rename, so a killed run resumes), MCMC chains
   every 200 steps with the start stored, and a per-cell `timed_out` record so a longer timeout retries
   only those cells.
5. **Jobs import the code at start.** Editing core modules while a job queue runs changed K in later
   jobs and invalidated their caches. Snapshot the code per job, or make the cache key catch the change.
6. **Plotting code must never feed the fits.** A zoom-window padding change silently moved the
   tE ceiling (fixed in session 32 by splitting `event_span()` out of `find_zoom_window()`).
7. **Cluster hygiene**: see section 7. Since py-spy can't attach, debug hangs by logging theta
   *before* each call, as `scratch/stall_probe.py` does.
8. **Progress bars and pools**: with `as_completed`, a single hung task hides until it is the only one
   left. Show completed/total *and* the age of the oldest running task, or use a per-task timeout. This
   is directly relevant to the tqdm and memory-monitoring tooling the user wants.

## 5. Statistical findings (most relevant to the brief)

### 5a. Model checking: the requested first feature has real precedent here

- **O-05-BLG086 under plain PSPL**: chi2/dof 2.14, standardized-residual std 1.46. The largest
  residuals **cluster in specific time windows** rather than scattering, which is the "model is wrong"
  signature. Adding parallax took chi2/dof to 1.50 and removed the clusters. **This is a ready-made
  positive test case** for the flagger: PSPL without parallax should be flagged, PSPL with parallax
  should pass.
- **O-03-BLG235 under PSPL, OGLE only**: chi2/dof 2.0 and a clean unimodal corner, yet the event is a
  known binary. The anomaly shows only at the peak, mainly in MOA. Lesson: **global chi2/dof and
  posterior shape don't catch a wrong model**; localized checks per instrument do.
- **O-05-BLG169 MDM night 1 under the best 2L1S**: a residual "wave". Wald-Wolfowitz runs test z = -4.2,
  lag-1 autocorrelation +0.59, while chi2/pt is 0.20 because MDM errors are ~2.2x too large. Ruled out
  as causes:
  - linear limb darkening, at any value;
  - airmass and the reported error (correlations -0.09 and -0.12; detrending leaves z -3.7 to -4.2);
  - xallarap (physically impossible at ~1 h periods).
  The Lomb-Scargle false-alarm probability (4e-12) was meaningless: it assumes white noise, and the
  data hold only ~2.5 cycles. The resonant-crossing solution shrinks the wave (z -4.5 -> -3.5) without
  removing it. Seeing-dependent blending is untestable without a seeing column.
- **What this implies for the checker's design**:
  - Segment per instrument and per night or season. Dense-cadence instruments dominate global
    statistics.
  - Use sign-run and autocorrelation tests on time-ordered residuals, plus signed residual sums in
    windows either side of the peak and the anomaly. Those windows catch the user's "under the points
    on one side, over them on the other" case.
  - Use chi2/pt per segment, but **don't trust it alone**: error bars are often mis-scaled, both ways.
  - Report "correlated residuals" separately from "wrong model". Systematics (seeing, reduction
    artefacts) produce the same signature, and the checker can't tell them apart without more inputs.
  - Spectral tests need a red-noise-aware null, or they will cry wolf.
- **"Where the models differ" is not "where the data gain chi2."** On O-05-BLG169 the largest
  2L1S - FSPL difference (~0.1 mag) sits where there is a single OGLE point. A checker should also
  report model divergence in places with no data (an unconstrained region), not only residual structure.

### 5b. Model comparison and detection

- The planet is claimed when Delta BIC (FSPL+parallax vs 2L1S, K from FSPL) > 10. Results:
  - O-03-BLG235: Delta BIC 410, recovering Bond's s/q blind.
  - O-05-BLG169: Delta BIC 145, but it **rests on MDM alone**. Dropping MDM gives Delta BIC -3.4,
    while dropping FTN or Auckland leaves 126-137.
  - **Drop-one-instrument tests are cheap and decisive.** They belong in the package as a standard
    diagnostic.
- Known BIC caveats: it penalizes parameters, not the search (look-elsewhere effect); it assumes
  correct, independent errors; and K at 2L1S is circular. Evidence from nested sampling (dynesty) was
  proposed and never built.
- **The parallax-only null hypothesis must be searched as hard as the planet.** A (piE_N, piE_E) grid
  for both u0 signs, refined. Otherwise the planet's Delta chi2 is inflated.
- **Single-lens mimics**: wide planets (s 2-3) are absorbed by a refit FSPL (it absorbs a median 94% of
  the Delta chi2 measured against the planet simply removed). Measure detectability against a *refit*
  null, never against "planet removed".

### 5c. Degeneracies (the user's current research focus)

- Recurring pairs:
  - the (u0, alpha) <-> (-u0, -alpha) mirror;
  - s <-> 1/s close/wide twins;
  - caustic **crossing vs near miss** within 2 chi2 of each other: on O-05-BLG169 a near miss
    (s 0.80, q 4e-5) vs a resonant crossing (s 0.995, q 4e-6);
  - parallax vs tE vs blending.
- The classification is "crossing vs near miss by outcome": `track()` plus `caustic_crossing()`, giving
  the closest approach / rho.
- **Our resonant q on O-05-BLG169 sits 15-20x below the literature's** (the archive's MDM has 137 points
  vs the paper's 1025 images). The data, not just the model, can move the answer.
- In injection-recovery, 3 of 4 wrong fits had the true planet among the refined solutions within
  Delta chi2 < 3. Several alternatives are statistically equivalent. **This argues for reporting
  multimodal posteriors and mode catalogues, not a single best fit.** It is directly relevant to the
  brief's "PDFs for s and q" goal.

### 5d. Posterior sampling: never converged

- emcee, 32 walkers x 12000 steps. **Every MCMC run, both events, all sessions, was NOT CONVERGED**:
  - tau 500-1600 steps, so nsteps/tau ~ 7-25 against a target of > 50;
  - acceptance 0.08-0.21.
- Causes: curved degeneracies (u0-tE, rho-tE, s-q-alpha), parameters spanning decades, and walker
  groups split across modes.
- Changes tried: physical reparameterization (t_eff = u0 tE, t_star = rho tE, log s, log q), DE moves,
  and a restarted Nelder-Mead start. They helped burn-in but not mixing.
- **Parallax prior choice moves results.** Flat in the piE vector vs flat in Dominik's (omega_E, pi_E)
  set shifted O-05-BLG169's pi_E from 1.7 to ~0.6. The posterior is prior-dominated. Any "merge the
  distributions" layer must state its priors and test their influence.
- **Prerequisite for the brief's "combine distributions from multiple methods" goal**: the per-method
  posteriors must first be trustworthy. Converged, multimodal-aware sampling (nested sampling, parallel
  tempering, or per-mode sampling with evidence weights) is the foundation for merging them.

### 5e. Search strategy (blind, as the user requires)

- No literature seeds and no tuning knobs toward known answers. Every search knob is judged by its
  **injection-recovery rate** (`scratch/inject.py`, `scratch/sensitivity.py`). Outcomes are found /
  wrong fit / missed / not claimed / null ok / false positive. "Right planet" means s or 1/s within
  0.15 dex, q within 0.2 dex, |u0| within 0.2 and alpha within 20 deg, with the mirror allowed.
- Pipeline:
  1. A blind FSPL fit.
  2. A (log s, log q) grid. Each cell combines a Cassan (2008) caustic-crossing screen (point source)
     with standard-parameter starts, then a finite-source polish. Both families are kept per cell.
  3. Local minima, refined all-free with mirrors.
  4. Per-mode MCMC.
- Lessons:
  - **A log q step of 0.1 is needed; 0.25 missed Bond's basin.** The grid chi2 surface is noisy
    (60-80 between neighbours) because of the per-cell local search, not the physics.
  - **A point-source screen is wrong when rho ~ u0** (O-05-BLG169). It ranked the true solutions in
    the wrong order.
  - Refinement optimizer: LM is a slightly better local polish but never changes basin. A short
    32 x 500 emcee "burn" before Nelder-Mead changes basin (better in 9/17 runs, worse in 0).
  - **A dominant anomaly breaks the blind FSPL seed** (inj05: tE 0.92 d vs a true 57.8 d), which
    cascades into every later stage. A robust/clipped seed fit is parked as
    `scratch/clip_fit_fspl.patch`.
  - The s = 1.00 grid row scores 60-70 worse in the standard family. The likely cause is starts landing
    inside the big resonant caustic; it is unverified.
- Recovery so far, O-03-BLG235 (16 planets + 4 nulls):
  - fine grid: 7 found, 2 wrong fit, 0 missed, 7 not claimed (undetectable), 0 false positives;
  - coarse grid: 5 found, 4 wrong fits.
- The sensitivity maps (median Delta chi2 vs a refit FSPL over alpha) predict detectability well: the
  Gaudi & Sackett wedge, reaching log q -3.2 (O-03-BLG235) and ~ -5.0 (O-05-BLG169) at s ~ 1.

## 6. Open problems and exploration directions (roughly by leverage)

1. **Residual-structure model checking**, the requested first feature. Section 5a gives the tests and
   two labelled fixtures:
   - O-05-BLG086 PSPL with vs without parallax;
   - O-03-BLG235 PSPL vs 2L1S, which should flag the MOA peak;
   - O-05-BLG169's MDM wave as the hard, ambiguous case.
   Injections give unlimited labelled cases: fit FSPL to an injected planet and check the flag fires
   where the sensitivity map says it should.
2. **Converged, multimodal posteriors with evidences.** Nested sampling (dynesty, ultranest) or
   per-mode sampling with evidence weights. This is also the natural route to a principled model
   comparison that replaces BIC.
3. **"Multiple reduction methodologies" needs pinning down with the user first.** It could mean:
   - different *photometric* reductions of the same images (archive DIA vs PSF vs re-reductions; the
     MDM 137-point vs 1025-image issue shows this matters), or
   - different *analysis* choices (likelihood: Gaussian, Student-t, Huber; priors; parameterization;
     optimizer).
   The playground tried several likelihoods on O-03-BLG235 (session 11). They disagreed far more than a
   likelihood difference should, because the search landscape dominated. Merging options to explore
   once the meaning is pinned down: Bayesian model averaging by evidence, stacking (Yao et al. 2018), or
   a hierarchical "method offset" model.
4. **A robust blind seed fit**, plus a pre-flight cost probe (`--stage=probe`, never built): time ~20
   random cells and warn on a heavy tail before committing to a multi-day job. Essential for "throw in
   data and walk away".
5. **Shared source-flux ratios across instruments and models.** Today each model profiles fs per
   instrument freely, so the ratio fs_OGLE/fs_MDM differs 4% between models (~0.04 mag, twice the
   anomaly). Tie it via source colour or a common ratio.
6. **Physical priors**: limb darkening from the source colour (Claret tables); a proper-motion prior.
   The Keck check of O-05-BLG169 t* = rho tE is still pending: our rho is ~2x Bennett's.
7. **Alternative models in the mode catalogue**: 1L2S (binary source, the classic planet mimic, Gaudi
   1998) was never built. Xallarap and orbital motion likewise.
8. **Physical quantities** (lens mass, distance; the project's brown-dwarf motivation) need theta_E
   (from rho plus the source angular size) and piE. Neither was taken through in the playground.

## 7. Compute: SLURM on hypatia

Most heavy work will run here. Figures below are from `sinfo` / `scontrol` / `sacctmgr` on 2026-11-27.

### 7a. Cluster layout

- **Nodes**:
  - CPU nodes: 168 cores and ~367 GB each (376000 MB), no GPUs.
  - bigmem: 2 TB. vbigmem: 4 TB.
  - GPU: L40S (8 per node), A100 (4 per node), A30.
- **Filesystem**: `/home` and `/sharedscratch` are the same GPFS filesystem (gpfs01), visible from
  every node. `~/work` is a symlink to `/sharedscratch/gyc1`, so job scripts `cd "$HOME/work/<repo>"`.
- **`/tmp` is node-local.** The Claude scratchpad (under `/tmp`) is invisible to compute nodes. Put
  scripts in the repo or pipe them over stdin (`srun ... python - < script.py`).
- **Account**: `phys`, QOS `standrews` (cpu=9999 per user, so effectively uncapped). Partitions tagged
  QOS `24core` cap each **job** at 24 CPUs; asking for more fails with `QOSMaxCpuPerJobLimit`.
- **Memory**: `DefMemPerCPU` = 1140 MB on CPU partitions. Request more explicitly (search jobs use
  `--mem-per-cpu=2G`); actual use has been ~250 MB per worker.

### 7b. Partitions

| Partition | Max time | CPU cap per job | Nodes | Use |
|---|---|---|---|---|
| `debug` | 2 h | 24 (`24core`) | 1 (compute090, shared with `interactive`) | short `srun` checks, smoke tests |
| `interactive` | 4 days | 24 | same node | not used so far |
| `large-short` | 2 days | none (168 per node) | 30 | normal batch jobs |
| `small-short` | 2 days | 24 | 29 | the old default; its 48 h limit killed O-05-BLG169 grids |
| `large-long` | 30 days | none | 63 | anything that can pass 48 h (`search.sbatch` uses it with `--time=4-00:00:00`) |
| `small-long` | 30 days | 24 | 20 | |
| `bigmem` / `vbigmem` | 30 days | none | 2 / 1 | not needed so far |
| `gpu.L40S` / `gpu.A100` / `gpu.A30` | 4 days | none | 3 / 3 / 1 | unused: the work is per-process CPU (VBM); many processes sharing a GPU would serialize |

Other partitions (`ch4421`, `bl4273`, `dft`) belong to other groups.

### 7c. Practices that worked

- **Login node**: editing, git, logs, `squeue`/`sacct`, `py_compile`, and `np.load` of saved results
  only. Never fits, pools, or imports that compute. This is rule 7 in the old repo.
- **Short checks** run under `srun` on the debug partition, for example:
  `srun --partition=debug --cpus-per-task=2 --mem=4G --time=00:15:00 .venv/bin/python -u <script>`.
  - `--partition` is mandatory; plain `srun` errors with "No partition specified".
  - Use `-u` or `PYTHONUNBUFFERED=1`.
  - Never pipe the output through `grep`/`tail`: it buffers, and the exit code is lost.
  - Part of what looks like runtime is queue wait: a "> 25 min" timing test was really waiting in the
    queue.
- **Batch jobs** use one `.sbatch` per job type in `slurm/`, submitted from there. Logs go to
  `slurm/output/slurm-%x-%j.out` and `slurm/errors/`, both gitignored. Every script exports:
  - `PYTHONUNBUFFERED=1`;
  - `PYTHON_CPU_COUNT=$SLURM_CPUS_PER_TASK`, or Python sizes pools to all 168 cores of the node;
  - `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`, so 24 workers don't each start a BLAS
    pool.

  The template is `slurm/search.sbatch`. Its optional positional args let a light stage reuse it with
  CLI resource overrides, for example
  `sbatch --cpus-per-task=8 --time=01:00:00 --dependency=afterok:<id> search.sbatch <config> diagnose`.
- **Chaining**: use `--dependency=afterok:<id>` for downstream stages. `afternotok` resume jobs pile up
  as `DependencyNeverSatisfied` when the original succeeds, and someone must cancel them.
- **Claude can't `scancel`.** The permission classifier blocks it, so the user cancels jobs. Design
  workflows so a stray job is harmless: checkpoints, and caches that never delete un-backed-up results.
- Pending jobs can be moved between partitions with
  `scontrol update JobId=<ids> Partition=<p>`.
- **24 CPUs per job has been the sweet spot.** emcee uses at most nwalkers/2 = 16 processes, and the
  grid scales roughly linearly. More cores mean longer queue waits. For more throughput, submit many
  independent 24-CPU jobs (as the injection batches did: 20-40 jobs at once) rather than one wide job.
- **Running jobs import the code once at start, and pool workers re-import it when spawned.** Don't
  edit core modules while a queue is running, or later jobs silently run different code (this caused
  section 4.5). The new package could install a versioned copy, or record the git hash and a code hash
  per run.
- **Debugging tools**: py-spy and ptrace don't work (`ptrace_scope = 3`). `sacct -j <id>
  --format=JobID,Elapsed,State,MaxRSS` gives wall time and state. Collect MaxRSS through `sstat` while
  the job runs, or log it in-process, because `sacct` showed it empty for these jobs.

## 8. Recommendations for the foundation

- **Keep a small, deep core with explicit seams**: data loading/validation -> per-instrument flux model
  -> model registry (1L, 2L, parallax on/off, LD) -> likelihood -> search -> sampler -> diagnostics and
  model checks -> plotting. Plotting is read-only on saved results.
- **Treat a fit vector as one typed object.** The playground's NamedTuples plus an "LD appended" vector
  plus MCMC coordinates led to slicing bugs, including a silent s/q <-> piE swap in session 10.
  Parameterizations (Gould, Dominik, Cassan) should be invertible transforms with Jacobians tested by
  finite differences.
- **Testing**:
  - Fast unit tests: cross-checks against MulensModel; coordinate round trips and Jacobians; guards
    return inf.
  - A smoke test: a 3x3-cell grid on O-03-BLG235 (`scratch/ld_smoke/` did this in ~minutes).
  - Slow regression tests run on SLURM, not on the login node: the blind search recovers Bond's
    solution (chi2 ~1100 under the current error scaling).
- **Observability**:
  - Per-task wall time and theta logged *before* every expensive call (that is how hangs were found).
  - Peak RSS per worker.
  - tqdm over completed tasks plus the oldest-running-task age.
  - A summary.txt per run with the run identity: config hash, code version, library version, K, and
    frame.
- **Outputs**: one folder per event. Everything a different sampler or parameterization changes goes in
  its own subfolder (the playground learned this in session 31).
- **Keep the living docs lean.** This repo's CLAUDE.md grew to ~600 lines and its CHANGELOG to ~3000.
  Both became hard to use. The user's split between a short human CHANGELOG and a detailed
  CHANGELOG-CLAUDE addresses exactly this.
- **Working with this user** (from memory and feedback):
  - Blind searches only; literature values are for validation.
  - Never run compute on the login node.
  - Submit SLURM jobs and keep working; don't poll.
  - Give links to plots instead of embedding images.
  - Re-verify carried-over TODOs before repeating them.
  - Confirm scope with `/grill-me`-style questioning before building new features.
  - Under the playground's rules the user writes much of the code; Claude guides, then tidies with
    ponytail. Check whether that holds in the new repo.
