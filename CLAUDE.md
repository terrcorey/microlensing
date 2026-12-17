# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A playground for analysing real microlensing light curves, to learn the
challenges involved in modeling brown dwarf populations with microlensing --
not an application anyone installs or upgrades, at least for now.

**Long-term direction** (confirmed 2026-09-24 via `/grill-me`, see
CHANGELOG): eventually turn this into a config-driven pipeline -- point it
at a new event's data plus a config (file paths, coordinates, instrument
format, model choice, initial guesses) and get a fit, matching the same
full treatment (MCMC posterior, corner plots, derived physical
quantities) the two current datasets already get. That conversion doesn't
start until the current physics/methodology roadmap (see CHANGELOG) is
further along. Until then, favor implementation patterns that stay
convertible later (parameterized functions over hardcoded per-event
constants, proper module structure) over anything more suited to
notebook-style exploration.

## Rules

1. You are never to edit the rules and instructions sections on your own. 
   The rest are safe to touch, but if you want to edit these sections
   file, the answer is always NO. Instead, draft up what needs to be added 
   or changed and send it to the user directly.
2. You are never to make any git commits and pushes. Read-only commands are
   okay. 
3. If you require access to files outside this `microlensing/` folder, you
   MUST ask for permission from the user first.
4. Before you write or edit any code, check if the ponytail skill is
   active. If not, confirm with the user that this is intended before
   proceeding.
5. Prioritize a clean, scalable, legible codebase: prefer one shared
   implementation over copy-pasted logic across scripts, keep one-time/
   dev-script code and output separated from the regular pipeline
   (`scratch/`, see "Output layout" below), and fold single-caller files
   into their one caller instead of leaving them as separate scripts.
6. Your main role in this repository is to act as a guiding role, unless 
   the user specifies otherwise. Give an overview rundown of what needs 
   to be done, give suitable hints and direction to the user but allow 
   the user to write their own code. After they finish, you can simplify 
   using ponytail and tidy up.
7. If you are working on a remote cluster (hypatia), never run anything
   heavier than editing, git, log reading, job status queries or a syntax
   check on the login node -- it is shared, and a stray fit or process
   pool degrades it for every other user. That includes importing any
   module that fits at import time (scratch/fit_2l1s.py and everything
   importing it). Use `srun --partition=...` for short interactive runs
   and `sbatch` for anything long or parallel; see "Login node vs compute
   nodes" under Setup and commands. If unsure, ask before running.
8. When you submit a job to be run on the cluster, don't stop working and
   wait for the job to finish. Just move on and continue with the rest of
   the work.


## Instructions

1. If the user says "get up to speed": read this file and CHANGELOG.md to
   understand the most recent changes and any stated short/long-term goals.
   If CHANGELOG.md has no goals recorded, use `/grill-me` to establish what
   the user wants to work on this session.
2. If the user says "save state": review the session's changes. If they
   changed the architecture/commands described in this file, you should 
   apply the changes below (but never rules and instructions). Log a summary to
   CHANGELOG.md as a new dated entry (see its own header for the format), then 
   run /graphify --update if major architectural changes have occured to ensure 
   the graph is consistent with current structure. Then suggest possible goals
   for next session and use `/grill-me` to confirm them with the user before 
   adding them to that entry.
3. Whenever the user describes wanting to do or build something that isn't
   already covered in CHANGELOG.md, use `/grill-me` to reach a consensus
   before taking any action.
4. When you are looking for relevant information in the codebase, use the graphify
   output (`graphify-out/`) to help locate the required files easily.

## Setup and commands

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt


python3 download_data.py               # fetch raw photometry into data/ (skips files that already exist)
python3 preprocess_binary_data.py      # required before mcmc_fit_binary.py (see below); absorbs the old joint_fit.py

python3 mcmc_fit.py --stage=raw        # results/O-05-BLG086/pspl/raw_lc.png
python3 mcmc_fit.py --stage=quicklook  # + pspl/fit_lc.png (curve_fit point estimate, no MCMC)
python3 mcmc_fit.py                    # default --stage=mcmc: + pspl/corner.png
                                        #                        pspl/hist.png
                                        #                        data/processed/O-05-BLG086_fit_summary.dat

python3 mcmc_fit_binary.py --stage=raw
python3 mcmc_fit_binary.py --stage=quicklook
python3 mcmc_fit_binary.py             # default --stage=mcmc: runs both fits below, in order:
                                        #   run_ogle_only_diagnostic() -> pspl/{fit_lc,hist,corner}_ogle_only.png
                                        #   run_joint_fit()            -> pspl/{fit_lc,hist,corner}.png (canonical)

python3 search.py --config input/O-05-BLG169.toml --stage=raw   # FSPL fit + results/<short>/raw_lc.png only (~1 min: srun, not login node)
python3 search.py --config input/O-05-BLG169.toml --stage=diagnose   # FSPL + parallax grid refit, then (vi) on saved outputs
                                        # (~2-3 min on 8 cores): sbatch --cpus-per-task=8 --mem-per-cpu=1G --time=01:00:00 \
                                        #   [--dependency=afterok:<search job>] search.sbatch ../input/<short>.toml diagnose
python3 search.py --config input/O-03-BLG235.toml   # new config-driven pipeline (session 19), heavy:
                                        # run as `sbatch slurm/search.sbatch ../input/<short>.toml` from slurm/
                                        # --param omega_E (default, Dominik) | pi_E (Gould): MCMC coordinates + prior,
                                        # outputs in results/<short>/<param>/ (session 31); sbatch's $4
srun --partition=debug --cpus-per-task=2 --mem=4G --time=00:10:00 .venv/bin/python scratch/check_search.py
                                        # session-22..26 self-check: chi2 guards, fail-loud pool, MCMC checkpoint/resume,
                                        # MCMC coordinate round trip, caustic_crossing(), free LD, tE ceiling, cell timeout + retry,
                                        # session 30: resid_binary() == chi2_binary(), lm()/burn() never worsen their start,
                                        # session 31: ecliptic sky_basis(), --param round trips + omega_E's prior Jacobian
srun --partition=debug --mem=4G --time=00:15:00 .venv/bin/python scratch/inject.py make \
    input/O-03-BLG235-fineq.toml --grids input/O-03-BLG235.toml input/O-03-BLG235-fineq.toml
                                        # session 27 injection-recovery -> scratch/injections/<short>/inj<NN>/, then from slurm/:
                                        #   for f in ../scratch/injections/<short>/inj*/*.toml; do sbatch search.sbatch $f refine; done
srun --partition=debug --mem=8G --time=00:45:00 .venv/bin/python scratch/inject.py tally scratch/injections/<short> [--plot] [--refine lm|mcmc]
                                        # outcome per run + tally_<grid>.npz; --plot: fit_lc.png / fit_lc_truth.png per run;
                                        # --refine: score refined_<method>.npz -> tally_<grid>_<method>.npz, fit_lc_<method>.png
srun --partition=debug --mem=8G --time=00:15:00 .venv/bin/python scratch/inject.py montage scratch/injections/<short>
                                        # session 28: one outcome-framed image per grid -> <short>/montage_<grid>.png
(cd slurm && sbatch single_lens.sbatch --config input/<short>.toml)   # session 35: blind single-lens search -> scratch/single_lens/<short>/map.png
(cd slurm && sbatch --array=0-13 single_lens.sbatch --config input/<short>.toml --inject)   # its gate: PASS = within 1 of the truth's refit
(cd slurm && sbatch 1l2s.sbatch --config input/<short>.toml)   # 1L2S vs FSPL + the saved 2L1S -> scratch/1l2s/<short>/ (~20-40 min)
(cd slurm && sbatch --array=0-7 1l2s.sbatch --config input/<short>.toml --inject)   # synthetic 1L2S, seed = array index
                                        # (--null --inject: no second source); last line of each log: PASS / MISSED
                                        # --no-overlap: disks apart on the sky -> <short>/no_overlap/; --replot: fit_lc.png from best.npz
(cd slurm && sbatch 2l2s.sbatch --config input/<short>.toml)   # PARKED (session 35): planet + second source -> scratch/2l2s/<short>/
                                        # --replot: fit_lc.png only (debug srun)
(cd slurm && sbatch sensitivity.sbatch ../input/<short>.toml)   # Delta chi2 sensitivity map -> scratch/sensitivity/
.venv/bin/python scratch/sensitivity.py scratch/sensitivity/<short>.npz   # re-plot only (+ tally outcomes), login-safe
```

## Config-driven pipeline (session 19, M1-M5 written, M3-M5 not yet validated)

Configs so far: `input/O-03-BLG235.toml` (regression test vs Bond) and
`input/O-05-BLG169.toml` (session 20: 4 NASA Exoplanet Archive tables --
OGLE I, MDM I, Auckland unfiltered, FTN R -- all `"mag"`, HJD; the 22 SMARTS
points aren't on the archive, MDM's 137 points vs the paper's 1025 images
looked binned, but night 1's 127 are at a uniform 1.46 min cadence (session 24); FTN's "mags" are a negative-offset flux scale, absorbed by a
free-sign fb -- see the TOML comment; `ld` values rough, not from the source
colour; MDM and Auckland are offset-scaled too, fb < 0). `input/O-05-BLG169-no{OGLE,MDM,Auckland,FTN}.toml` (session 21):
drop-one sensitivity copies, each its own `short_name` (see dataset_names.txt;
noOGLE dropped in session 22: without OGLE's baseline parallax is unconstrained
and pins on the |piE| = 5 bound). `input/O-03-BLG235-fineq.toml` (session 22):
log q step 0.1 instead of 0.25 -- the 0.25 grid put no cell near Bond's q;
`input/O-05-BLG169-fineq.toml`, same change, testing whether it finds the published resonant caustic. Every config has `log_s = [-0.7, 0.7, 0.05]` (s 0.2-5, session 25; was 0.1-10).
All six O-05-BLG169 configs have `ld_sigma = 0.1` on every instrument (session 24: free LD); the
O-03-BLG235 ones keep LD fixed. `scratch/ld_smoke/O-03-BLG235-ldsmoke.toml` is a 3x3-cell free-LD smoke
config (outputs in scratch/ld_smoke/out/ via `short_name = "../scratch/ld_smoke/out"`).

The long-term direction above has started. Three pieces, independent of the
old PSPL pipeline (which stays as is until O-05-BLG086 also runs as a config):

- `input/<short>.toml`: one config per event (stdlib `tomllib`): `short_name`,
  `ra`/`dec`, a `[grid]` table (`log_s`/`log_q` as `[lo, hi, step]`,
  `n_alpha`), and one `[[instruments]]` entry per telescope: `name`, `path`,
  `kind` (`"mag"` -> flux = fs*A + fb; `"dia"` -> flux = fs*(A - 1)), `band`,
  `K` (manual error multiplier, applied to the raw error before mag->flux),
  `ld` (VBM's linear `a1`, u convention), optional `ld_sigma` (session 24: LD free in
  refinement + MCMC, one coefficient per band, Gaussian prior mean `ld` / sigma `ld_sigma`,
  bounded [0, 1]; every instrument of a band must agree), `time_fmt` (`"HJD"`,
  `"HJD-2450000"`, or `"Geocentric JD"` -> astropy heliocentric light-travel
  correction, up to ~8 min). No literature initial guesses.
- `event.py` (library): `load_event()` -> `Event(short_name, coords, grid,
  instruments, ld_prior)` (`ld_prior`: (band, mean, sigma) per free-LD band, sorted;
  `with_ld(event, ld)` sets those bands' coefficients, `ld_penalty()` is the prior as a
  chi2 term), each instrument an `Instrument` NamedTuple holding (time, flux,
  flux_err) plus `dsN`/`dsE` parallax offsets (zero until
  `with_t0_par()`). `flux_residuals(event, A)` takes one magnification array
  per instrument and profiles fs/fb with one weighted `lstsq` (kind only picks
  the design matrix; since session 35 an instrument's A may be one row per source, each its own fs, one fb --
  the 1L2S grid; every source flux must be > 0); `error_scale()`/`rescale()` derive/apply per-instrument
  k. Nothing loads at import time; spawned Pool workers get the Event via
  `initializer`. `load_instrument()` drops non-finite / zero-error rows, sorts
  by time and raises on implausible times (a wrong `time_fmt`). `event_span()` (session 32): the unpadded
  span of points >= 5 sigma above the median baseline -- data logic, used by the tE ceiling; plots pad it
  through `zoom_utils.find_zoom_window()`, so a plot default can never move a fit again.
- `search.py` (CLI): (i) blind FSPL fit (t0 from the median-smoothed peak,
  u0 x tE grid, no parallax -> `plain`, whose t0 is `t0_par`), then
  `parallax_search()` (session 22, search/diagnose stages only; `--stage=raw`
  keeps the two-start fit): FSPL at fixed (piE_N, piE_E) on a 0.25-step grid
  inside |piE| <= 5, for each u0 sign (`fspl_cell`), the 3 best local minima
  refined all-free -- the parallax-only null hypothesis searched as thoroughly
  as the planet; k (error rescaling) derived at it (with LD free: the refinements free it,
  so K comes from a free-LD FSPL). **Fit vectors** (session 24): a fit is the model's fields
  then one LD per `event.ld_prior` band (`as_fspl()`/`as_binary()` slice, `labels()` names,
  `ld_start()` = the prior means); `fspl_A`/`binary_A`/`chi2_*` take either, and a bare
  FSPL/Binary keeps the config's LD -- so both grids, `fit_fspl` and `fspl_cell` run LD fixed.
  `chi2_*` are data-only (LD outside [0, 1] -> inf); `refine_fspl`/`refine` minimise chi2 + LD
  prior and `log_prob` adds it, so refined.npz chi2 and chain log_prob carry the prior term,
  summary/BIC chi2 don't; BIC k = len(fit vector). (ii) (s, q) grid, every
  cell runs Cassan over every caustic (`N_SIGMA` = 16 entry/exit abscissae x
  t_in/t_out candidates = largest FSPL residuals + t0 + tE x {-1..1}, best
  `N_POLISH` = 5 Nelder-Mead'd) and `n_alpha` standard starts (`STD_MAXFEV` =
  600) -- 16/5/600 since session 22, ~2.8x the cost of 8/2/300 per cell, and
  only useful together with a finer log q step; each cell keeps the best of *both* families
  (Cassan, standard) separately (`fam_chi2`/`fam_theta` in grid.npz, `chi2` = their min for the
  map/minima; session 23, older caches recompute); the Cassan screen is point source (`rho = 0` ->
  `BinaryMag0`, constant cost) and every polish in a cell fits rho (from t_star = `T_STAR` = 0.03 d,
  session 27 -- was plain's rho tE, which the FSPL barely constrains: 2.7e-5 on O-05-BLG169 under VBM,
  13x below the known solution; costs 6-8x per resonant cell, NOT yet used by any grid rerun) --
  always, since session 26 (the old `finite_grid(plain)` switch, rho >= |u0| / 20, hung on an
  unconstrained plain rho and flipped between fits; `BinaryMag2` itself only integrates near a
  caustic), ~4-5 min/cell on O-05-BLG169, ~5.5x point source -- a point source scored O-05-BLG169's
  true solutions 400-600 worse and the map missed a better resonant basin (session 23; the finite
  cells still missed one known solution at its exact (s, q), 468.7 vs 424.6 -- per-cell search not
  validated); parallax off,
  Cassan abscissae offset half a step off the on-axis cusps (sigma = 0, 0.5),
  cached as `results/<short>/grid.npz` (reused only if config hash `key`,
  `plain`, the inner-search settings and K all match; `key` also hashes the VBMicrolensing version;
  a recompute deletes refined.npz), every finished cell checkpointed to `grid_partial.npz` (a
  killed run resumes); both record `timed_out` per cell (the `CELL_TIMEOUT` it was killed at, 0 =
  finished) and a run with a larger `CELL_TIMEOUT` retries exactly those cells from the cache
  (session 26; pre-26 caches: a cell inf in both families counts as killed at 1800 s). Finite source in the grid was heavy-tailed: <1% of
  calls (trajectories along the axis through cusps, tiny rho) took ~half a
  cell's time, up to 109 s per call; point source ~30-60 s per cell at 8/2/300.
  (iii) `minimum_filter` local minima, best `N_REFINE` = 10 (30 found nothing
  new on O-03-BLG235, session 22); (iv) refinement with everything free from
  both families' best start at each minimum, each with its mirror (-u0, -alpha)
  (each start its own pool task), piE from 0, by `mcmc_fit.polish()` (Nelder-Mead
  restarted with a fresh simplex until a pass gains < 0.1: one run stopped 4-66 short
  of the MCMC best, session 23) -- optionally preceded by `--refine lm` (`lm()`: bounded trust-region
  LM, scipy `least_squares` trf on `resid_binary()` -- chi2_binary's guards as a residual vector --
  Jacobian step 1% of `theta_steps`) or `--refine mcmc` (`burn()`: 32 walkers x 500 steps of
  run_mcmc's log_prob/moves, best sample or the start) (session 30; default `nm` = polish only;
  non-nm results in `refined_<method>.npz`, `refined_name()`; a grid recompute deletes every
  `refined*.npz`), cached as refined.npz with each result's `cell` and
  start `family` (same key; a recompute deletes `mcmc_mode*`); emcee
  (32 walkers, 12000 steps) on the `distinct_modes()` within delta-chi2 10
  (same u0 sign, same crossing class and within 0.02 in log s / 0.1 in log q =
  duplicate), sampled in `to_mcmc(theta, param)` coordinates -- `--param pi_E` (Gould 2004): (t0, t_eff = u0 tE,
  tE, piE_N, piE_E, t_star = rho tE, log s, log q, alpha), -2 log tE Jacobian, priors flat in u0, tE, rho, the piE
  vector; `--param omega_E` (session 31, the default; Dominik 2009 -- parallax a scalar, proper motion the vector):
  (t0, t_w = u0 tE, omega_E_N, omega_E_E = (cos psi, sin psi) / tE, pi_E >= 0, t_star, ...), -log tE Jacobian, priors
  flat in those + rho (= Gould's x 1/(pi_E tE^2); flat in the piE vector is a prior ~ pi_E on its size, which carried
  O-05-BLG169's weak parallax: reweighted posterior pi_E 1.7 -> 0.57) -- `from_mcmc()` back, `JACOBIAN[param]`
  (log-uniform in s, q; alpha bounded
  to one period around the mode's start -- unbounded it was improper; free LD appended unchanged),
  DEMove 0.8 / DESnookerMove 0.2 instead of the stretch move (session 23); chains are
  still saved physical (Gould's fields, either --param) with their `labels`, log_prob = -(chi2 + LD prior)/2;
  `display(theta, param, psi0)` / `display_labels()` turn them into what the corner, trace, summary.txt and the
  fit_lc strip show (omega_E: OMEGA_FIELDS, LD, then derived u0, tE, psi -- psi wrapped within pi of the best's); all
  modes' samplers concurrently on one shared pool, one thread each (emcee
  maps only nwalkers/2 at a time and waits for the slowest chi2: 4 modes ran
  3.3x faster than serially on O-05-BLG169). `run_mcmc()` checkpoints the
  unflattened chain + log_prob (+ its `start`) to `mcmc_mode<k>_chain.npz`
  every 200 steps and resumes only the same mode; `save_mcmc()` plots from
  the file in the main thread (pyplot isn't thread-safe). Per-call cost is
  all inside VBM `BinaryMag2` (O-03-BLG235 ~10 ms, O-05-BLG169 100-270 ms,
  ~4 ms per MDM point at A ~ 800); `RelTol` 1e-3 -> 2e-3 already moves chi2
  by > 1, so it stays. Robustness (session 22): every chi2 rejects
  non-finite theta, rho < `RHO_MIN` = 1e-5 in FSPL (in 2L1S 0 <= rho < RHO_MIN is the exact point
  source, rho > `RHO_MAX` = 0.1 rejected),
  |piE| > `PIE_MAX` = 5, (s, q) outside the config's grid box, and (2L1S, session 25) tE above
  `Event.tE_max` = `TE_FACTOR` (2 since session 26, was 5: a resonant Cassan polish still ran ~5 s/call
  at tE 187 d; every 2L1S so far has tE / FSPL tE <= 1.4) x the parallax-free FSPL tE -- or, when max k at
  FSPL > `K_MAX` = 2 (session 28: a dominant anomaly broke the blind FSPL -- injection inj05, plain tE 0.92 d vs
  57.8, every refinement pinned at the 1.84 d ceiling), x the reference instrument's `event_span` padded by half
  its width each side (= the 0.5-padded `find_zoom_window` it used until session 32) (`reference()`: the longest-baseline "mag" instrument, shared with `plot_fit()`) (set in `__main__` after
  k_fspl; default inf) -- VBBL 3.7 hung forever on NaN/inf input and segfaulted at rho ~ 1e-15
  (the VBM wrappers in lc_models still return NaN on non-finite input);
  `multiprocessing.Pool` respawned segfaulted workers and lost their tasks
  (two jobs hung ~40 h), so every pool is `search.pool()` =
  `ProcessPoolExecutor` (spawn), which raises `BrokenProcessPool` -- except `run_grid()`'s
  (session 25): a `pebble.ProcessPool` (spawn) that kills a cell past `CELL_TIMEOUT` (7200 s since
  session 26, was 1800: resonant small-q finite cells at O-05-BLG169's best solution ran past 30 min),
  scores it inf (logged) and respawns the worker; a dead worker still raises (`ProcessExpired`).
  VBBL 3.7's `BinaryMag2` never returned at s ~ 10, A ~ 2e4, RelTol 1e-3 (session 25; VBM 5.6.1 takes
  6 s there, session 26), hence O-05-BLG169's s range 0.2-5;
  Cassan starts on a tiny close/wide caustic implied tE ~ 1e3-1e6 d (~2 s per chi2), hence the
  tE ceiling, which also drops those starts at the screen. Refinement/MCMC have no timeout: a slow
  call there can still stall a mode (checkpoints bound the loss). (v)+(vi) `diagnose()`
  (end of every search, and `--stage=diagnose`: refits FSPL + parallax grid,
  requires a refined.npz with the current key): per mode nsteps/tau > 50,
  acceptance 0.2-0.5 (fraction of steps a walker moved), full-chain MCMC
  best vs its Nelder-Mead chi2 within 1, trace plot; overall best 2L1S =
  lowest chi2 over refined[0] and every chain's best sample, its +/- from
  the 16-84% of the nearest mode's own chain; BIC (k counts the profiled flux
  parameters) under K at FSPL (conservative, the headline) and K at 2L1S
  (optimistic, circular); `plot_fit()` -> fit_lc.png; `plot_parallax_map()`
  -> fspl_parallax_map.png; summary.txt (`fmt_params()` formats both:
  3 sig figs on the plot, full precision in the file, alpha in degrees).
  Crossing vs near miss (session 23): `track()` (0.1 d polyline over the data span
  + parallax offsets, once per event) and `caustic_crossing(trk, p)` -> (source centre
  crosses a caustic?, closest approach / rho -- to the nearest caustic *vertex*, ~0.25 rho
  coarse on a big resonant caustic, out to `CLOSE` = 0.05 thetaE --, crossing unobserved?);
  summary.txt gets one overall line (best crossing vs best near miss over refined + chain
  bests, Delta > MODE_DCHI2 -> "preferred" else "close", MCMC crossing fraction per mode
  from 200 samples) and one line per refined local minimum; the modes table has class,
  xfrac and psfrac (fraction of samples with rho < RHO_MIN, i.e. point source) columns.
- `plot_fit()` (session 22, after several wrong turns): magnification is
  model-dependent through blending (on O-05-BLG169 the parallax-only FSPL has
  OGLE fs = 0.025 vs 2L1S's 0.107, so the same fluxes mean A differing ~4x),
  so the data are shown in the reference instrument's magnitude system (the
  longest-baseline "mag" instrument, OGLE I for both events), other
  instruments aligned onto it with the 2L1S fit (the published-paper
  convention), both models as predicted reference magnitudes; residual rows
  in mag, each aligned by its own model, shared axis (the fair comparison); the FSPL row also
  draws 2L1S - FSPL per instrument (session 26; black = reference instrument).
  `planet_removed=True` (session 27, `fit_lc_noplanet.png`, both written by every diagnose) is the
  published convention (Gould et al. 2006 / Bennett et al. 2015) instead: that row is the 2L1S-aligned
  data minus the 2L1S with the planet removed (its t0, u0, tE, rho, piE, LD and fs/fb through `fspl_A`,
  lens at the COM), one curve = the planet's signal; the top row adds it dotted.
  Left: the planet-removed model's peak +- 1 FWHM (`peak_window()`, also plot_raw's zoom; session 33); right: the anomaly (centred on the gain-weighted median time of the points where
  2L1S gains > 10% of the largest gain; that core shaded grey and cushioned by `pad` = 3 core widths each
  side, session 32, to judge the models around the anomaly too; `anomaly=(lo, hi)` overrides it exactly,
  no cushion or shading) with a
  square caustic inset (caustics, parallax-curved trajectory + arrow, source
  disk at size rho, lenses if in view; `square_inset(ax)` picks the emptiest corner, shared with fit_1l2s's source plane); a text strip below with the best
  2L1S (+/-, "MCMC NOT CONVERGED" flag), FSPL, chi2 of both, best 6 modes.
  Cross-instrument alignment differs by ~0.04 mag between the two models'
  fits (free fs ratios), see CHANGELOG session 22 "Future developments".
- Magnification is all VBMicrolensing 5.6.1 (session 26; replaced the unmaintained
  VBBinaryLensing 3.7 -- chi2 agrees to <= 0.004 on 15 refined solutions, `scratch/vbm_check.py`)
  (`lc_models.fspl_magnification`, `binary_magnification_vbm`, one module-level `_VBM`,
  `RelTol=1e-3`): its frame matches `binary_trajectory()`'s exactly, ~9 ms per O-03-BLG235
  light curve vs ~1 s for `binary_magnification_fs` (kept as a cross-check;
  the ~100x is contour integration vs 2-D disk averaging, plus cheaper root
  solves -- session 19).
- Outputs: `results/<short>/` (raw_lc.png -- every instrument in magnification via its fs/fb
  profiled at the parallax-free FSPL, `event.to_magnification()`; also `--stage=raw` alone --, grid.npz,
  delta_chi2_map.png, refined.npz, mcmc_mode*_corner.png/_chain.npz/_trace.png, fit_lc.png,
  fit_lc_noplanet.png, fspl_parallax_map.png, summary.txt; `--stage=refine` stops before the MCMC and
  writes fspl.npz -- the FSPL + parallax fit, its chi2, K, key -- instead of the plots/summary). Since session 31
  the top level holds only what no --param changes (raw_lc, grid.npz, delta_chi2_map, refined*.npz, fspl.npz);
  the mcmc_mode*, fit_lc*, fspl_parallax_map and summary.txt go to `results/<short>/{omega_E,pi_E}/` (a refined
  recompute clears both subdirs' chains; `param_dir()` finds a finished run's for scratch readers, falling back to the
  flat pre-31 layout); summary.txt and the plots carry t0_par and the frame. `slurm/search.sbatch` takes the config path as `$1` and an
  optional `--stage` as `$2`, `--refine` as `$3` and `--param` as `$4`, 24 CPUs on large-long (30-day limit; small-short's
  `24core` QOS caps a job at 24 -- 32 hit `QOSMaxCpuPerJobLimit` -- and its 48 h killed O-05-BLG169 grids), BLAS pinned
  to one thread per worker; diagnose jobs override to 8 CPUs on the command line.
- `mcmc_fit.nelder_mead(f, x0, step)` (moved from search.py in session 22): Nelder-Mead from an
  explicit initial simplex, shared by search.py and the old pipeline's `fit_joint_pspl()` /
  `run_joint_fit()` (scipy's default 5%-of-value simplex was ~140 d on t0 and ~0 on zero-started
  piE/fb). `mcmc_fit.polish(f, x0, steps)` (session 23): `nelder_mead` restarted from its own
  result with a fresh simplex `steps(x)` until a pass gains < 0.1 -- search.refine() and
  scratch/ld_test.py. The old pipeline's parallax fits no longer take `abs(u0)` afterwards and their priors
  allow -5 < u0 < 5 (with parallax, -u0 is a distinct solution); derived A_max/t_eff use |u0|.
  `lc_models` imports torch lazily (`_torch()`), only the hand-rolled solver needs it.

`mcmc_fit_binary.py` also takes `--dataset` (default `O-03-BLG235`), backed by a
`DATASETS` dict keyed by short name (raw OGLE filename + dataset-specific
`u0`/`tE` guesses for `run_ogle_only_diagnostic()` -- kept per-dataset so a
second entry can't silently reproduce session 1's u0-sign bug).

`plot_lightcurve.py`, `fit_lightcurve.py`, `plot_lightcurve_binary.py`, and
`joint_fit.py` no longer exist as separate files -- their logic was folded
into `mcmc_fit.py`/`mcmc_fit_binary.py` (gated by `--stage`) and
`preprocess_binary_data.py` respectively, to kill single-caller files and
give a fast/no-MCMC path without a second script to keep in sync.

`scratch/` holds every one-time/dev script, not just their output:
`fit_2l1s.py`, `mcmc_fit_2l1s.py`, `compare_2l1s_fits.py`,
`cross_check_mulensmodel.py`, `cross_check_mulensmodel_fit.py`,
`cross_check_mulensmodel_parallax.py`, `cross_check_mulensmodel_fs.py`,
`derive_binary_quintic.py`, `fit_2l1s_moa19008.py`, `cassan_caustic.py` (Cassan-parametrised 2L1S fit,
see "PSPL-vs-2L1S" below), `compare_pspl_2l1s.py` (PSPL-vs-2L1S BIC, same
section), `check_search.py` (session-22/23 self-check of search.py's guards, pool,
checkpointing, MCMC coordinates and caustic_crossing), `ld_test.py` (session 23: free
per-band limb darkening on O-05-BLG169's session-22 bests -- doesn't remove the MDM wave),
`probe_fs_grid.py` (session 23: finite source in the *whole* grid cell, screen included --
> 15x a point-source cell, rejected), `ld_test.py --scan` / `--free0` (session 24: shared LD scanned
at fixed 2L1S geometry; per-band LD polish started from 0), `mdm_systematics.py` (session 24:
MDM night-1 residuals vs airmass / reported error + Lomb-Scargle), `keck_mu_check.py` (O-05-BLG169
t* = rho tE per MCMC mode vs Keck's theta*/mu_geo), `drop_one_with_all.py` (session 26, was
noftn_with_ftn.py: a drop-one run's best fits scored/plotted against all instruments with the full
run's K; `--polish` refines it on all data, `--xlim` sets the anomaly window, `--t0-par` for pre-23
outputs; -> scratch/drop_one/), `stall_probe.py` / `vbbl_point_probe.py` (session 25: one grid cell
in-process with every chi2's theta logged before the call -- `plain` from the run's refined.npz --
/ one theta's BinaryMag2 calls timed point by point -- find a hang; logs in scratch/stall_probe/;
stall_probe's optional 6th argument overrides `search.T_STAR`, session 27),
`vbm_check.py` (session 26: the VBBL -> VBM gate; needs VBBinaryLensing, now uninstalled),
`inject.py` (session 27: injection-recovery -- `make` draws planets (`--log-s`/`--log-q` box, saved in truth.npz)
into a real run's best single lens on its timestamps and errors x max(1, K at 2L1S) (floor: session 28, O-05-BLG169's
MDM K 0.64), kept if noise-free Delta chi2 >= 50 vs an FSPL + parallax refit (`dchi2()`, session 28; was vs the
planet removed, which a refit absorbs ~94% of), + nulls, one TOML per `--grids` config in
scratch/injections/<short>/inj<NN>/; `tally` scores each `--stage=refine` run by `outcome()`: claimed = Delta BIC >
10; found / wrong fit (right planet = s or 1/s within `S_TOL` 0.15 dex, q `Q_TOL` 0.2, |u0| `U0_TOL` 0.2, alpha
`ALPHA_TOL` 20 deg vs -alpha when u0 flipped -- the (-u0, -alpha) mirror; `mismatch()` lists the failed checks) /
missed (truth detectable) / not claimed / null ok / false positive, colours in `OUTCOMES`; writes tally_<grid>.npz;
`--plot` adds per-run fit_lc.png + fit_lc_truth.png; `montage` tiles them per grid framed by outcome (wrong-fit tiles
name their failed checks); `base_event()` is shared with sensitivity.py; batches so far: O-03-BLG235-fineq (16 + 4
nulls, both grids) and O-05-BLG169-fineq (session 29: 8 + 2 nulls, `--log-s -0.3 0.3 --log-q -5.5 -3.5`, fine grid only)),
`sensitivity.py` (session 27: Delta chi2 sensitivity map -- noise-free 2L1S over (log s, log q) x 24 alphas
vs an FSPL + parallax refit (`inject.dchi2()`), median over alpha with contours -> scratch/sensitivity/<short>.{npz,png},
cells below SKIP = 10 (un-refit upper bounds) one floor colour; one panel per tally_<grid>.npz with every injection
marked by outcome (session 28); `slurm/sensitivity.sbatch` (~12 min on 24 CPUs for O-03-BLG235, est. 1.5-3 h for
O-05-BLG169); a `.npz` argument re-plots only; x axis log10 s with s-valued ticks, session 30),
`single_lens.py` (session 35, library + CLI: the blind single-lens search under the 1L2S/2L2S work, replacing
search.fit_fspl() + parallax_search() there -- search.py itself still uses fit_fspl, whose rho = 1e-4 starts miss large
sources; swapping it is a pending decision (it moves K, invalidating every grid.npz). `fit(event)` -> (plain, fspl, event at
t0_par, grid): starts on a (t_eff 1e-3..30 d) x (t_star 1e-3..1 d) grid at 0.2 dex, all four of (t0, t_eff, tE, t_star)
Nelder-Mead'd from each, no parallax, rho <= RHO_MAX (VBM's ESPL table reads past its end above rho 100: "Source too
large!"); distinct results within DCHI2 = 10 polished; the best per finite-source regime (u0 < rho, < 10 rho, point-like)
each through the unchanged search.parallax_search(); the best polished. grid["plains"] = those regime starts. Gate
(`--inject`, 14 = CASES u0/rho x t* + O-05-BLG169's own single lens twice) passed 14/14; known limit: O-05-BLG169's
tE-piE_N valley has two minima (783.5 at tE 96, 781.3 at tE 119) and parallax_search lands in either -- accepted),
`fit_1l2s.py` (session 34, search rebuilt in session 35: one lens, two *static* sources, no planet, as the alternative to the
2L1S. Magnification (A1 + qF A2) / (1 + qF); shared tE, piE, LD; own t0, t_eff, t_star per source (days); one log10 qF per
*band*, qF <= 1. Fit vector = MCMC coordinates, flat priors. Blind: `single_lens.fit()` -> FSPL, K, source-1 starts; a grid
of STARTS (`grid_starts`: source 1 from the best 2 regime starts, its t_star also at T_STAR1 = 0.01-0.3 d; source 2 at every
observed epoch within 2 tE, half its bump width apart, x T_EFF2 {0, 0.003-3 d} x T_STAR2 0.003-3 d at 0.5 dex); stage A
= 500-eval Nelder-Mead from each with all seven cell coordinates free (`grid_chi2`: no parallax, config LD, both sources'
fluxes profiled per instrument, so no qF); stage B = the distinct (`grid_distinct`, incl. swapped sources) within 30 of
the best polished (<= N_POLISH 48); the best N_REFINE 10 -> `to_theta()` (brighter = source 1, per-band qF from the
profiled fluxes) x 4 u0 signs x piE from 0 and from the FSPL's -> `refine()` = 1000-step emcee burn + `polish()`;
20000-step MCMC on modes within 10. grid.npz + grid_map.png per run (injections: <short>/inject/seedNN/). Scores FSPL /
1L2S / 2L1S at K at FSPL (headline) and K at 2L1S; |Delta BIC| <= 10 = degenerate, physical plausibility reported apart.
`--inject SEED [--null]`: synthetic event, PASS = within 1 of the truth's own refit (session 35); noise-free Delta chi2
50-1000. `best.npz` = every model's vector; `plot()` takes any models dict + `main` + an `inset` (default
`plot_source_plane()`: both disks at true size, tracks, lens; with lens= the caustics too); pre-35 outputs in
<short>/pre35/), `fit_2l2s.py` (session 34, PARKED in session 35 until the 1L2S grid is validated -- its source-2 scan
has the same flaw: source 1 frozen, point-source templates: fit_1l2s's vector + (log s, log q, alpha), both sources
through one lens; *not* blind -- started from the saved 2L1S modes + a source-2 scan and from the best 1L2S + a planet
scan; ~1 s per chi2; `plot_fit()` / `--replot` -> fit_lc.png with the caustic in the source-plane inset), `rotate_ecliptic.py` (session 31, run once: rotated every results/*/refined*.npz, fspl.npz and chain equatorial ->
ecliptic -- exact, piE and ds rotate together -- and moved the old MCMC/diagnose outputs into pi_E/; stamps
frame="ecliptic"; archived subdirs and scratch/injections stay equatorial), `notch_check.py` (session 30: sensitivity cells at log s 0, +-0.001..0.05 x log q -4.5/-4 on O-05-BLG169 -- the
map's s = 1 dip is smooth, ~resonant-window wide; log in scratch/sensitivity/notch_s30.log), `scratchpad.ipynb` (interactive exploration:
caustic explorer, finite-source sample-point plots, session 27's 2L1S explorer -- ipywidgets sliders over every
2L1S + parallax + LD + fs/fb parameter, data overlay from a config, peak zoom, residuals, chi2; `ipywidgets` is
in .venv but not requirements.txt -- not a pipeline step).
SLURM job scripts live in `slurm/` (session 16), not `scratch/`: one
`.sbatch` per job (`single_lens` (session 35), `1l2s`, `2l2s` (submitted by hand, session 34), `pspl_086`, `pspl_235`, `2l1s_fit`, `cassan`,
`cross_checks` and `compare` (both also `afterok` on `cassan`, whose chain
they read), and
`2l1s_mcmc [chi2|huber]` -- one file for all three likelihoods), and
`bash slurm/submit_all.sh` submits all of them to regenerate every output,
the 2L1S jobs chained `afterok` on `pspl_235` (`fit_2l1s.py` reads its
`fit_summary.dat` at import). Logs go to `slurm/output/` (stdout) and
`slurm/errors/` (stderr), both gitignored; every job sets
`PYTHONUNBUFFERED=1` (else `.out` fills in chunks) and silences torch's
CUDA-probe `UserWarning` via `PYTHONWARNINGS`. CPU
not GPU: the parallelism is per-walker OS processes, so many processes
sharing one GPU context would serialize. Jobs whose pools size themselves
from the core count export `PYTHON_CPU_COUNT=$SLURM_CPUS_PER_TASK`, since
Python otherwise sees the whole node. Not submitted: `fit_2l1s_moa19008.py`
(data not downloaded). None of the
`scratch/` scripts are covered by the pip line above --
`derive_binary_quintic.py` needs `sympy`, the four `cross_check_mulensmodel*.py`
need `MulensModel`. All are self-documented in their own docstrings and run
manually as `python3 scratch/<name>.py` from the project root (each has its
own `sys.path` line so that works despite living one directory down). If one
of these ever graduates into the pipeline, move both its code and its output
path out of `scratch/` at the same time.

`fit_2l1s_moa19008.py` fits a new event, MOA-2019-BLG-008 (see
dataset_names.txt's `M-19-BLG008`), using only its KMT I-band subset of
`data/MOA-2019-BLG-008L.dat` for now -- **currently produces garbage fits
(chi2/dof ~100-350) because that raw data's own `mag_err` column massively
underestimates the true photometric scatter (confirmed model-independently,
~16-49x); needs an error-bar rescaling step before its output means
anything.** See CHANGELOG.md.


### Login node vs compute nodes (hypatia)

The login node is shared; see rule 7. What's fine to run on it:
editing, git, reading logs/outputs, `squeue`/`sacct`, `python -m py_compile`,
installing a single package, `np.load`-ing a saved chain.

Everything else goes to a compute node, including things that don't look
heavy:
- **The first parallax-on 2L1S chi2/plot** runs a full `fit_joint_pspl()`
  Nelder-Mead (`fit_2l1s.plain_pspl()`, cached, gives `t0_par`). Importing
  `fit_2l1s.py` is safe since session 18, and parallax-free calls (`piE_N
  = piE_E = 0`, e.g. everything Cassan) never trigger it: `delta_s()`
  returns zeros, which is exact since `delta_s` only enters times `piE`.
- Any fit, MCMC, grid or multi-start, and anything using a
  `Pool`/`ProcessPoolExecutor`. Those default to all the node's cores.
- A finite-source chi2 costs ~0.8 s, so even "just a few" evaluations add up.
- The notebook kernel runs on the login node. Keep its cells to single chi2
  calls and plotting of saved results; no grids or pools.

How to run it:
- **Short (under ~15 min), watched live:**
  `srun --partition=debug --cpus-per-task=1 --mem=4G --time=00:15:00 .venv/bin/python scratch/<name>.py`.
  `--partition` is required; plain `srun` fails with "No partition specified". Partitions (session 30):
  debug (2 h, 24 CPUs/job) for sruns; large-short (2 days, no CPU cap, 1-CPU jobs common) for batch
  jobs; large-long (30 days) for anything that can pass 48 h. small-short / small-long / debug carry the
  `24core` QOS (24 CPUs per job). Pending jobs move with `scontrol update JobId=<ids> Partition=<p>`.
- **Anything longer, or parallel:** an `.sbatch` in `slurm/`, copied from
  `cassan.sbatch` (parallel) or `compare.sbatch` (serial). Parallel jobs
  must export `PYTHON_CPU_COUNT=$SLURM_CPUS_PER_TASK`. Submit from `slurm/`,
  then check progress with `squeue -u $USER` and `slurm/output/`.

There is no test suite or lint step; each script is run directly and its
correctness is judged by inspecting the plot/printed fit it produces.


## Two datasets, two different pipelines

This repo fits a Paczynski point-source point-lens (PSPL) model
(`lc_models.py`: `trajectory`, `magnification`, `flux`, `magnitude`, plus a
binary-lens (2L1S) extension, point- and finite-source -- see below) to two
real, published microlensing events, at different levels of complexity:

- **O-05-BLG086** (OGLE-2005-BLG-086): single instrument, single band.
  `mcmc_fit.py` is the whole pipeline, staged via `--stage=raw|quicklook|
  mcmc`; it's also imported as a module (see below) for `fit_pspl_mcmc()`.

- **O-03-BLG235** (OGLE-2003-BLG-235 / MOA-2003-BLG-53): the first
  microlensing planet detection, a real binary-lens/caustic-crossing event,
  observed by two instruments in incompatible units (OGLE: calibrated I
  magnitude; MOA: DIA-style flux *relative to a template*, not a total
  flux -- it's what makes plain "convert flux to magnitude" invalid here,
  since it can be negative and has no shared zero point with OGLE).

Only PSPL is implemented in the pipeline (2L1S lives in `scratch/`, see
below), so pipeline fits to O-03-BLG235 are a known-incomplete
sanity check, not a claim that the model is correct -- the caustic
anomaly is visible in the auto-zoomed panel as points sitting above the
smooth fitted curve (most obviously in the MOA data, which has the cadence
to resolve it; OGLE's sparser sampling mostly misses it).

## Annual parallax + robust (Student-t) likelihood for PSPL fits

The plain PSPL model doesn't fit real data well (checked on O-05-BLG086:
chi2/dof=2.14, standardized-residual std=1.46 against the pre-parallax
model -- errors running too tight, moderate excess kurtosis, and the
largest residuals cluster in specific time windows rather than scattering
randomly, consistent with unmodeled physics rather than bad photometry).
Two changes, planned across *every* PSPL-based fit (`mcmc_fit.py`, both
functions in `mcmc_fit_binary.py`, and `preprocess_binary_data.py`'s
`fit_joint_pspl()` calibration fit -- not the `scratch/` 2L1S code, a
separate track) -- **done for both O-05-BLG086 and O-03-BLG235**:

1. **Annual parallax** (Gould 2004 geocentric formalism): two new free
   parameters `piE_N`/`piE_E`, perturbing the trajectory via the target's
   sky position and Earth's orbital motion; N/E are **ecliptic** north/east since session 31
   (`lc_models.sky_basis()`, was equatorial -- 0.13 / 0.61 deg apart at O-03-BLG235 / O-05-BLG169,
   but enough to move O-05-BLG169's weak parallax-only FSPL, and with it K). `astropy` is a pipeline
   dependency for this (`get_body_barycentric_posvel`, analytic
   position+velocity, no finite-differencing). `t0_par` (the reference
   epoch the geocentric frame is anchored to) is fixed at each dataset's
   preliminary non-parallax best-fit `t0` (posterior median), per
   convention -- not a fitted parameter itself.
2. **Robust likelihood**: the Gaussian log-likelihood is replaced with a
   Student-t likelihood, with both `scale` and `dof` fit as free MCMC
   parameters (motivated by the residual diagnostic above -- a globally
   heavier-than-Gaussian error distribution, not a small population of
   discrete outliers, so a smooth down-weight beats Huber/sigma-clipping).

Both changes **replace the existing model outright** -- no flag/toggle;
the old Gaussian-PSPL behavior stays recoverable via git history only.

**Status (O-05-BLG086)**: both done and validated end to end.
`lc_models.trajectory()`/`flux()`/`magnitude()` take `piE_N`, `piE_E`,
`delta_sN`, `delta_sE` as plain arguments (the latter two precomputed once
by `sun_earth_projection(t, coords, t0_par)` -- never recomputed inside a
per-MCMC-step call, since it's a real astropy ephemeris query).
`plain_flux()`/`plain_magnitude()` (piE_N=piE_E=0) exist for the
`t0_par` bootstrap fit only. Sign/unit convention cross-checked against
MulensModel's own parallax model (`scratch/cross_check_mulensmodel_parallax.py`,
mirroring `cross_check_mulensmodel.py`'s pattern) to 6.8e-7 relative
agreement -- needed two sign fixes to get there (`sun_earth_projection()`'s
overall sign, and `trajectory()`'s `delta_beta` combination sign), found by
testing all 8 combinations of (heliocentric vs. bare-barycentric Earth
position) x (delta_s's own sign) x (delta_beta's combination sign) rather
than guessing. `mcmc_fit.fit_parallax_pspl_mcmc()` runs the real 9-param
(7 light-curve + `scale` + `dof`) MCMC; `mcmc_fit.get_t0_par()` bootstraps
`t0_par` (see "Shared plotting/MCMC helpers" below). Real O-05-BLG086
result: chi2/dof 2.14 -> 1.499, `piE_N`=0.27(+0.04/-0.04), `piE_E`=0.10(1),
`scale`=1.08(5), `dof`=9(+5/-3) -- a real, well-constrained parallax
detection, and `scale`/`dof` closer to Gaussian than the pre-parallax
diagnostic's own MLE (dof~6), consistent with parallax explaining away
real signal rather than the two changes competing for the same residuals.

**Status (O-03-BLG235)**: both done too, propagated to both
`mcmc_fit_binary.py` functions and `preprocess_binary_data.py`'s
`fit_joint_pspl()`. `t0_par` bootstrapping reuses the same
parallax-capable fit function with `delta_sN`/`delta_sE` fixed at zero
(rather than a separate plain-fit function) -- those arrays multiply
`piE_N`/`piE_E` in `trajectory()`'s `delta_tau`/`delta_beta`, so zeroing
them collapses the parallax terms to nothing regardless of `piE_N`/`piE_E`,
recovering the exact pre-parallax model as a special case. Used this way in
three places: `preprocess_binary_data.py`'s `__main__` (bootstrap call to
`fit_joint_pspl()` before the real one), `run_joint_fit()`'s preliminary
Nelder-Mead point estimate, and `plain_flux()`/`plain_magnitude()` in
`lc_models.py`. `run_ogle_only_diagnostic()` now just calls
`mcmc_fit.fit_parallax_pspl_mcmc()`/`get_t0_par()` directly rather than a
separate implementation -- it's the same single-instrument, magnitude-space
problem O-05-BLG086 already solves. `run_joint_fit()` needed genuinely new
code (magnitude-space `flux()`/`magnitude()` don't apply to
already-calibration-normalized magnification data), gaining `piE_N`/`piE_E`
and the Student-t `scale`/`dof` on top of its existing `(t0, u0, tE)`.
Real O-03-BLG235 result: joint fit chi2/dof 1.51, `dof`~5.7-6.3 in both new
fits (consistent with O-05-BLG086's own heavier-than-Gaussian finding) --
but the joint fit's Nelder-Mead point estimate and MCMC posterior median
disagree substantially on `piE_N`/`piE_E` (point ~0.05/-0.11 vs. posterior
median ~0.68/-0.39), plausible given PSPL is a known-incomplete model for
this real 2L1S event, but not a clean parallax detection the way
O-05-BLG086's is -- treat these parallax numbers with more caution.

Hit one robustness issue along the way, general to the fit not specific to
O-03-BLG235: `fit_parallax_pspl_mcmc()`'s `curve_fit` call can be marginal
enough (e.g. the deliberately-underdetermined OGLE-only diagnostic) to hit
scipy's default `maxfev=1600` cap (200*(N+1) for its 7 params) -- fixed by
passing `maxfev=10000` explicitly.

Target coordinates gathered so far: O-05-BLG086 RA 18h04m45.70s / Dec
-26d59m15.5s (OGLE-III EWS alert page, field BLG234.6 -- a Wikipedia-
sourced pair used briefly during development was off by ~3 degrees in
both RA and Dec and was caught before it reached any fit, still hardcoded
inline in `mcmc_fit.py`'s `__main__`); O-03-BLG235 RA 18h01m16.35s / Dec
-28d53m42.0s, via `preprocess_binary_data.COORDS = load_coords()` --
**not** hardcoded (session 10 replaced a hardcoded `SkyCoord`, which
itself had a real bug: RA `18h05m16.35s`, 4 arcmin of RA / ~1 degree on
sky off from what both raw files' own headers say). `load_coords()`
parses each raw file's own `\RA`/`\DEC` header line (same NASA Exoplanet
Archive format `load_raw()` already parses the data rows from) and raises
if OGLE's and MOA's disagree -- deliberately scoped to O-03-BLG235 only
for now (its two files both carry this header; O-05-BLG086's `.dat` file
has no header at all to pull from, and MOA-2019-BLG-008's raw file isn't
even downloaded yet), not a general per-dataset mechanism.
`mcmc_fit_binary.py` and `scratch/fit_2l1s.py`/`mcmc_fit_2l1s.py` all
import `COORDS` from there rather than redefining it -- every O-03-BLG235
parallax number computed before session 10's fix used the wrong RA.

## O-03-BLG235's calibrate-once-then-fit pipeline

Because OGLE and MOA can't be compared directly, there's a dedicated
reduction step:

1. **`preprocess_binary_data.py`'s `fit_joint_pspl()`** fits a single shared
   trajectory (t0, u0, tE, piE_N, piE_E) to both instruments at once, each
   with its own flux model: `OGLE flux = fs_ogle * A(t) + fb_ogle`,
   `MOA flux = fs_moa * (A(t) - 1)` (no `fb_moa`: MOA's differencing
   already cancels out any constant blend). This is the only place those
   per-instrument flux parameters exist. See "Annual parallax + robust
   likelihood" above for how `piE_N`/`piE_E` and `t0_par` fit in here.
2. The rest of `preprocess_binary_data.py` runs that fit once and uses the
   resulting (fs_ogle, fb_ogle, fs_moa) to invert both instruments onto a
   common, physically meaningful, dimensionless scale: magnification A(t)
   (`A = (F_ogle - fb_ogle) / fs_ogle` and `A = 1 + F_moa / fs_moa`). It
   writes `data/processed/O-03-BLG235_{OGLE,MOA}_magnification.dat`.
3. Everything downstream (`mcmc_fit_binary.py --stage=raw` and its
   `run_joint_fit()`) reads only those processed files and fits the plain
   3-parameter PSPL model against the combined dataset -- no
   per-instrument bookkeeping.


**This freezes the flux calibration at step 1's point estimate.** The
(t0, u0, tE) posterior from `run_joint_fit()` is therefore tighter than a
fully joint fit would give, because it doesn't propagate calibration
uncertainty. Fine for exploration; re-run `preprocess_binary_data.py`
whenever the raw data changes, and if a rigorous error budget is ever
needed, that requires one true joint MCMC over all 6 parameters instead.

`mcmc_fit_binary.py`'s other function, `run_ogle_only_diagnostic()`, is a
deliberately naive diagnostic: it fits PSPL to OGLE's data *alone* (no MOA,
no calibration step) to show that a single sparse instrument can look
deceptively well-fit even on a real binary-lens event. Its outputs are
suffixed `_ogle_only` specifically so they don't collide with
`run_joint_fit()`'s canonical outputs. `python3 mcmc_fit_binary.py` runs
both functions in sequence.

`run_ogle_only_diagnostic()` gets its actual parallax+Student-t PSPL+MCMC
fit from `mcmc_fit.fit_parallax_pspl_mcmc()`/`get_t0_par()` (shared with the
O-05-BLG086 pipeline) rather than duplicating it. **`u0_guess`/`tE_guess` are
required, dataset-specific
arguments to that function, not incidental defaults** -- `curve_fit` can
converge to the mirror-image (`u0 -> -u0`) solution from a bad starting
point, since the model only depends on `u0` squared. Silently reusing one
dataset's guess for another is a real, previously-hit bug (wrong sign,
artificially tight MCMC posterior), not just a style nit.

## O-03-BLG235's PSPL-vs-2L1S model comparison (in progress)

`lc_models.py` also implements a point-source binary-lens (2L1S) model:
`binary_trajectory`, `lens_position`, `binary_images`,
`binary_magnification`. As of session 10, `binary_trajectory(t, t0, u0,
tE, alpha, piE_N, piE_E, delta_sN, delta_sE)` takes the same annual-parallax
arguments `trajectory()` does (see "Annual parallax + robust likelihood"
above) -- perturbs `tau`/`beta` by `delta_tau`/`delta_beta` before the
`alpha` rotation, mirroring that function's own math exactly. No
default/flag: every caller must pass all four now. `scratch/fit_2l1s.py`
and `scratch/mcmc_fit_2l1s.py` were updated for this; `scratch/compare_2l1s_fits.py`
(a frozen snapshot of pre-parallax, point-source candidates) passes
`piE_N=piE_E=0` instead, which collapses the parallax terms exactly rather
than backfilling parallax params those results were never fit with.
Image positions come from a degree-5 polynomial
whose coefficients were derived symbolically with `sympy`
(`scratch/derive_binary_quintic.py`, a one-time dev script -- not a project
dependency) rather than hand-transcribed from a paper, then hardcoded as
plain numpy. Validated three ways internally (`q->0` recovers PSPL, image
count is always 3 or 5, magnification stays finite/positive off-caustic)
and cross-checked against MulensModel as an independent oracle
(`scratch/cross_check_mulensmodel.py`, also one-time -- needs a separate
`pip install MulensModel`) to ~1e-9 agreement.

`scratch/fit_2l1s.py` fits `(t0, u0, tE, alpha, s, q)` directly against raw
OGLE+MOA flux, not the `data/processed/O-03-BLG235_*_magnification.dat`
files `run_joint_fit()` uses -- `chi2()`/`profile_flux()`/`_profile_fs_moa()`
re-solve each instrument's flux calibration (`fs_ogle`/`fb_ogle`/`fs_moa`)
analytically (closed-form weighted least squares) for every trial
trajectory, since that frozen one-time PSPL-based calibration was shown to
be measurably biased for a real caustic-crossing trajectory (chi2 31,982
vs. 1,953 at Bond et al.'s own published parameters -- see CHANGELOG
session 5/6). This supersedes session 2's planned "confirmatory flux-space
re-fit" step; it's now baked into every trial instead of a one-time check.
`chi2(theta, use_ogle=False)` / `run_fit_moa_only()` /
`mcmc_fit_2l1s.run_mcmc_moa_only()` fit MOA alone (only `fs_moa` profiled,
no cross-instrument calibration at all) as an independent,
calibration-ambiguity-free control on the joint fit. Multi-starts over
`(s, q, alpha)` (seeded from the PSPL joint fit's `t0`/`u0`/`tE`) across
close/resonant/wide topologies, parallelized across seeds with
`ProcessPoolExecutor` using the spawn context -- forking after the parent
process has touched `torch` (which spins up its own thread pool) can
deadlock a second pool; hit for real running `run_fit()` then
`run_fit_moa_only()` back to back. Runnable standalone via
`python3 scratch/fit_2l1s.py` (runs joint then MOA-only in sequence).
`scratch/mcmc_fit_2l1s.py`'s `run_mcmc()` persists its chain
(`samples`/`log_probs`) to `scratch/{name}_2l1s_mcmc_chain[_moa_only].npz`.

**Status**: the calibration bug is fixed and independently validated, but
the search itself is now the open problem. Under the fixed calibration,
multi-start and most MCMC runs converge to non-physical "near-miss cusp"
solutions (no 3->5 image-count transition along the trajectory) that score
*numerically better* than Bond et al.'s own published chi2 -- only
catchable via the existing image-count check, not from chi2 alone. Exactly
one result so far is a confirmed genuine caustic crossing: a joint MCMC run
refined with a tight Nelder-Mead fit of its best sample, chi2=1825.35,
`alpha`~209 deg (vs. Bond's 223.8 deg) -- the current best validated 2L1S
solution, but session 2's BIC-vs-PSPL verdict is still blocked until this
search problem is resolved. `scratch/compare_2l1s_fits.py` overlays every
candidate found so far (both search modes x both instrument scopes, plus
Bond's reference) on one figure for comparison.

**Session 10**: extended annual parallax + Student-t (see "Annual parallax
+ robust likelihood" above) into this track, crossing the boundary that
section previously drew ("not the `scratch/` 2L1S code, a separate
track"). `chi2()`/`residuals()` in `fit_2l1s.py` (the latter extracted
from the former, returns the raw per-point standardized-residual array
that both `chi2()`'s `np.sum(residuals(...)**2)` and
`mcmc_fit_2l1s.py`'s Student-t log-likelihood now share) both take the
8-param `(t0, u0, tE, alpha, piE_N, piE_E, s, q)` theta.
`mcmc_fit_2l1s.py`'s real MCMC (`run_mcmc()`) adds `scale`/`dof` on top
(10 params total), log-likelihood `student_t.logpdf(residuals(...)/scale,
df=dof).sum() - residuals(...).size * np.log(scale)` -- mirrors
`mcmc_fit.fit_parallax_pspl_mcmc()`'s pattern exactly (Gaussian chi2 for
the point-estimate/multi-start stage only, Student-t for the real MCMC
posterior). Also added `run_mcmc_chi2()`/`log_probability_chi2()` (plain
`-0.5*chi2`, no `scale`/`dof`) as a deliberate side-by-side diagnostic,
not part of the regular `__main__` run -- see "Learned" below.

This session's implementation needed real debugging, not just wiring:
`residuals()` originally returned a bare tuple for the joint branch
(crashed on first use), a pre-squared scalar for the MOA-only branch
(silently squared chi2 again), and unpacked its own theta in a different
param order than every other call site (`seeds`, `plot_fit`, `LABELS`)
used -- silently swapping `s`/`q` with `piE_N`/`piE_E` at the physics
level. `log_probability()` also briefly kept the old Gaussian `-0.5*`
scaling factor after switching to Student-t (double-penalizing the
posterior) and was missing the `-log(scale)` Jacobian term. All caught by
running the code, not by inspection -- see CHANGELOG session 10.

`fit_2l1s.py`'s `plot_fit()` was also reshaped: full multi-year baseline
panel replaced with an "event season" window (HJD 2700-3000, matching
`compare_2l1s_fits.py`'s own convention), the caustic-geometry panel is
now a square inset (`mpl_toolkits.axes_grid1.inset_locator.inset_axes`,
physical inches, not axes-fraction -- fraction-based `Axes.inset_axes()`
doesn't give a square box against a non-square parent) inside the zoomed
panel instead of its own subplot. That box wasn't actually rendering
square until session 11: `set_aspect("equal")`'s default
`adjustable="box"` reshapes the box itself to match the caustic/trajectory
data's own aspect ratio, silently undoing the square request -- fixed by
`set_aspect("equal", adjustable="datalim")`, which keeps the box square
and pads the data limits instead. A raw-residual panel sits beneath
the zoomed panel (same per-instrument-real-error-bar convention as
`zoom_utils.plot_fit_panels()`, hand-rolled here rather than calling that
shared helper since it has no MOA-only mode). `plot_fit()` gained a `tag`
kwarg so a second fit to the same `use_ogle` mode (e.g. the chi2 diagnostic
above) doesn't overwrite the first's plot.

**Naming gap fixed in session 11**: `plot_fit()`'s `tag` kwarg has no
default any more (keyword-only, required) -- pre-session-11, `fit_2l1s.py`'s
`run_fit()` and `mcmc_fit_2l1s.py`'s `run_mcmc()` both called
`plot_fit(..., tag="")`, so whichever ran most recently silently overwrote
the other's output. Every 2L1S call site now passes its own
method-identifying tag: `run_fit()` -> `"_nelder_mead"`, `run_mcmc()` ->
`"_mcmc_studentt"`, `run_mcmc_chi2()` -> `"_chi2"` (already distinct
pre-session-11, left as is), `run_mcmc_huber()` -> `"_huber"` (see below).

**Session 11**: `fit_2l1s.py` gained a `TwoL1SParams` `NamedTuple` (the 8
physical params, one canonical order) that `seeds`, `residuals()`,
`_fit_one_seed()`, `run_fit()`, and `plot_fit()` all unpack through now,
instead of each re-deriving the order by hand -- directly closes the class
of bug session 10 hit (`residuals()` silently swapping `s`/`q` with
`piE_N`/`piE_E` by unpacking in a different order than everyone else).
`mcmc_fit_2l1s.py`'s `LABELS`/`LABELS_CHI2`/`LABELS_HUBER` are now derived
from `TwoL1SParams._fields` rather than three hand-typed lists that could
drift apart. `residuals()` also now always returns an ndarray (`np.inf`-filled
on an unphysical/degenerate trial) instead of sometimes a bare scalar, so
callers dropped their `np.isscalar(resids) or ...` guard down to just the
finite check. The three near-identical likelihoods' bound-checks and
walker-seeding were deduplicated into `_physical_log_prior()` and
`_sample_physical_prior()` -- `log_prior`/`log_prior_chi2`/`log_prior_huber`
and `sample_prior`/`sample_prior_chi2`/`sample_prior_huber` are now each
just that shared piece plus their own extra params (`scale`+`dof` /
nothing / `scale`).

Also added a third likelihood option alongside chi2/Student-t: Huber loss
(`huber()`, `log_prior_huber()`, `log_probability_huber()`,
`sample_prior_huber()`, `run_mcmc_huber()`) -- quadratic near zero, linear
past a fixed `DELTA=1.345` (the conventional value, not fit, specifically
so it needs no normalizing-constant correction of its own; `scale` stays
free with the same `-log(scale)` Jacobian term `log_probability()` already
has).

All six joint/MOA-only x chi2/Student-t/Huber combinations have now been
run for real, post-refactor (see CHANGELOG session 11 for every printed
parameter set) -- but **all three statistics fail to fit the obvious
caustic spike**: none actually captures it, they just differ in how much
they tolerate or chase it as an apparent outlier. More fundamentally, the
six runs' fitted parameters disagree with each other far more than a
likelihood-shape difference should cause (joint `alpha` alone ranges 6.60
rad -> 2.96 rad -> 1.34 rad across Nelder-Mead / Student-t / chi2 MCMC,
`s`/`q` moving comparably) -- consistent with the "near-miss cusp"
search-landscape problem above still being the dominant issue, not yet a
question of which loss function is best. `MCMC_RANGE`-style priors
(`S_RANGE`, `LOG_Q_RANGE` in `mcmc_fit_2l1s.py`) and `fit_2l1s.py`'s
Nelder-Mead seed grid were both widened this session to reach more
extreme topologies -- the grid specifically as a single-stage, wider-spaced
96-seed version (`s_list`/`q_list`/`alpha_list`, see the file) after an
initial 384-seed attempt proved ~3x too slow on this machine's 6 physical
cores (`ProcessPoolExecutor` defaults to `os.cpu_count()` workers, so seed
count directly divides into wall-clock time). Two loose ends flagged, not
yet investigated: MOA-only Nelder-Mead's `piE_N` landed exactly on
`PIE_RANGE`'s `2.0` boundary (a prior-boundary pin, not a converged
interior value), and Huber MOA-only's MCMC run took 24:33 at only 43% CPU
(vs. 2-10 min at 400-500% for every other run this session) -- looks like
a resource-contention artifact, not genuinely more computation.

**Cassan (2008) caustic-crossing parametrisation (sessions 12-14)** -- the
answer to the near-miss-cusp search problem above. `lc_models.py`:
`caustic_curve(s, q)` returns a *list* of closed caustics (1 resonant, 2
wide, 3 close) in `binary_trajectory()`'s frame, stitched from per-`phi`
root branches via `linear_sum_assignment`, raising `ValueError` if the
pieces don't join. `equidistant_caustic()` resamples one closed caustic evenly in arc
length; `cassan_caustic(s, q, idx=0)` orders it (rightmost point,
counter-clockwise) so `sigma` in [0, 1) is Cassan's curvilinear abscissa;
`caustic_point()`, `cassan_to_standard()` / `standard_to_cassan()` map
`(sigma_in, sigma_out, t_in, t_out)` <-> `(t0, u0, tE, alpha)` for a
straight, parallax-free trajectory. `scratch/cassan_caustic.py` fits
`CassanParams` `(sigma_in, sigma_out, t_in, t_out, s, q, rho)` -- every
trial crosses the caustic by construction. `fit(s, q, rho, t_in,
t_out_list)`: point-source (`GRID_RHO=1e-6`) grid over
`(sigma_in, sigma_out, t_out)` + Nelder-Mead at fixed `(s, q)`, then a
final Nelder-Mead with `s`, `q`, `rho` freed and finite source on;
`run_mcmc()` explores around that best fit (Gaussian chi2, resonant-only
prior). Known limits: parallax-free; caustic chosen by list index.

**Finite source (session 14)**: `lc_models.binary_magnification_fs(zeta, s,
q, rho, n=4000, gate=5)`. `rho` is the source angular *radius* in
Einstein radii (Bond et al.'s theta_*/theta_E convention). Uniform disk,
no limb darkening: plain mean of `binary_magnification()` over `n` points
on a Fibonacci/sunflower spiral (`r_i = rho*sqrt((i+0.5)/n)`, `theta_i = i
* golden angle`, equal area per point) -- chosen over equal-area rings,
which crowd inner rings and leave a central hole. Only points within
`gate*rho` of any caustic point get the disk average; the rest are plain
point-source (~70x faster than ungated, 1.4 s vs 97 s on 1800 points).
Validated against MulensModel's VBBL (`scratch/cross_check_mulensmodel_fs.py`,
same pattern as the other cross-checks): ~1e-6 away from the caustic,
0.3-1.6% at n=4000 when the disk straddles a fold (convergence is only
~1/sqrt(n) there -- the point-source magnification jumps and diverges
across the caustic line, a property of any fixed source-plane quadrature,
not a bug). `gate=5` because inside a fold the finite-source correction
decays slowly (~0.3% at 4 rho, ~0.05% at 8 rho). `TwoL1SParams` now has 9
fields (`rho` last, no default); `fit_2l1s.residuals()`/`plot_fit()` use
`binary_magnification_fs` everywhere and reject `rho <= 0`.
`mcmc_fit_2l1s.py` slices theta by `N_PHYS = len(TwoL1SParams._fields)`
rather than hardcoded indices, and bounds/draws `rho` in `LOG_RHO_RANGE`
(1e-5..1e-2 since session 16, log-uniform; `cassan_caustic.py` imports the
same constant). A finite-source chi2 costs ~0.8 s (vs.
~0.06 s point-source), which is why `cassan_caustic.fit()` grids at
`GRID_RHO`.

**Status (session 14)**: the Cassan + finite-source fit from Bond's
`(s, q)` recovers Bond et al. 2004's published best fit -- chi2=1650.06,
`s`=1.122, `q`=0.00390, `rho`=0.00097, `alpha`=224.4 deg, `tE`=65.1 d
(Bond: 1.120, 0.0039, 0.00096, 223.8 deg, 61.5 d). The earlier point-source
Cassan fit (chi2=1766) had instead landed near Bond's *"early caustic"*
alternative. The fit from session 11's Student-t `(s, q)` stays in a wrong
basin (chi2=3305).

**Status (session 16)**: the finite-source Cassan MCMC has run (SLURM,
original error bars): best sample chi2=1643.22 (below the Nelder-Mead
1650.06), `rho`=0.00097(+11/-12) -- Bond's 0.00096(11) almost exactly --
`s`=1.1197(5), but `q`=0.0058(+18/-22), broad enough to span both Bond's best
(0.0039) and early-caustic (0.0070) solutions; `t_in` is loose (+1.4/-0.9 d),
`t_out` tight (+/-0.006 d). Rerun on the rescaled errors (below, job
4872304, full 3000 steps, no autocorrelation check yet): best sample chi2=1521.45, `q`=0.0069(+12/-20)
-- median now at Bond's early-caustic value -- `rho`=0.00098(+12/-11),
`s`=1.1196(55) (10x wider than the first run's, unexplained). Rerun with the autocorrelation check (session 19, job 4912132, unflattened
`chain` now saved in the `.npz`): tau ~110-230 steps, so 3000 steps is only
~13 tau -- **not converged**; the `q` posterior isn't quotable.

**PSPL vs 2L1S BIC (session 17)**: `scratch/compare_pspl_2l1s.py` scores both
models on the identical footing -- raw flux, rescaled errors, profiled flux
calibration, no parallax. `fit_2l1s.flux_residuals(A_ogle, A_moa)` (split out
of `residuals()`) is the shared, model-agnostic half: any model's
magnifications in, standardized residuals out. `run_pspl()` Nelder-Meads
`(t0, u0, tE)` from `fit_2l1s.plain_pspl()`'s fit (the cached
`fit_joint_pspl` result, which also returns its chi2 function); `run_2l1s()` polishes the
Cassan chain's best sample with `chi2_cassan`, initial simplex from the
chain's per-parameter std (scipy's default 5%-of-value step would be ~140 d
on `t_in`/`t_out`). k = 6 (PSPL) / 10 (2L1S), flux params counted.
`slurm/compare.sbatch` runs it (1 CPU, serial).
Result: **Delta BIC = 571.6 in favour of 2L1S** (N=1535, chi2 2121.61 vs
1520.70); the polish lands on Bond's best `q`=0.00386, not the chain median's
early-caustic 0.0069. `plot_comparison()` writes
`scratch/2l1s/compare/O-03-BLG235_pspl_vs_2l1s.png`: data in A via the 2L1S
fs/fb, PSPL's predicted flux re-expressed on that scale (one curve per
instrument), one residual row per model.

**Error-bar rescaling (session 16)**: `fit_2l1s.py` multiplies the raw errors
by per-instrument constants at load time, `K_OGLE`=1.189 (applied to
`ogle_mag_err`, before `mag_to_flux`) and `K_MOA`=1.001, so every chi2/MCMC/
Cassan caller picks them up. Derived once in `scratch/scratchpad.ipynb` with
`fit_2l1s.error_rescaling(raw_resid, err, e_min, n_params)` (k^2 = sum r^2 /
(sigma^2 + e_min^2) / (N - n_params), all in one unit system: magnitudes for
OGLE, flux for MOA) at the Cassan finite-source best fit. No error floor:
OGLE's cumulative chi2 sorted by brightness showed the bright end already
*under*-contributing, and `e_min` up to 0.01 mag changed nothing. To
re-derive, zero the constants first -- the notebook imports `fit_2l1s`, so
measuring on already-rescaled errors gives k~1.


## Output layout

- `results/<short>/` holds every pipeline output for one event (gitignored):
  `search.py`'s at the top level (its MCMC/diagnose outputs in `omega_E/` / `pi_E/`, session 31), the old PSPL pipeline's (`mcmc_fit.py`,
  `mcmc_fit_binary.py`) under `results/<short>/pspl/` (`raw_lc`, `fit_lc`,
  `hist`, `corner`, `_ogle_only` suffix for the OGLE-only diagnostic) --
  session 21 merged the old top-level `raw_lc/`, `fit_lc/`, `hist_plots/`,
  `corner_plots/` dirs into it.
- `scratch/` holds both the code and the output of every one-time/
  diagnostic/not-yet-graduated script (currently: fit_2l1s.py,
  mcmc_fit_2l1s.py, compare_2l1s_fits.py, cross_check_mulensmodel.py,
  cross_check_mulensmodel_fit.py, cross_check_mulensmodel_parallax.py,
  cross_check_mulensmodel_fs.py, derive_binary_quintic.py, fit_2l1s_moa19008.py, cassan_caustic.py,
  compare_pspl_2l1s.py, check_search.py, ld_test.py, probe_fs_grid.py, mdm_systematics.py, keck_mu_check.py,
  drop_one_with_all.py, stall_probe.py, vbbl_point_probe.py, vbm_check.py, inject.py, sensitivity.py, notch_check.py,
  rotate_ecliptic.py, single_lens.py, fit_1l2s.py, fit_2l2s.py,
  scratchpad.ipynb;
  2L1S outputs under `scratch/2l1s/<method>/`, injections under `scratch/injections/`, maps under `scratch/sensitivity/`,
  binary-source fits under `scratch/1l2s/<short>/` and `scratch/2l2s/<short>/`, single-lens maps under `scratch/single_lens/<short>/`). If a script
  isn't part of the documented pipeline, both it and its plots go in
  scratch/, never in results/ -- when a script graduates into
  the pipeline, move both its code and its output path out at the same
  time.

## Shared plotting/MCMC helpers -- do not re-copy these

- `zoom_utils.plot_fit_panels(ogle, moa, model_fn, fit_label, out_path)`:
  the two-panel (full baseline + auto-zoomed peak) OGLE+MOA data+fit overlay,
  each paired with a RAW (non-standardized) residual scatter panel --
  `obs - model` in physical magnification units, one series per instrument,
  each point keeping its own instrument's real error bar -- and a rotated
  residual histogram sharing that panel's y-axis. Every magnification-space
  fit script should call this rather than hand-rolling the panel loop again
  -- it's already been duplicated and de-duplicated once. Deliberately NOT
  built on `plot_residual_panel()`/`plot_residual_hist()` below: an earlier
  version of this session's work tried reusing those (standardized
  residuals, every point's error bar hardcoded to 1 by construction), which
  silently hid OGLE's real ~4x-better photometric precision behind MOA's
  when both instruments shared one panel -- caught by the user, not by
  inspection. Raw residuals with real per-point error bars make that
  precision difference visible directly, at the cost of the panel no longer
  being on a directly-comparable (dimensionless sigma) scale across
  instruments. See CHANGELOG.
- `zoom_utils.plot_residual_panel(ax, series, invert=True)` /
  `plot_residual_hist(ax, series)`: standardized-residual (`(obs-model)/err`)
  scatter + histogram helpers, used only by `mcmc_fit.plot_fit_lc()`
  (single-instrument, so there's no cross-instrument error-bar comparison to
  mislead) -- NOT used by `plot_fit_panels()` above, see its note for why.
  `series` is a list of `(x, residuals[, color])` tuples. `invert=True` (the
  default) matches a magnitude panel above it (brighter/lower-mag plots
  upward). Call these, don't copy them -- they used to be private to
  `mcmc_fit.py` (`_plot_residual_panel`/`_plot_residual_hist`) before being
  promoted here as public functions.
- `zoom_utils.save_fig(fig, path, **kwargs)` (session 26): `fig.savefig` plus a grey "generated
  <date time>" stamp in the bottom-right corner. Every plot in the repo saves through it -- never
  call `fig.savefig` directly.
- `mcmc_fit.save_corner(samples, labels, truths, out_path)`: the
  corner-plot save. Same rule -- call it, don't copy its 4 lines.
- `mcmc_fit.plot_fit_lc(...)`: full baseline + auto-zoomed peak with
  residual panels (see above) -- O-05-BLG086's fit-overlay plot, and reused
  as-is (not copied) by O-03-BLG235's OGLE-only diagnostic, since it's the
  same single-instrument magnitude-space shape.
- `mcmc_fit.FitResult`: a `NamedTuple` (`best_fit`, `samples`, `labels`)
  with a `.column(name)` method, returned by `fit_pspl_mcmc()` and
  `fit_parallax_pspl_mcmc()` instead of a bare `(best_fit, samples)` tuple.
  Bundles samples with their own column labels so a caller can't pair a
  samples array with the wrong labels constant (a real bug this session --
  see CHANGELOG). Always pull a column via `.column(name)`, never
  `samples[:, i]` by hand.
- `mcmc_fit.get_t0_par(time, mag, mag_err, cache_path, u0_guess, tE_guess)`:
  the parallax fits' `t0_par` bootstrap (see above) -- reads `cache_path`
  if present, else runs the plain PSPL fit and writes it, always returning
  the posterior median. Self-contained; a caller never touches the cache
  file format. `u0_guess`/`tE_guess` have no default (see `u0_guess`/
  `tE_guess` note below) -- always pass the dataset's own values.
- Before adding a new fit/plot script, check whether its plot shape already
  matches one of these helpers. If it's a genuine structural difference
  (like scratch/fit_2l1s.py's extra caustic-geometry panel), it's fine to stay
  custom -- don't force an abstraction over a real difference.


## Conventions shared across both datasets

- **Time** is `HJD - 2450000` everywhere. Raw files that already use it
  (O-05-BLG086) are loaded as-is; files in full JD/HJD (O-03-BLG235's OGLE
  and MOA tables) get `- 2450000.0` inlined right after loading.
- **NASA Exoplanet Archive table format** (O-03-BLG235's raw files): metadata
  lines start with `\` or `|` before the data rows. Load with
  `np.loadtxt(path, comments=("\\", "|"), unpack=True)` -- no custom parser
  needed.
- **Dataset short names** (used in output filenames) follow
  `dataset_names.txt` -- always add new mappings there rather than
  inventing filename abbreviations inline.
- **`zoom_utils.find_zoom_window`** auto-detects the time window around a
  light curve's peak (`event.event_span()`, thresholding excess above the median baseline, padded) so
  plots can zoom in without a hardcoded per-dataset window. Fits always run
  on the full dataset; only the plotted view is zoomed.
- Raw data under `data/` (and `data/processed/`) is never edited by hand --
  everything derived is regenerated by re-running the relevant script.
