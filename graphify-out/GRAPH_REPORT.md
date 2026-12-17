# Graph Report - microlensing  (2026-12-17)

## Corpus Check
- 40 files · ~93,735 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 864 nodes · 2241 edges · 54 communities (49 shown, 5 thin omitted)
- Extraction: 93% EXTRACTED · 7% INFERRED · 0% AMBIGUOUS · INFERRED: 158 edges (avg confidence: 0.85)
- Token cost: 469,935 input · 0 output

## Community Hubs (Navigation)
- Binary-source models & flux profiling
- Parallax frame & astropy
- Single-lens search (layer 1)
- Session history & methodology
- PSPL parallax + robust likelihood
- Plotting conventions & instruments
- Raw light-curve plots
- 2L1S scratch fit & error rescaling
- 2L1S likelihood variants
- Event config & injections
- Config pipeline overview
- 1L2S grid search (layer 2)
- search.py guards & deps
- FSPL & Nelder-Mead core
- Engineering lessons
- MCMC parametrisation
- Parallax cross-checks
- Cassan MCMC fit
- Handoff notes
- O-03-BLG235 calibration pipeline
- search.py diagnostics
- Shared PSPL/MCMC helpers
- Planet sensitivity maps
- Alternative models & degeneracy
- Crossing vs near miss
- 1L2S plotting
- Literature & events
- MulensModel fit cross-check
- Blind-search decisions
- Grid timing & timeouts
- Degeneracy catalogue & BIC
- Error scaling & distinct modes
- Binary-lens magnification
- Search validation lessons
- O-03-BLG235 1L2S results
- O-05-BLG169 degeneracies
- Cassan + GA literature
- Corner & chain helpers
- Caustic geometry
- Parallax conventions & 2L2S
- Event fixtures
- Verdicts & null tests
- Residual-structure checks
- Refinement optimisers
- Fibonacci finite source
- Cassan grid cell
- Gaussian chi2 likelihood
- variants2 script
- Binary quintic derivation
- variants script
- submit_all script
- Path type
- torch
- Community 53

## God Nodes (most connected - your core abstractions)
1. `save_fig()` - 35 edges
2. `Event` - 33 edges
3. `diagnose()` - 30 edges
4. `fspl_A()` - 28 edges
5. `binary_trajectory()` - 27 edges
6. `plot_fit()` - 27 edges
7. `binary_A()` - 25 edges
8. `Handoff: microlensing playground to a proper package` - 25 edges
9. `FSPL` - 24 edges
10. `chi2_fspl()` - 24 edges

## Surprising Connections (you probably didn't know these)
- `TwoL1SParams` --semantically_similar_to--> `Bundle samples with their labels (FitResult design lesson)`  [INFERRED] [semantically similar]
  scratch/fit_2l1s.py → CHANGELOG.md
- `fit_joint_pspl()` --conceptually_related_to--> `Frozen PSPL flux calibration bias (chi2 31982 vs 1953 at Bond)`  [EXTRACTED]
  preprocess_binary_data.py → CHANGELOG.md
- `load_coords()` --implements--> `O-03-BLG235 RA coordinate bug (18h05m vs 18h01m)`  [EXTRACTED]
  preprocess_binary_data.py → CHANGELOG.md
- `flux_residuals()` --semantically_similar_to--> `flux_residuals()`  [INFERRED] [semantically similar]
  scratch/fit_2l1s.py → event.py
- `binary_magnification_vbm()` --implements--> `VBBinaryLensing 3.7 -> VBMicrolensing 5.6.1 migration`  [EXTRACTED]
  lc_models.py → CHANGELOG.md

## Import Cycles
- None detected.

## Hyperedges (group relationships)
- **Config-driven search.py stages (parallax null, (s,q) grid, refinement, MCMC modes, diagnose)** — search_parallax_search, search_run_grid, search_grid_cell, search_refine, search_distinct_modes, search_diagnose [INFERRED 0.85]
- **Injection-recovery validation loop judging search knobs** — scratch_inject, scratch_sensitivity, changelog_injection_outcome_rule, changelog_blind_search_principle, changelog_refinement_optimiser_comparison [EXTRACTED 1.00]
- **Bottom-up search redesign layers with injection gates** — changelog_search_redesign_bottom_up, scratch_single_lens, scratch_fit_1l2s, changelog_large_source_fspl_miss, changelog_te_pie_valley_degeneracy [EXTRACTED 1.00]
- **search.py blind 2L1S search flow** — search_fit_fspl, search_parallax_search, search_run_grid, search_refine, search_run_mcmc, search_diagnose [EXTRACTED 1.00]
- **Injection-recovery and sensitivity flow** — scratch_inject, scratch_inject_dchi2, scratch_inject_outcome, scratch_sensitivity, search [EXTRACTED 1.00]
- **Parallax + Student-t across every PSPL fit** — mcmc_fit_fit_parallax_pspl_mcmc, mcmc_fit_binary_run_joint_fit, mcmc_fit_binary_run_ogle_only_diagnostic, preprocess_binary_data_fit_joint_pspl, claude_annual_parallax, claude_student_t_likelihood [EXTRACTED 1.00]
- **O-05-BLG169 binary-source vs planet: 1L2S, 2L1S and 2L2S degenerate under K at 2L1S** — scratch_1l2s_o_05_blg169_fineq_pre35_summary_verdict, scratch_1l2s_o_05_blg169_fineq_pre35_preburn_summary_verdict, scratch_1l2s_o_05_blg169_fineq_pre35_no_overlap_summary_verdict, scratch_2l2s_o_05_blg169_fineq_summary_verdict [INFERRED 0.85]
- **Recurring microlensing degeneracies** — handoff_degeneracies, handoff_u0_sign_mirror, handoff_crossing_vs_near_miss, handoff_blending_model_dependence [EXTRACTED 1.00]
- **Defences against C++ hangs and lost long-running work** — handoff_likelihood_guards, handoff_pebble_process_pool, handoff_cache_keying, handoff_checkpointing, handoff_code_snapshot_per_job [EXTRACTED 1.00]

## Communities (54 total, 5 thin omitted)

### Community 0 - "Binary-source models & flux profiling"
Cohesion: 0.06
Nodes (55): 2L2S model (planet + second source, parked), concurrent_futures, flux_residuals(), Any model's magnification per instrument (same order as event.instruments) ->…, Event with the free bands' LD set to `ld` (one per event.ld_prior entry); ()…, with_ld(), binary_magnification_vbm(), Finite-source 2L1S A(zeta) via VBM's BinaryMag2 -- `zeta` in… (+47 more)

### Community 1 - "Parallax frame & astropy"
Cohesion: 0.08
Nodes (33): astropy_coordinates, astropy_time, astropy_timeseries, astropy_units, Ecliptic N/E parallax frame, Ecliptic N/E parallax frame (session 31), concurrent_futures_process, One event's config + data, and the model-agnostic half of every chi2. Library… (+25 more)

### Community 2 - "Single-lens search (layer 1)"
Cohesion: 0.12
Nodes (37): Blind FSPL misses large-source single lenses (rho start 1e-4), Bottom-up search redesign (layer 1 single lens, layer 2 1L2S), dchi2(), flux(), Noise-free Delta chi2 of the 2L1S `th` on base_event()'s footing: (vs the…, cell(), cell_chi2(), cell_model() (+29 more)

### Community 3 - "Session history & methodology"
Cohesion: 0.06
Nodes (36): CHANGELOG.md (dated session log), 1L2S binary-source alternative to the planet, 2L2S model (planet + second source), Bennett et al. 2015 (HST follow-up of O-05-BLG169), Blend-tE degeneracy, Config-driven pipeline (TOML per event, blind FSPL + (s,q) grid + MCMC), Dominik 2009 (parallax as scalar, proper motion as vector), Dominik omega_E MCMC parametrisation (default --param) (+28 more)

### Community 4 - "PSPL parallax + robust likelihood"
Cohesion: 0.10
Nodes (35): Annual parallax (piE_N, piE_E; t0_par convention), O-03-BLG235 RA coordinate bug (18h05m vs 18h01m), Gould 2004 (geocentric parallax formalism), Huber loss likelihood (DELTA=1.345, parked), Student-t robust likelihood (scale, dof free), corner, flux(), magnitude() (+27 more)

### Community 5 - "Plotting conventions & instruments"
Cohesion: 0.07
Nodes (36): Bennett et al. 2015, Gould et al. 2006, Planet-removed residual convention, Reference-instrument magnitude alignment in plot_fit, Instrument, load_instrument(), profile_flux(), NamedTuple (+28 more)

### Community 6 - "Raw light-curve plots"
Cohesion: 0.11
Nodes (24): matplotlib_pyplot, plot_raw(), Combined OGLE+MOA calibrated magnification, no fit overlay -- the --stage=raw…, plot_raw(), Raw light curve, no fit overlay -- the --stage=raw output., numpy, pathlib, load_raw() (+16 more)

### Community 7 - "2L1S scratch fit & error rescaling"
Cohesion: 0.10
Nodes (30): Error-bar rescaling (K per instrument), MOA-2019-BLG-008 (M-19-BLG008), chi2(), _data_delta_s(), delta_s(), error_rescaling(), _fit_one_seed(), flux_residuals() (+22 more)

### Community 8 - "2L1S likelihood variants"
Cohesion: 0.12
Nodes (28): Huber loss likelihood (DELTA=1.345), Robust Student-t likelihood, os, huber(), NamedTuple, The 2L1S track's 9 physical parameters, in one canonical order -- every call…, TwoL1SParams, log_prior() (+20 more)

### Community 9 - "Event config & injections"
Cohesion: 0.13
Nodes (25): Injection-recovery test, Event, ld_penalty(), load_event(), Gaussian LD prior as a chi2 term: sum ((a - mean) / sigma)^2 over the free…, Event with each instrument's parallax offsets precomputed at t0_par -- one…, Event with each instrument's flux_err multiplied by its k (on top of the…, Parse the TOML at `path` (tomllib, opened "rb") and load every instrument. (+17 more)

### Community 10 - "Config pipeline overview"
Cohesion: 0.09
Nodes (24): 1L2S binary-source alternative model, Bond et al. 2004, Config-driven pipeline (session 19), dataset_names.txt short-name mapping, Fit vectors (model fields + per-band LD), Free limb darkening (ld_sigma Gaussian prior), Time convention HJD - 2450000, input/<short>.toml event config (+16 more)

### Community 11 - "1L2S grid search (layer 2)"
Cohesion: 0.12
Nodes (22): bands(), chi2_1l2s(), fit(), grid_distinct(), grid_starts(), model_A(), names(), objective() (+14 more)

### Community 12 - "search.py guards & deps"
Cohesion: 0.11
Nodes (22): chi2 robustness guards (RHO_MIN, RHO_MAX, PIE_MAX), datetime, functools, hashlib, importlib_metadata, mpl_toolkits_axes_grid1_inset_locator, pebble, scipy_ndimage (+14 more)

### Community 13 - "FSPL & Nelder-Mead core"
Cohesion: 0.15
Nodes (20): argparse, chi2(), fspl_magnification(), Finite-source point-lens A(u) via VBM's ESPLMag2. `rho` is the source radius in…, nelder_mead(), polish(), Nelder-Mead from an explicit initial simplex: scipy's default steps 5% of each…, nelder_mead() restarted from its own result with a fresh simplex (`steps(x)`)… (+12 more)

### Community 14 - "Engineering lessons"
Cohesion: 0.11
Nodes (18): Caches keyed on everything that changes the result (incl. K), Checkpoint everything long (grid cells, MCMC chains, timed_out record), Jobs import code at start: snapshot code / record code hash per run, Engineering failure modes to design against, Foundation recommendations: small deep core with explicit seams, Guard every likelihood before the C++ call, Observability (theta logged before calls, RSS, tqdm + oldest-task age, run identity), ProcessPoolExecutor / pebble ProcessPool with per-task timeouts (+10 more)

### Community 15 - "MCMC parametrisation"
Cohesion: 0.14
Nodes (19): MCMC non-convergence (tau ~ 500-1600 steps, curved degeneracies), Nelder-Mead refinement stalls short of MCMC best, Dominik 2009, emcee (DEMove/DESnookerMove), Gould 2004, --param omega_E MCMC coordinates (Dominik 2009), --param pi_E MCMC coordinates (Gould 2004), density() (+11 more)

### Community 16 - "Parallax cross-checks"
Cohesion: 0.12
Nodes (13): Annual parallax (geocentric formalism), Passed cross-checks worth turning into tests, MulensModel (independent oracle), caustic_point(), Point at abscissa sigma (wraps with period 1) on a cassan_caustic() output., mulensmodel, One-time offline cross-check of lc_models.binary_magnification_fs against…, bare_earth_projection() (+5 more)

### Community 17 - "Cassan MCMC fit"
Cohesion: 0.19
Nodes (17): emcee, itertools, multiprocessing, CassanParams, chi2_cassan(), fit(), log_probability(), NamedTuple (+9 more)

### Community 18 - "Handoff notes"
Cohesion: 0.15
Nodes (17): 24 CPUs per job sweet spot (emcee uses nwalkers/2), Config-driven event.py + search.py design (port the ideas, not the file), Handoff: microlensing playground to a proper package, Heavy-tailed per-call CPU cost (not memory) is the bottleneck, Limb darkening (VBM linear a1; free LD unconstrained, trades with rho), Login node: no fits, pools or computing imports, Per-instrument flux model (mag / dia, profiled fs and fb, fb may be negative), Physical priors (LD from source colour, proper-motion prior, Keck t* check) (+9 more)

### Community 19 - "O-03-BLG235 calibration pipeline"
Cohesion: 0.25
Nodes (16): O-03-BLG235 calibrate-once-then-fit pipeline, magnification(), Source-lens separation u(t), in units of the Einstein radius., Paczynski point-lens magnification A(u)., trajectory(), run_joint_fit(), chi2(), log_likelihood() (+8 more)

### Community 20 - "search.py diagnostics"
Cohesion: 0.15
Nodes (15): acceptance(), diagnose(), display(), display_labels(), fmt_params(), psi_of(), Fit vectors (any leading shape) -> what `param` reports: unchanged for pi_E;…, Position angle of the piE vector (= omega_E's), rad east of (ecliptic) north. (+7 more)

### Community 21 - "Shared PSPL/MCMC helpers"
Cohesion: 0.17
Nodes (14): Bundle samples with their labels (FitResult design lesson), Shared plotting/MCMC helpers -- do not re-copy, plain_flux(), plain_magnitude(), flux() with piE_N=piE_E=0 -- the exact pre-parallax model, used only to…, magnitude() with piE_N=piE_E=0 -- see plain_flux()., fit_pspl_mcmc(), log_likelihood() (+6 more)

### Community 22 - "Planet sensitivity maps"
Cohesion: 0.14
Nodes (12): Gaudi & Sackett 2000 (detection-efficiency method), Gould et al. 2010 (per-event planet sensitivities), log s = 0 notch in sensitivity map (physical, resonant window), s = 1.00 grid row standard-family problem, Delta chi2 planet sensitivity map (Gaudi-Sackett wedge), Delta chi2 sensitivity map, cell(), plot() (+4 more)

### Community 23 - "Alternative models & degeneracy"
Cohesion: 0.15
Nodes (14): Alternative models: 1L2S binary-source mimic, xallarap, orbital motion, Gaudi 1998 (binary-source planet mimic), emcee posterior sampling never converged, Converged multimodal posteriors with evidences (nested sampling), Parallax prior choice moves results (flat piE vs Dominik omega_E, pi_E), emcee==3.1.6, O-05-BLG169 1L2S best fit (preburn), O-05-BLG169-fineq 1L2S vs FSPL vs 2L1S summary (pre35, preburn) (+6 more)

### Community 24 - "Crossing vs near miss"
Cohesion: 0.17
Nodes (13): Crossing vs near-miss classification, Frozen PSPL flux calibration bias (chi2 31982 vs 1953 at Bond), Near-miss cusp solutions (non-crossing fits beating published chi2), Per-trial analytically profiled fs/fb (weighted least squares), Caustic crossing vs near miss classification, Caustic crossing vs near miss classification (track + caustic_crossing), Crossing preferred over near miss (Delta 325.3), caustic_crossing() (+5 more)

### Community 25 - "1L2S plotting"
Cohesion: 0.17
Nodes (13): out_dir(), plot(), Reference-instrument magnitudes as search.plot_fit(): top = data aligned by…, fit_lc.png again from best.npz, no fitting., replot(), on_grid(), peak_window(), plot_raw() (+5 more)

### Community 26 - "Literature & events"
Cohesion: 0.17
Nodes (12): Bachelet et al. 2022 (MOA-2019-BLG-008), Bond et al. 2004 (O-03-BLG235 solution, early-caustic alternative), Per-instrument error-bar rescaling (K factors), Finite-source effects (rho*) in 2L1S, Kass & Raftery (Delta BIC > 10 decisive), MOA-2019-BLG-008 (brown-dwarf boundary event, KMT errors underestimated), O-03-BLG235 (first microlensing planet, OGLE+MOA), Pool robustness (Pool lost segfaulted tasks -> ProcessPoolExecutor/pebble) (+4 more)

### Community 27 - "MulensModel fit cross-check"
Cohesion: 0.24
Nodes (11): Raw residuals with real error bars in plot_fit_panels, chi2(), mm_magnification(), plot_fit(), One-time cross-check: fit MulensModel's own binary-lens model to the same…, Chi2 of MulensModel's binary magnification against the combined OGLE+MOA data., Serial multi-start search, then a tight-tolerance refit of the best seed., Overlay the MulensModel fit on the OGLE+MOA data, full baseline + zoomed on the… (+3 more)

### Community 28 - "Blind-search decisions"
Cohesion: 0.18
Nodes (11): Blind search: knobs judged by injection-recovery, not known answers, Blind FSPL broken by a dominant anomaly (inj05), Grid CELL_TIMEOUT with retry of timed-out cells, Injection-recovery testing, Plain FSPL sigma-clip patch (parked), Plotting decoupled from fits (event_span vs find_zoom_window), Refinement optimiser comparison (nm vs lm vs mcmc burn), tE ceiling (TE_FACTOR, K_MAX trigger) (+3 more)

### Community 29 - "Grid timing & timeouts"
Cohesion: 0.18
Nodes (10): Session 31 cache invalidation incident (refined.npz deleted), CELL_TIMEOUT pebble pool, init(), axis(), grid_timing(), _init(), [lo, hi, step] -> lo..hi inclusive., (ii) delta-chi2(s, q) map, cached at `path`, + the timing of the cells this run… (+2 more)

### Community 30 - "Degeneracy catalogue & BIC"
Cohesion: 0.18
Nodes (11): Degeneracy catalogue (inject.py degen, intrinsic vs noise-induced), Injection outcome rule (claimed = Delta BIC > 10; found / wrong fit / missed), (-u0, -alpha) mirror degeneracy, u0 sign mirror bug (shared initial guess across datasets), BIC model comparison (K at FSPL headline, K at 2L1S optimistic), u0 sign mirror degeneracy (u0 -> -u0, -alpha), mismatch(), montage() (+3 more)

### Community 31 - "Error scaling & distinct modes"
Cohesion: 0.18
Nodes (11): Fork-after-threading deadlock fixed with spawn context, error_scale(), Per-instrument k making chi2_i / (N_i - n_flux_i) = 1 at this model (no error…, distinct(), per_instrument(), Refined solutions within MODE_DCHI2 of the best, one per (u0 signs, t0_2 to…, Lowest-chi2 2L1S over the finished search's refinements and chains (errors =…, run_real() (+3 more)

### Community 32 - "Binary-lens magnification"
Cohesion: 0.24
Nodes (11): binary_magnification(), binary_trajectory(), Total binary-lens magnification at source position(s) `zeta`. Sums 1/|J| over…, Source-lens separation for binary lenses on the lens plane, given in complex…, plot_panel(), mm_magnification(), MulensModel's magnification at the same complex zeta values. MulensModel's docs…, report() (+3 more)

### Community 33 - "Search validation lessons"
Cohesion: 0.20
Nodes (10): Blind search pipeline judged by injection-recovery, Cassan 2008 caustic-crossing parametrisation, Short emcee burn before Nelder-Mead changes basin (LM does not), log q step 0.1 needed (0.25 missed Bond's basin), Gaudi & Sackett (detection-efficiency wedge), Injection-recovery outcomes (found / wrong fit / missed / not claimed / null ok / false positive), Point-source screen wrong when rho ~ u0, Detectability measured against a refit FSPL null, not planet removed (+2 more)

### Community 34 - "O-03-BLG235 1L2S results"
Cohesion: 0.20
Nodes (10): Bond et al. 2004, OGLE-2003-BLG-235 (first microlensing planet, OGLE + MOA DIA), O-03-BLG235 1L2S best fit (preburn; source 2 a brief bump at t0_2 2842), O-03-BLG235 1L2S vs FSPL vs 2L1S summary (pre35, preburn), O-03-BLG235 1L2S MCMC modes (preburn; 4 modes, nsteps/tau 80-140, acceptance 0.09), O-03-BLG235 verdict (preburn): 2L1S preferred, Delta BIC +239 (K FSPL) / +331 (K 2L1S), O-03-BLG235 1L2S best fit (pre35), O-03-BLG235 1L2S vs FSPL vs 2L1S summary (pre35) (+2 more)

### Community 35 - "O-05-BLG169 degeneracies"
Cohesion: 0.20
Nodes (10): Recurring degeneracies (mirror, s <-> 1/s, crossing vs near miss, parallax-tE-blending), Report multimodal posteriors and mode catalogues, not one best fit, Multiple reduction methodologies (photometric vs analysis choices, to pin down), O-05-BLG169 resonant q 15-20x below literature (data moves the answer), u0 sign matters with parallax: (u0, alpha) vs (-u0, -alpha) mirror, Yao et al. 2018 (stacking), O-05-BLG169 1L2S best fit, non-overlapping source disks (per-band qF, free LD), O-05-BLG169-fineq 1L2S (disks apart) vs FSPL vs 2L1S summary (pre35) (+2 more)

### Community 36 - "Cassan + GA literature"
Cohesion: 0.22
Nodes (9): Cassan 2008 (curvilinear abscissa caustic parametrisation), Cassan (2008) caustic-crossing parametrisation, Charbonneau 1995 (genetic algorithm), Dominik et al. 2007 (SIGNALMEN), Genetic algorithm search (roadmap item 5), Kains 2009 (Cassan + GA applied end to end), SIGNALMEN anomaly-vs-outlier test (roadmap item 6), Cassan 2008 (+1 more)

### Community 37 - "Corner & chain helpers"
Cohesion: 0.22
Nodes (9): EnsembleSampler, flat_chain(), ndarray, Corner plot of the raw MCMC parameters -- shared by every fit script.…, Flat (samples, log_probs) after burn-in/thinning -- shared by every emcee…, save_corner(), Draw n walker start positions directly from the prior -- broad coverage in…, run_mcmc_chi2() (+1 more)

### Community 38 - "Caustic geometry"
Cohesion: 0.36
Nodes (8): complex128, cassan_caustic(), caustic_curve(), equidistant_caustic(), NDArray, Resample one closed caustic (an element of caustic_curve()'s list) to points…, caustic_curve(s, q)[idx], resampled evenly in arc length, starting at its…, Caustic curve(s) in the source plane: the image, under the lens equation, of…

### Community 39 - "Parallax conventions & 2L2S"
Cohesion: 0.25
Nodes (8): BIC caveats (look-elsewhere, error assumptions, circular K), Per-instrument error rescaling K (conservative at FSPL, circular at 2L1S), Gould 2004 (geocentric parallax frame), Parallax convention (Gould 2004 geocentric, ecliptic N/E, fixed t0_par), astropy==8.0.1, O-05-BLG169 2L2S best fit (planet s ~0.81, q ~3.5e-5 + second source), O-05-BLG169-fineq 2L2S vs simpler models summary, K at 2L1S favours the 2L2S (simpler models not re-refined)

### Community 40 - "Event fixtures"
Cohesion: 0.29
Nodes (8): chi2(), _fit_one_seed(), Closed-form weighted least squares for (fs, fb) at fixed magnification shape --…, Chi2 of the 2L1S model against KMT I-band flux, profiling fs/fb at every trial., run_fit(), solve_flux_calibration(), Nelder-Mead on one seed at loose tolerance; module-level so it can be pickled., Parallel multi-start search, then a tight-tolerance refit of the best seed.

### Community 41 - "Verdicts & null tests"
Cohesion: 0.29
Nodes (7): Bennett et al. 2015, Magnification depends on the model through blending, Gould et al. 2006, OGLE-2005-BLG-086 (single lens, parallax detected), OGLE-2005-BLG-169 (Neptune-mass resonant caustic, the hard case), Events used as test fixtures, FSPL OGLE fb < 0 vs positive 2L1S fb (blending differs by model)

### Community 42 - "Residual-structure checks"
Cohesion: 0.33
Nodes (7): Planet claimed at Delta BIC > 10 (FSPL+parallax vs 2L1S, K from FSPL), Drop-one-instrument tests (O-05-BLG169 detection rests on MDM), Parallax-only null searched as hard as the planet, BIC FSPL vs 2L1S: Delta 409.8 (K FSPL) / 579.6 (K 2L1S), LD smoke-test search.py summary (O-03-BLG235 3x3 free-LD config), Done-checks failed (nsteps/tau 20.8, acceptance 0.05, NM vs MCMC best), FSPL + parallax fit (3 parallax minima within Delta chi2 11.8)

### Community 43 - "Refinement optimisers"
Cohesion: 0.38
Nodes (7): O-05-BLG169 MDM night-1 residual wave, Where models differ is not where the data gain chi2, Residual-structure model checking (requested first feature), Sign-run (Wald-Wolfowitz) and lag-1 autocorrelation residual tests, 2L2S removes MDM night-1 residual correlation (runs z +0.15, lag-1 +0.03 vs FSPL -9.79 / +0.91), FSPL / 1L2S / 2L1S / 2L2S scores with MDM night-1 runs z and lag-1 autocorrelation, 2L2S verdict: BIC 569 vs 2L1S 538 at K FSPL; tie (702.35 vs 702.36) at K 2L1S

### Community 44 - "Fibonacci finite source"
Cohesion: 0.33
Nodes (7): polish(), lm(), res(), Bounded Levenberg-Marquardt-style trust region (scipy's trf: MINPACK's lm takes…, One Pool task per start, so both starts of a minimum run on separate cores:…, refine(), theta_steps()

### Community 45 - "Cassan grid cell"
Cohesion: 0.40
Nodes (6): Fibonacci/sunflower spiral disk sampling with caustic gate, Finite source via Fibonacci/sunflower disk average, binary_magnification_fs(), _disk_average(), _sample_coords(), Finite-source binary-lens magnification at source position(s) `zeta`. `rho` is…

### Community 46 - "Gaussian chi2 likelihood"
Cohesion: 0.47
Nodes (6): cassan_to_standard(), Cassan (2008) caustic-crossing parameters -> binary_trajectory()'s (t0, u0, tE,…, grid_cell(), c2(), cassan_f(), Best parallax-free 2L1S at fixed (s, q), over both families: Cassan (inner grid…

### Community 47 - "variants2 script"
Cohesion: 0.50
Nodes (4): log_prior_chi2(), log_probability_chi2(), Same bounds as log_prior(), minus scale/dof -- this run has no Student-t params., Plain Gaussian likelihood (-0.5*chi2) in place of log_probability()'s Student-t…

### Community 48 - "Binary quintic derivation"
Cohesion: 0.67
Nodes (3): PYTHONWARNINGS, run(), variants2.sh script

## Knowledge Gaps
- **71 isolated node(s):** `submit_all.sh script`, `O-05-BLG086 (OGLE-2005-BLG-086)`, `Prior-based lens mass estimate (D_L uniform, mu_rel log-normal)`, `M-19-BLG008 (MOA-2019-BLG-008, KMT I subset)`, `PYTHONWARNINGS` (+66 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 331 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **5 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Handoff: microlensing playground to a proper package` connect `Handoff notes` to `Search validation lessons`, `O-05-BLG169 degeneracies`, `Parallax conventions & 2L2S`, `Verdicts & null tests`, `Residual-structure checks`, `Refinement optimisers`, `Engineering lessons`, `Parallax cross-checks`, `Alternative models & degeneracy`?**
  _High betweenness centrality (0.062) - this node is a cross-community bridge._
- **Why does `Config-driven event.py + search.py design (port the ideas, not the file)` connect `Handoff notes` to `Parallax frame & astropy`, `search.py guards & deps`?**
  _High betweenness centrality (0.044) - this node is a cross-community bridge._
- **Why does `save_fig()` connect `Raw light-curve plots` to `Binary-lens magnification`, `Binary-source models & flux profiling`, `Parallax frame & astropy`, `Single-lens search (layer 1)`, `PSPL parallax + robust likelihood`, `Corner & chain helpers`, `Plotting conventions & instruments`, `2L1S scratch fit & error rescaling`, `Event config & injections`, `1L2S grid search (layer 2)`, `search.py guards & deps`, `FSPL & Nelder-Mead core`, `Shared PSPL/MCMC helpers`, `Planet sensitivity maps`, `1L2S plotting`, `MulensModel fit cross-check`, `Degeneracy catalogue & BIC`?**
  _High betweenness centrality (0.042) - this node is a cross-community bridge._
- **Are the 21 inferred relationships involving `Event` (e.g. with `anomaly_times()` and `bic()`) actually correct?**
  _`Event` has 21 INFERRED edges - model-reasoned connections that need verification._
- **What connects `submit_all.sh script`, `O-05-BLG086 (OGLE-2005-BLG-086)`, `Prior-based lens mass estimate (D_L uniform, mu_rel log-normal)` to the rest of the system?**
  _71 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Binary-source models & flux profiling` be split into smaller, more focused modules?**
  _Cohesion score 0.06370543541788427 - nodes in this community are weakly interconnected._
- **Should `Parallax frame & astropy` be split into smaller, more focused modules?**
  _Cohesion score 0.07926829268292683 - nodes in this community are weakly interconnected._