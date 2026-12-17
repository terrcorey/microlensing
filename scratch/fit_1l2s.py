"""1L2S (one lens, two static sources, no planet) vs FSPL and the saved 2L1S, for any input/*.toml (session 34).

    cd slurm && sbatch 1l2s.sbatch --config input/O-05-BLG169-fineq.toml               # real data -> scratch/1l2s/<short>/
    cd slurm && sbatch --array=0-7 1l2s.sbatch --config input/<short>.toml --inject    # synthetic 1L2S, seed = array index
    cd slurm && sbatch --array=8-9 1l2s.sbatch --config input/<short>.toml --null --inject   # synthetic FSPL

Model: F = fs * A + fb, A = (A1 + qF A2) / (1 + qF) -- fs is both sources' flux, so event.py's profiling applies
unchanged. Shared tE, piE and LD; own t0, u0, radius per source; one flux ratio qF per band. Static: no orbital motion.
Fit vector (also the MCMC coordinates, priors flat in them): FIELDS (t_eff = u0 tE, t_star = rho tE, days), log10 qF
per band, LD per free band. Source 1 is the brighter (qF <= 1).
Blind search (session 35, replaces the session-34 scan, which froze source 1 at a biased FSPL and missed every
injection with source 2 over the lens): single_lens.fit() -> the FSPL, K and up to 2 source-1 starts; then a grid of
STARTS -- source 2 at every observed epoch within 2 tE (half its bump width apart) x T_EFF2 x T_STAR2 -- each a short
Nelder-Mead with all seven of (t0, t_eff, tE, t_star, t0_2, t_eff_2, t_star_2) free (stage A: no parallax, config LD,
both sources' fluxes profiled per instrument, so no qF), the distinct results within STAGE_B_DCHI2 polished (stage B),
the best N_REFINE x 4 u0 signs x 2 parallax starts refined in the fit vector (per-band qF, piE and LD free).
Scored on search.py's footing: K at the parallax FSPL (headline), K at 2L1S (1L2S and FSPL re-refined, the 2L1S not)."""
import argparse
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, "/sharedscratch/gyc1/microlensing")
import emcee
import matplotlib.pyplot as plt
import numpy as np

import search
import single_lens
from event import (chi2, error_scale, flux_residuals, ld_penalty, load_event, profile_flux, rescale, to_magnification,
                   with_ld, with_t0_par)
from inject import MIN_DCHI2, base_event, flux
from lc_models import (ZERO_POINT_MAG, binary_trajectory, caustic_curve, fspl_magnification, lens_position,
                       sun_earth_projection, trajectory)
from mcmc_fit import nelder_mead, polish, save_corner
from search import (FSPL, NB, NF, PIE_MAX, RHO_MAX, RHO_MIN, as_fspl, bic, binary_A, chi2_binary, chi2_fspl, fspl_A,
                    fspl_steps, ld_ok, ld_start, on_grid, param_dir, peak_window, pool, reference, refine_fspl,
                    square_inset)
from zoom_utils import find_zoom_window, save_fig

FIELDS = ("t0", "t_eff", "tE", "t_star", "piE_N", "piE_E", "t0_2", "t_eff_2", "t_star_2")
N = len(FIELDS)
LOG_QF_MIN, TE_MAX, U0_MAX = -5.0, 1000.0, 5.0  # keep the MCMC prior proper
T_EFF2 = np.array([0.0, *10 ** np.arange(-2.5, 0.6, 0.5)])  # source-2 start shapes (d): 0 = over the lens
T_STAR2 = 10 ** np.arange(-2.5, 0.6, 0.5)
T_STAR1 = (0.01, 0.03, 0.1, 0.3)  # source-1 sizes (d) started besides the single-lens fit's: source 2's spike biases that
                                  # fit to small sources (injection seed 4: t* 0.001-0.012 vs 0.081, 34 short)
STAGE_A_MAXFEV = 500  # short: every start gets to move source 1 too, not a frozen-source-1 screen
STAGE_B_DCHI2 = 30.0  # stage-A results this close to the best are polished (wider than MODE_DCHI2: not converged)
N_POLISH = 48  # ponytail: distinct stage-A results polished at most (2 rounds on 24 CPUs); raise if a basin is ever crowded out
N_REFINE = 10  # distinct polished results refined in the fit vector, each x 4 u0 signs x 2 parallax starts
MODE_DCHI2, N_MODES = 10.0, 8
NO_OVERLAP = "--no-overlap" in sys.argv  # module level: spawned pool workers re-import this module with the parent's argv
BURN = 1000  # refine()'s emcee steps (64 walkers, ~1 min per start)
MAX_DCHI2 = 1000.0  # injections: subtle signals like a real anomaly's; 1e5 inflates K and proves nothing about the search


def bands(event):
    return sorted({i.band for i in event.instruments})


def names(event):
    return [*FIELDS, *(f"log_qF_{b}" for b in bands(event)), *(f"ld_{b}" for b, _, _ in event.ld_prior)]


def split(theta, event):
    n = N + len(bands(event))
    return theta[:N], dict(zip(bands(event), theta[N:n])), theta[n:]


def sources(event, theta):
    """[(A1, A2, qF)] per instrument."""
    (t0, te, tE, ts, pN, pE, t02, te2, ts2), lq, ld = split(theta, event)
    return [(*(fspl_magnification(trajectory(i.time, t, e / tE, tE, pN, pE, i.dsN, i.dsE), r / tE, i.ld)
               for t, e, r in ((t0, te, ts), (t02, te2, ts2))), 10 ** lq[i.band])
            for i in with_ld(event, ld).instruments]


def model_A(event, theta):
    return [(a + q * b) / (1 + q) for a, b, q in sources(event, theta)]


def chi2_1l2s(theta, event):
    """Data-only chi2, inf outside the bounds."""
    (t0, te, tE, ts, pN, pE, t02, te2, ts2), lq, ld = split(theta, event)
    if (not np.all(np.isfinite(theta)) or not 0 < tE <= TE_MAX or max(abs(te), abs(te2)) > U0_MAX * tE
            or not RHO_MIN <= min(ts, ts2) / tE <= max(ts, ts2) / tE <= RHO_MAX or np.hypot(pN, pE) > PIE_MAX
            or not all(LOG_QF_MIN <= v <= 0 for v in lq.values()) or not ld_ok(ld)
            or not min(i.time[0] for i in event.instruments) <= t02 <= max(i.time[-1] for i in event.instruments)):
        return np.inf
    return chi2(event, model_A(event, theta))


def objective(theta, event=None):
    event = event or search.EVENT
    t0, te, _, ts, _, _, t02, te2, ts2 = theta[:N]
    if NO_OVERLAP and np.hypot(t02 - t0, te2 - te) < ts + ts2:  # disks apart on the sky (days of lens motion)
        return np.inf
    return chi2_1l2s(theta, event) + ld_penalty(event, split(theta, event)[2])


def steps(theta):
    t0, te, tE, ts, _, _, _, te2, ts2 = theta[:N]
    n_ld = len(search.EVENT.ld_prior)
    return np.array([0.1 * max(abs(te), ts), 0.1 * max(abs(te), ts), 0.05 * tE, 0.2 * ts, 0.05, 0.05,
                     0.1 * max(abs(te2), ts2), 0.1 * max(abs(te2), ts2), 0.2 * ts2,
                     *[0.1] * (len(theta) - N - n_ld), *[0.05] * n_ld])


def refine(x0):
    """Short MCMC burn, then restarted Nelder-Mead from its best sample (or x0 if none beats it): Nelder-Mead alone
    stalled ~19 above the MCMC's best on O-05-BLG169 and missed 4 of 8 injections."""
    chain, lp, _, _ = sample(x0, nsteps=BURN)
    top = chain.reshape(-1, len(x0))[np.argmax(lp)]
    return polish(objective, top if -2 * lp.max() < objective(x0) else x0, steps)


# ---- grid: cell coordinates x = (t0, t_eff, tE, t_star, t0_2, t_eff_2, t_star_2), no parallax, config LD ----------

def grid_A(event, x):
    """Per instrument, one magnification row per source (event.profile_flux gives each its own fs). rho is clamped
    at RHO_MIN, so a start can reach the point-source limit (single_lens.py's convention)."""
    t0, te, tE, ts, t02, te2, ts2 = x
    return [np.array([fspl_magnification(trajectory(i.time, t, e / tE, tE, 0.0, 0.0, i.dsN, i.dsE), max(r / tE, RHO_MIN), i.ld)
                      for t, e, r in ((t0, te, ts), (t02, te2, ts2))]) for i in event.instruments]


def grid_chi2(x, event=None):
    event = event or search.EVENT
    t0, te, tE, ts, t02, te2, ts2 = x
    if (not np.all(np.isfinite(x)) or not 0 < tE <= TE_MAX or max(ts, ts2) / tE > RHO_MAX
            or not min(i.time[0] for i in event.instruments) <= t02 <= max(i.time[-1] for i in event.instruments)):
        return np.inf
    return chi2(event, grid_A(event, x))


def grid_steps(x):
    t0, te, tE, ts, t02, te2, ts2 = x
    w1, w2 = max(abs(te), ts, 1e-4), max(abs(te2), ts2, 1e-4)
    return np.array([0.2 * w1, 0.2 * w1, 0.1 * tE, 0.2 * max(ts, 1e-4), 0.2 * w2, 0.2 * w2, 0.2 * max(ts2, 1e-4)])


def grid_starts(event, plains):
    """Source 1 + tE from each single-lens start, its t_star also at T_STAR1; source 2 at every observed epoch within
    2 tE, half its bump width hypot(t_eff_2, t_star_2) apart, for every T_EFF2 x T_STAR2 shape."""
    t = np.concatenate([i.time for i in event.instruments])
    out = []
    for p in plains:
        near = t[np.abs(t - p.t0) <= 2 * p.tE]
        for ts1, (te2, ts2) in product((p.rho * p.tE, *T_STAR1), product(T_EFF2, T_STAR2)):
            h = np.hypot(te2, ts2) / 2
            out += [[p.t0, abs(p.u0) * p.tE, p.tE, ts1, t2, te2, ts2] for t2 in np.unique(np.round(near / h)) * h]
    return out


def stage_a(x):
    """Pool task: short all-free Nelder-Mead from one start -> (chi2, x)."""
    x, c = nelder_mead(grid_chi2, x, grid_steps(np.asarray(x)), maxfev=STAGE_A_MAXFEV)
    return c, x


def stage_b(x):
    """Pool task: polish() to convergence -> (chi2, x)."""
    x, c = polish(grid_chi2, x, grid_steps)
    return c, x


def grid_distinct(res):
    """(chi2, x), best first, one per solution: same if each source's t0 is within a quarter of its bump width and
    every |t_eff|, t_star (floored at 1e-4 d) within 0.05 dex -- or the same with the two sources swapped."""
    def key(x):
        t0, te, tE, ts, t02, te2, ts2 = x
        sizes = np.maximum([abs(te), ts, abs(te2), ts2], 1e-4)
        return np.array([t0, t02]), np.log10(sizes), np.hypot(sizes[::2], sizes[1::2])
    def same(a, b):
        (ta, la, wa), (tb, lb, _) = a, b
        return np.all(np.abs(ta - tb) < wa / 4) and np.all(np.abs(la - lb) < 0.05)
    out = []
    for c, x in sorted(res, key=lambda r: r[0]):
        k, ks = key(x), key([x[4], x[5], x[2], x[6], x[0], x[1], x[3]])  # ks: the two sources swapped
        if np.isfinite(c) and not any(same(k, o) or same(ks, o) for _, _, o in out):
            out.append((c, x, k))
    return [(c, x) for c, x, _ in out]


def to_theta(event, x, piE, signs):
    """Cell coordinates -> fit vector: source 1 = the brighter (qF <= 1, by the median over instruments), per-band
    log qF = the median of its instruments' profiled fs2 / fs1, LD at the prior means."""
    t0, te, tE, ts, t02, te2, ts2 = x
    q = np.array([(lambda c: c[1] / c[0])(profile_flux(i, a)[0]) for i, a in zip(event.instruments, grid_A(event, x))])
    if np.median(q) > 1:
        (t0, te, ts), (t02, te2, ts2), q = (t02, te2, ts2), (t0, te, ts), 1 / q
    lq = [np.clip(np.log10(np.median(q[[i.band == b for i in event.instruments]])), LOG_QF_MIN, 0) for b in bands(event)]
    floor = 1.001 * RHO_MIN * tE
    return np.array([t0, signs[0] * abs(te), tE, max(ts, floor), *piE, t02, signs[1] * abs(te2), max(ts2, floor), *lq,
                     *ld_start(event)])


def fit(event, out=None):
    """single_lens.fit() -> K -> grid of starts (stage A, B) -> refinement -> (event at t0_par, plain, fspl, K,
    [(theta, objective)] best first). `out`: where grid.npz and grid_map.png go."""
    plain, fspl, ev, sl = single_lens.fit(event)
    k = error_scale(ev, fspl_A(ev, fspl))
    evk = rescale(ev, k)
    p = as_fspl(fspl)  # self-checks: two identical sources are one source, in the grid and in the fit vector
    one = [p.t0, p.u0 * p.tE, p.tE, p.rho * p.tE]
    same = [*one, p.piE_N, p.piE_E, one[0], one[1], one[3], *[-1.0] * len(bands(ev)), *fspl[NF:]]
    if p.rho <= RHO_MAX and p.tE <= TE_MAX:  # else outside the 1L2S bounds (O-03-BLG235's FSPL: rho 0.103)
        assert np.isclose(chi2_1l2s(same, evk), chi2_fspl(fspl, evk), rtol=1e-6), "1L2S != FSPL for equal sources"
        flat = FSPL(*p[:4], 0.0, 0.0)
        assert np.isclose(grid_chi2([*one, one[0], one[1], one[3]], evk), chi2_fspl(flat, evk), rtol=1e-6), "grid != FSPL"
    starts = grid_starts(evk, sl["plains"][:2])
    with pool(evk) as ex:
        res_a = list(ex.map(stage_a, starts, chunksize=16))
        best_a = min(c for c, _ in res_a)
        cand = [x for c, x in grid_distinct(res_a) if c <= best_a + STAGE_B_DCHI2][:N_POLISH]
        res_b = grid_distinct(ex.map(stage_b, cand))
        print(f"[1l2s] {len(starts)} starts -> stage A best {best_a:.2f}, {len(cand)} polished -> best {res_b[0][0]:.2f}")
        for c, x in res_b[:N_REFINE]:
            print(f"[1l2s]   grid {c:.2f} " + " ".join(f"{v:.5g}" for v in x))
        fits = sorted(ex.map(refine, [to_theta(evk, x, piE, sg) for _, x in res_b[:N_REFINE]
                                      for piE in ((0.0, 0.0), (p.piE_N, p.piE_E)) for sg in product((1, -1), (1, -1))]),
                      key=lambda r: r[1])
    for x, c in fits[:10]:
        print(f"[1l2s] chi2+prior={c:.2f} " + " ".join(f"{n}={v:.5g}" for n, v in zip(names(ev), x)))
    if out is not None:
        sh = np.array([[x[5], x[6]] for x in starts])
        m = np.full((T_EFF2.size, T_STAR2.size), np.inf)
        for (te2, ts2), (c, _) in zip(sh, res_a):  # the best stage-A chi2 reached from each start shape
            i, j = np.argmin(np.abs(T_EFF2 - te2)), np.argmin(np.abs(T_STAR2 - ts2))
            m[i, j] = min(m[i, j], c)
        np.savez(out / "grid.npz", starts=starts, chi2_a=[c for c, _ in res_a], x_a=[x for _, x in res_a],
                 chi2_b=[c for c, _ in res_b], x_b=[x for _, x in res_b], shape_map=m)
        single_lens.plot_map(dict(t_eff=np.where(T_EFF2 > 0, T_EFF2, 10 ** -3), t_star=T_STAR2, chi2=m,
                                  solutions=[np.log10(np.maximum([abs(x[5]), x[6]], 1e-3)) for _, x in res_b[:N_REFINE]]),
                             out / "grid_map.png", ylabel="log10 t_eff_2 (d)  [bottom row: 0, over the lens]")
    return ev, plain, fspl, k, fits


def sample(x0, nwalkers=64, nsteps=20000):
    """Pool task: one mode's emcee, serial. -> (chain thinned by 10, log_prob, nsteps / max tau, acceptance)."""
    # ponytail: no checkpoint -- add run_mcmc()'s if a mode ever outlasts the job
    rng = np.random.default_rng(42)
    s = emcee.EnsembleSampler(nwalkers, len(x0), lambda x: -0.5 * objective(x),
                              moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
    s.run_mcmc(x0 + 0.1 * steps(x0) * rng.standard_normal((nwalkers, len(x0))), nsteps)
    return (s.get_chain(thin=10), s.get_log_prob(thin=10), nsteps / np.max(s.get_autocorr_time(quiet=True)),
            np.mean(s.acceptance_fraction))


def distinct(fits):
    """Refined solutions within MODE_DCHI2 of the best, one per (u0 signs, t0_2 to within source 2's width)."""
    modes = []
    for x, c in fits:
        if c - fits[0][1] <= MODE_DCHI2 and not any(
                np.sign(x[1]) == np.sign(y[1]) and np.sign(x[7]) == np.sign(y[7])
                and abs(x[6] - y[6]) < max(abs(x[7]), x[8]) for y in modes):
            modes.append(x)
    return modes[:N_MODES]


def saved_2l1s(event, t0_par):
    """Lowest-chi2 2L1S over the finished search's refinements and chains (errors = search.py's K at FSPL)."""
    res = Path("results") / event.short_name
    r = np.load(res / "refined.npz")
    assert abs(r["plain"][0] - t0_par) < 1e-4, "the saved 2L1S was fitted in another t0_par frame"
    cands = [r["theta"][np.argmin(r["chi2"])]]
    for f in param_dir(res).glob("mcmc_mode*_chain.npz"):
        d = np.load(f)
        cands.append(d["chain"][np.unravel_index(np.argmax(d["log_prob"]), d["log_prob"].shape)])
    return min(cands, key=lambda x: chi2_binary(x, event))


def per_instrument(event, A):
    r = np.split(flux_residuals(event, A) ** 2, np.cumsum([i.time.size for i in event.instruments])[:-1])
    return " ".join(f"{i.name} {c.sum():.1f}/{c.size}" for i, c in zip(event.instruments, r))


def plot_source_plane(ax, event, theta, t0_par, lens=None):
    """Square source-plane inset (theta_E): lens at the origin, both sources' parallax-curved tracks (shared tE, piE:
    parallel, a fixed offset apart) and their disks at true size when source 1 is closest to the lens. lens = (log s,
    log q, alpha) adds the caustics and both lenses (fit_2l2s.py)."""
    t0, te, tE, ts, pN, pE, t02, te2, ts2 = theta[:N]
    alpha = 0 if lens is None else lens[2]
    t = np.linspace(t0 - 0.5 * tE, t0 + 0.5 * tE, 20001)
    ds = sun_earth_projection(t, event.coords, t0_par)
    z1, z2 = (binary_trajectory(t, a, e / tE, tE, alpha, pN, pE, *ds) for a, e in ((t0, te), (t02, te2)))
    k = np.argmin(np.abs(z1))
    half = 1.5 * max(abs(z1[k]) + ts / tE, abs(z2[k]) + ts2 / tE)
    ins = square_inset(ax)
    for z, r, c, n in ((z1, ts / tE, "b", "source 1"), (z2, ts2 / tE, "m", "source 2")):
        ins.plot(z.real, z.imag, "-", color=c, lw=0.6)
        ins.add_patch(plt.Circle((z[k].real, z[k].imag), r, color=c, alpha=0.4, label=n))
    j = k + int(0.3 * half * tE / (t[1] - t[0]))
    ins.annotate("", xy=(z1[j].real, z1[j].imag), xytext=(z1[k].real, z1[k].imag), arrowprops={"arrowstyle": "->", "lw": 1})
    if lens is None:
        ins.plot(0, 0, "k+", ms=8)
    else:
        try:
            for c in caustic_curve(10 ** lens[0], 10 ** lens[1]):
                ins.plot(c.real, c.imag, "r-", lw=0.8)
        except ValueError:  # pieces didn't join (topology boundary): no caustics
            pass
        _, _, l1, l2 = lens_position(10 ** lens[0], 10 ** lens[1])
        ins.plot([l1, l2], [0, 0], "k+", ms=8)
    ins.set(xlim=(-half, half), ylim=(-half, half))
    ins.set_aspect("equal", adjustable="datalim")
    ins.tick_params(labelsize=6)
    ins.legend(fontsize=6, loc="lower right")
    ins.set_title(rf"source plane ($\theta_E$), t = {t[k]:.3f}", fontsize=7)


STYLE = {"FSPL": "r--", "1L2S": "b-", "2L1S": "k:", "2L2S": "g-"}


def plot(event, models, t0_par, path, main="1L2S", inset=plot_source_plane):
    """Reference-instrument magnitudes as search.plot_fit(): top = data aligned by `main` + every model; one
    residual row per model, aligned by that model. Left: the event; right: the FSPL's peak +- 1 FWHM, with
    inset(ax, event, main's vector, t0_par) drawing the source plane."""
    kr = reference(event)
    ref = event.instruments[kr]
    mag = lambda F: ZERO_POINT_MAG - 2.5 * np.log10(np.where(F > 0, F, np.nan))
    zoom = find_zoom_window(ref.time, ref.flux, ref.flux_err)
    windows = (zoom, peak_window(event, ref, models["FSPL"][0], t0_par, zoom))
    fig, axes = plt.subplots(len(models) + 1, 2, figsize=(15, 8 + 2 * len(models)), sharex="col",
                             height_ratios=[3, *[1] * len(models)])
    for row, (name, (x, A_of)) in enumerate(models.items(), 1):
        A = A_of(event, x)
        c = profile_flux(ref, A[kr])[0]
        for col, win in enumerate(windows):
            tg = np.linspace(*win, 2000)
            o = on_grid(event, ref, tg, t0_par).instruments[0]  # every instrument, so split() still sees every band
            g = event._replace(instruments=[i._replace(time=tg, dsN=o.dsN, dsE=o.dsE) for i in event.instruments])
            axes[0, col].plot(tg, mag(flux(ref, c, A_of(g, x)[kr])), STYLE[name], lw=1.2, label=name, zorder=3)
            for n, (i, Ai) in enumerate(zip(event.instruments, A)):
                m = (i.time >= win[0]) & (i.time <= win[1])
                Ad, Ae = to_magnification(i, Ai)
                F, e = flux(ref, c, Ad)[m], 1.0857 * np.abs(c[0] * Ae / flux(ref, c, Ad))[m]
                kw = dict(fmt=".", ms=3, elinewidth=0.5, color=f"C{n}")
                axes[row, col].errorbar(i.time[m], mag(F) - mag(flux(ref, c, Ai))[m], e, **kw)
                if name == main:
                    axes[0, col].errorbar(i.time[m], mag(F), e, label=f"{i.name} ({i.band})", **kw)
            axes[row, col].axhline(0, color="k", lw=0.8)
            if name == main == "1L2S":
                a, _, q = sources(g, x)[kr]
                axes[0, col].plot(tg, mag(flux(ref, c, a / (1 + q))), "b:", lw=0.8, label="1L2S, source 1 only")
        axes[row, 0].set_ylabel(f"data - {name} (mag)")
        for col, y in enumerate((0.1, 0.06)):  # brighter up; same scale for every model, scatter beyond it is clipped
            axes[row, col].set_ylim(y, -y)
    axes[0, 0].set(ylabel=f"{ref.name} {ref.band} magnitude", title=event.short_name)
    axes[0, 1].set_title("peak")
    for ax in axes[0]:
        ax.invert_yaxis()
    axes[0, 0].legend(fontsize=8)
    for col, win in enumerate(windows):
        axes[-1, col].set(xlabel="HJD - 2450000", xlim=win)
        axes[-1, col].ticklabel_format(axis="x", useOffset=False)
    inset(axes[0, 1], event, models[main][0], t0_par)
    fig.tight_layout()
    save_fig(fig, path, dpi=200)
    plt.close(fig)


def out_dir(event):
    return Path("scratch/1l2s") / event.short_name / ("no_overlap" if NO_OVERLAP else "")


def run_real(event):
    out = out_dir(event)
    out.mkdir(parents=True, exist_ok=True)
    ev, plain, fspl, k, fits = fit(event, out)
    evk = rescale(ev, k)
    np.savez(out / "refined.npz", theta=[x for x, _ in fits], chi2=[c for _, c in fits], names=names(ev), fspl=fspl, k=k,
             t0_par=plain.t0)
    modes = distinct(fits)
    with pool(evk) as ex:
        chains = list(ex.map(sample, modes))
        tops = [c.reshape(-1, c.shape[2])[np.argmax(lp)] for c, lp, _, _ in chains]
        theta, _ = min([*ex.map(refine, tops), fits[0]], key=lambda r: r[1])
    lines = [f"# {event.short_name}: 1L2S (static sources{', disks apart' if NO_OVERLAP else ''}) vs FSPL and the saved 2L1S", f"t0_par = {plain.t0}", "",
             "## 1L2S best", *(f"{n} = {v:.8g}" for n, v in zip(names(ev), theta)), "", "## MCMC modes (16/50/84%, burn 25%)"]
    for m, (c, lp, ntau, acc) in enumerate(chains):
        np.savez(out / f"mode{m}_chain.npz", chain=c, log_prob=lp, names=names(ev))
        flat = c[len(c) // 4:].reshape(-1, c.shape[2])
        # projected separation of the two sources (both on one track direction), in days of lens motion and source-1 radii
        sep = np.hypot(flat[:, 6] - flat[:, 0], flat[:, 7] - flat[:, 1])
        flat = np.column_stack([flat, sep, sep / flat[:, 3], flat[:, 8] / flat[:, 3]])
        save_corner(flat[::10, :-3], names(ev), tops[m], str(out / f"mode{m}_corner.png"))
        lines.append(f"mode{m}: best chi2+prior {-2 * lp.max():.2f}, nsteps/tau {ntau:.1f} (want > 50), acceptance {acc:.2f}")
        lines += [f"  {n} = {b:.6g} +{c_ - b:.3g} -{b - a:.3g}" for n, (a, b, c_) in
                  zip([*names(ev), "separation (d)", "separation / R1", "R2 / R1"], np.percentile(flat, [16, 50, 84], axis=0).T)]
    two = saved_2l1s(evk, plain.t0)
    np.savez(out / "best.npz", theta=theta, two=two, fspl=fspl, k=k, t0_par=plain.t0, names=names(ev))  # plot()'s inputs
    models = {"FSPL": (fspl, fspl_A), "1L2S": (theta, model_A), "2L1S": (two, binary_A)}
    k2 = error_scale(ev, binary_A(ev, two))
    ev2 = rescale(ev, k2)
    with pool(ev2) as ex:  # the rivals re-refined on the 2L1S's errors, the 2L1S as is: favours the rivals
        x2 = min(ex.map(refine, [theta, *modes]), key=lambda r: r[1])[0]
        f2 = ex.submit(refine_fspl, np.array(fspl)).result()[0]
    models2 = {"FSPL": (f2, fspl_A), "1L2S": (x2, model_A), "2L1S": (two, binary_A)}
    for label, e, ms, kk in (("K at FSPL (headline)", evk, models, k), ("K at 2L1S", ev2, models2, k2)):
        lines += ["", f"## {label}: " + ", ".join(f"{i.name} {v:.4f}" for i, v in zip(ev.instruments, kk))]
        for name, (x, A_of) in ms.items():
            A = A_of(e, x)
            lines.append(f"{name}: chi2 {chi2(e, A):.2f}, BIC {bic(chi2(e, A), len(x), e):.2f} | {per_instrument(e, A)}")
        d = bic(chi2(e, model_A(e, ms['1L2S'][0])), len(theta), e) - bic(chi2_binary(two, e), len(two), e)
        lines.append(f"Delta BIC (1L2S - 2L1S) = {d:+.2f} -> "
                     + ("degenerate (|Delta| <= 10)" if abs(d) <= 10 else "2L1S preferred" if d > 0 else "1L2S preferred"))
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    plot(evk, models, plain.t0, out / "fit_lc.png")


def replot(event):
    """fit_lc.png again from best.npz, no fitting."""
    out = out_dir(event)
    b = np.load(out / "best.npz")
    ev = rescale(with_t0_par(event, float(b["t0_par"])), b["k"])
    models = {"FSPL": (b["fspl"], fspl_A), "1L2S": (b["theta"], model_A), "2L1S": (b["two"], binary_A)}
    plot(ev, models, float(b["t0_par"]), out / "fit_lc.png")


def run_injection(path, seed, null):
    """One synthetic event (the real run's single lens, timestamps, noise) through fit(). The search passes if it
    comes within 1 of the injected truth's own refit -- no parameter tolerance to tune."""
    real, best, t0_par, fsfb, sigma = base_event(path)
    p, ld = as_fspl(best), best[NB:]
    rng = np.random.default_rng(seed)
    t = np.concatenate([i.time for i in real.instruments])
    t = t[np.abs(t - p.t0) < p.tE / 2]
    while True:
        w, lq = 10 ** rng.uniform(-2, 0), rng.uniform(-4, 0)  # R2 = R1 qF^(1/4): roughly a fainter dwarf's radius
        truth = np.array([p.t0, p.u0 * p.tE, p.tE, p.rho * p.tE, p.piE_N, p.piE_E, rng.choice(t), w * rng.choice([1, -1]),
                          p.rho * p.tE * 10 ** (lq / 4), *[lq] * len(bands(real)), *ld])
        A = fspl_A(real, [*p, *ld]) if null else model_A(real, truth)
        F = [flux(i, c, a) for i, c, a in zip(real.instruments, fsfb, A)]
        clean = real._replace(instruments=[i._replace(flux=f, flux_err=s) for i, f, s in zip(real.instruments, F, sigma)])
        d = 0.0 if null else polish(lambda x: chi2_fspl([*x, *ld], clean), p, lambda x: fspl_steps(FSPL(*x)))[1]
        if null or MIN_DCHI2 <= d <= MAX_DCHI2:  # vs an FSPL refit, as inject.py
            break
    syn = clean._replace(instruments=[i._replace(flux=i.flux + i.flux_err * rng.standard_normal(i.flux.size))
                                      for i in clean.instruments])
    out = out_dir(real) / "inject" / f"seed{seed:02d}"
    out.mkdir(parents=True, exist_ok=True)
    ev, _, fspl, k, fits = fit(syn, out)
    x, c = fits[0]
    evk = rescale(ev, k)
    dbic = bic(chi2_fspl(fspl, evk), len(fspl), evk) - bic(chi2_1l2s(x, evk), len(x), evk)
    if null:
        print(f"[inject] seed {seed} null: Delta BIC (FSPL - 1L2S) {dbic:.1f} -> {'FALSE POSITIVE' if dbic > 10 else 'ok'}")
        return
    evt = rescale(with_t0_par(syn, t0_par), k)
    search.EVENT = evt  # steps() reads it
    c_ref = polish(lambda th: objective(th, evt), truth, steps)[1]  # the truth's own refit (session 35)
    print("[inject] truth " + " ".join(f"{n}={v:.5g}" for n, v in zip(names(ev), truth)))
    print("[inject] found " + " ".join(f"{n}={v:.5g}" for n, v in zip(names(ev), x)))
    print(f"[inject] seed {seed}: noise-free Delta chi2 {d:.0f}, Delta BIC (FSPL - 1L2S) {dbic:.1f}, chi2 found {c:.2f} "
          f"vs truth refit {c_ref:.2f} -> {'PASS' if c <= c_ref + 1 else 'MISSED'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--inject", type=int, help="seed of one synthetic 1L2S event instead of the real data")
    ap.add_argument("--null", action="store_true", help="with --inject: no second source")
    ap.add_argument("--no-overlap", action="store_true", help="the two disks must not overlap on the sky -> <short>/no_overlap/")
    ap.add_argument("--replot", action="store_true", help="redraw fit_lc.png from best.npz, no fitting")
    a = ap.parse_args()
    if a.replot:
        replot(load_event(a.config))
    elif a.inject is not None:
        run_injection(a.config, a.inject, a.null)
    else:
        run_real(load_event(a.config))
