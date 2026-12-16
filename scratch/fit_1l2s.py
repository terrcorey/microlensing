"""1L2S (one lens, two static sources, no planet) vs FSPL and the saved 2L1S, for any input/*.toml (session 34).

    cd slurm && sbatch 1l2s.sbatch --config input/O-05-BLG169-fineq.toml               # real data -> scratch/1l2s/<short>/
    cd slurm && sbatch --array=0-7 1l2s.sbatch --config input/<short>.toml --inject    # synthetic 1L2S, seed = array index
    cd slurm && sbatch --array=8-9 1l2s.sbatch --config input/<short>.toml --null --inject   # synthetic FSPL

Model: F = fs * A + fb, A = (A1 + qF A2) / (1 + qF) -- fs is both sources' flux, so event.py's profiling applies
unchanged. Shared tE, piE and LD; own t0, u0, radius per source; one flux ratio qF per band. Static: no orbital motion.
Fit vector (also the MCMC coordinates, priors flat in them): FIELDS (t_eff = u0 tE, t_star = rho tE, days), log10 qF
per band, LD per free band. Source 1 is the brighter (qF <= 1).
Blind: source 2's (t0_2, t_eff_2, qF) is scanned over every observed epoch within 2 tE of the peak, then refined all
free. Scored on search.py's footing: K at the parallax FSPL (headline), K at 2L1S (1L2S and FSPL re-refined, the 2L1S not)."""
import argparse
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, "/sharedscratch/gyc1/microlensing")
import emcee
import matplotlib.pyplot as plt
import numpy as np

import search
from event import (chi2, error_scale, flux_residuals, ld_penalty, load_event, profile_flux, rescale, to_magnification,
                   with_ld, with_t0_par)
from inject import MIN_DCHI2, base_event, flux
from lc_models import ZERO_POINT_MAG, fspl_magnification, magnification, trajectory
from mcmc_fit import polish, save_corner
from search import (FSPL, NB, NF, PIE_MAX, RHO_MAX, RHO_MIN, T_STAR, as_fspl, bic, binary_A, chi2_binary, chi2_fspl,
                    fit_fspl, fspl_A, fspl_steps, ld_ok, ld_start, on_grid, parallax_search, param_dir, peak_window, pool,
                    reference, refine_fspl)
from zoom_utils import find_zoom_window, save_fig

FIELDS = ("t0", "t_eff", "tE", "t_star", "piE_N", "piE_E", "t0_2", "t_eff_2", "t_star_2")
N = len(FIELDS)
LOG_QF_MIN, TE_MAX, U0_MAX = -5.0, 1000.0, 5.0  # keep the MCMC prior proper
W_MIN, N_W = 0.005, 14  # scan widths (d): from ~1/5 of a bulge dwarf's t_star up to tE
LOG_QF = np.arange(-4, 0.1, 0.5)
MODE_DCHI2, N_MODES = 10.0, 8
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


def scan(task):
    """Pool task: primary k of CTX fixed, point-source source 2 of width t_eff_2 = w at every observed epoch (w/2
    spacing) x LOG_QF. -> fit vectors at the best 2 epochs > 2w apart."""
    k, w = task
    ev, p1 = search.EVENT, search.CTX[k]
    p = as_fspl(p1)
    A1 = fspl_A(ev, p1)
    t = np.concatenate([i.time for i in ev.instruments])
    t2s = np.unique(np.round(t[np.abs(t - p.t0) <= 2 * p.tE] / (w / 2))) * w / 2
    cells = []
    for t2 in t2s:
        A2 = [magnification(trajectory(i.time, t2, w / p.tE, p.tE, p.piE_N, p.piE_E, i.dsN, i.dsE)) for i in ev.instruments]
        cells.append(min((chi2(ev, [(a + 10 ** lq * b) / (1 + 10 ** lq) for a, b in zip(A1, A2)]), t2, lq) for lq in LOG_QF))
    cells.sort()
    picks = [cells[0], *[c for c in cells if abs(c[1] - cells[0][1]) > 2 * w][:1]]
    return [[p.t0, p.u0 * p.tE, p.tE, max(p.rho * p.tE, T_STAR), p.piE_N, p.piE_E, t2, w, w / 2, *[lq] * len(bands(ev)),
             *ld_start(ev)] for c, t2, lq in picks if np.isfinite(c)]


def fit(event):
    """Blind FSPL, K, 1L2S scan + refinement -> (event at t0_par, plain, fspl, K, [(theta, objective)] best first)."""
    plain, quick, ev = fit_fspl(event)
    with pool(ev, plain) as ex:
        fspl, _ = parallax_search(ev, plain, quick, ex)
    k = error_scale(ev, fspl_A(ev, fspl))
    evk = rescale(ev, k)
    p = as_fspl(fspl)  # self-check: two identical sources are one source, whatever qF
    one = [p.t0, p.u0 * p.tE, p.tE, p.rho * p.tE, p.piE_N, p.piE_E]
    same = [*one, one[0], one[1], one[3], *[-1.0] * len(bands(ev)), *fspl[NF:]]
    assert p.tE > TE_MAX or np.isclose(chi2_1l2s(same, evk), chi2_fspl(fspl, evk), rtol=1e-6), "1L2S != FSPL for equal sources"
    with pool(evk, plain, fspl) as ex:
        tasks = product(range(2), np.geomspace(W_MIN, plain.tE, N_W))
        starts = [np.array(x) * s for xs in ex.map(scan, tasks) for x in xs
                  for s in (np.array([1, a, 1, 1, 1, 1, 1, b] + [1] * (len(x) - 8)) for a in (1, -1) for b in (1, -1))]
        print(f"[1l2s] {len(starts)} starts")
        fits = sorted(ex.map(refine, starts), key=lambda r: r[1])
    for x, c in fits[:10]:
        print(f"[1l2s] chi2+prior={c:.2f} " + " ".join(f"{n}={v:.5g}" for n, v in zip(names(ev), x)))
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


def plot(event, models, theta, t0_par, path):
    """Reference-instrument magnitudes as search.plot_fit(): top = data aligned by the 1L2S + every model; one
    residual row per model, aligned by that model. Left: the event; right: the FSPL's peak +- 1 FWHM."""
    kr = reference(event)
    ref = event.instruments[kr]
    mag = lambda F: ZERO_POINT_MAG - 2.5 * np.log10(np.where(F > 0, F, np.nan))
    zoom = find_zoom_window(ref.time, ref.flux, ref.flux_err)
    windows = (zoom, peak_window(event, ref, models["FSPL"][0], t0_par, zoom))
    fig, axes = plt.subplots(4, 2, figsize=(15, 14), sharex="col", height_ratios=[3, 1, 1, 1])
    for row, (name, (x, A_of)) in enumerate(models.items(), 1):
        A = A_of(event, x)
        c = profile_flux(ref, A[kr])[0]
        for col, win in enumerate(windows):
            tg = np.linspace(*win, 2000)
            o = on_grid(event, ref, tg, t0_par).instruments[0]  # every instrument, so split() still sees every band
            g = event._replace(instruments=[i._replace(time=tg, dsN=o.dsN, dsE=o.dsE) for i in event.instruments])
            axes[0, col].plot(tg, mag(flux(ref, c, A_of(g, x)[kr])), ("r--", "b-", "k:")[row - 1], lw=1.2, label=name, zorder=3)
            for n, (i, Ai) in enumerate(zip(event.instruments, A)):
                m = (i.time >= win[0]) & (i.time <= win[1])
                Ad, Ae = to_magnification(i, Ai)
                F, e = flux(ref, c, Ad)[m], 1.0857 * np.abs(c[0] * Ae / flux(ref, c, Ad))[m]
                kw = dict(fmt=".", ms=3, elinewidth=0.5, color=f"C{n}")
                axes[row, col].errorbar(i.time[m], mag(F) - mag(flux(ref, c, Ai))[m], e, **kw)
                if name == "1L2S":
                    axes[0, col].errorbar(i.time[m], mag(F), e, label=f"{i.name} ({i.band})", **kw)
            axes[row, col].axhline(0, color="k", lw=0.8)
            if name == "1L2S":
                a, _, q = sources(g, theta)[kr]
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
        axes[3, col].set(xlabel="HJD - 2450000", xlim=win)
        axes[3, col].ticklabel_format(axis="x", useOffset=False)
    fig.tight_layout()
    save_fig(fig, path, dpi=200)
    plt.close(fig)


def run_real(event):
    out = Path("scratch/1l2s") / event.short_name
    out.mkdir(parents=True, exist_ok=True)
    ev, plain, fspl, k, fits = fit(event)
    evk = rescale(ev, k)
    np.savez(out / "refined.npz", theta=[x for x, _ in fits], chi2=[c for _, c in fits], names=names(ev), fspl=fspl, k=k,
             t0_par=plain.t0)
    modes = distinct(fits)
    with pool(evk) as ex:
        chains = list(ex.map(sample, modes))
        tops = [c.reshape(-1, c.shape[2])[np.argmax(lp)] for c, lp, _, _ in chains]
        theta, _ = min([*ex.map(refine, tops), fits[0]], key=lambda r: r[1])
    lines = [f"# {event.short_name}: 1L2S (static sources) vs FSPL and the saved 2L1S", f"t0_par = {plain.t0}", "",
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
    plot(evk, models, theta, plain.t0, out / "fit_lc.png")


def run_injection(path, seed, null):
    """One synthetic event (the real run's single lens, timestamps, noise) through fit(). The search passes if it
    reaches the injected truth's own chi2 -- no parameter tolerance to tune."""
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
    ev, _, fspl, k, fits = fit(syn)
    x, c = fits[0]
    evk = rescale(ev, k)
    dbic = bic(chi2_fspl(fspl, evk), len(fspl), evk) - bic(chi2_1l2s(x, evk), len(x), evk)
    if null:
        print(f"[inject] seed {seed} null: Delta BIC (FSPL - 1L2S) {dbic:.1f} -> {'FALSE POSITIVE' if dbic > 10 else 'ok'}")
        return
    c_true = objective(truth, rescale(with_t0_par(syn, t0_par), k))
    print("[inject] truth " + " ".join(f"{n}={v:.5g}" for n, v in zip(names(ev), truth)))
    print(f"[inject] seed {seed}: noise-free Delta chi2 {d:.0f}, Delta BIC (FSPL - 1L2S) {dbic:.1f}, chi2 found {c:.2f} "
          f"vs truth {c_true:.2f} -> {'PASS' if c <= c_true else 'MISSED'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--inject", type=int, help="seed of one synthetic 1L2S event instead of the real data")
    ap.add_argument("--null", action="store_true", help="with --inject: no second source")
    a = ap.parse_args()
    run_injection(a.config, a.inject, a.null) if a.inject is not None else run_real(load_event(a.config))
