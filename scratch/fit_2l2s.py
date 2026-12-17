"""2L2S (planet + static second source) vs 2L1S and 1L2S on one event (session 34). Needs fit_1l2s.py's best.npz.

    cd slurm && sbatch 2l2s.sbatch --config input/O-05-BLG169-fineq.toml    # -> scratch/2l2s/<short>/
    python3 scratch/fit_2l2s.py --config input/<short>.toml --replot         # fit_lc.png only (debug srun, ~minutes)

Fit vector: (log10 s, log10 q, alpha) + fit_1l2s.py's whole vector; both sources cross the same lens. Not a blind
search: both simpler models are its limits (qF -> 0: 2L1S, q -> 0: 1L2S), so it starts from each saved 2L1S mode + a
scan for source 2, and from the best 1L2S + a scan for the planet. Its chi2 is an upper limit, as any local search's."""
import argparse
import sys
from concurrent.futures import as_completed
from itertools import product
from pathlib import Path

sys.path.insert(0, "/sharedscratch/gyc1/microlensing")
import numpy as np
from scipy.optimize import least_squares

import fit_1l2s as two_src
import search
from event import chi2, error_scale, flux_residuals, ld_penalty, load_event, rescale, with_ld, with_t0_par
from fit_1l2s import bands, chi2_1l2s, names, per_instrument, split
from ld_test import wave
from lc_models import binary_magnification_vbm, binary_trajectory
from mcmc_fit import nelder_mead, polish
from search import NB, RHO_MIN, TE_FACTOR, as_binary, axis, bic, binary_A, chi2_binary, fspl_A, in_range, param_dir, pool

LENS = ("log_s", "log_q", "alpha")
W_MIN, N_W = 0.005, 14  # scan_source() widths (d); parked (session 35): rebuild on fit_1l2s's grid once that is validated
LOG_QF = np.arange(-4, 0.1, 0.5)
N_POLISH = 8


def model_A(event, th):
    (ls, lq, alpha), ((t0, te, tE, ts, pN, pE, t02, te2, ts2), lf, ld) = th[:3], split(th[3:], event)
    out = []
    for i in with_ld(event, ld).instruments:
        a, b = (binary_magnification_vbm(binary_trajectory(i.time, t, e / tE, tE, alpha, pN, pE, i.dsN, i.dsE),
                                         10 ** ls, 10 ** lq, r / tE, i.ld) for t, e, r in ((t0, te, ts), (t02, te2, ts2)))
        out.append((a + 10 ** lf[i.band] * b) / (1 + 10 ** lf[i.band]))
    return out


def resid(th, event):
    """Standardized residuals + the LD prior's, or None outside the bounds (chi2_1l2s's, ~1 ms, + chi2_binary's)."""
    if (not np.all(np.isfinite(th)) or th[5] > event.tE_max or th[1] > 0 or not in_range(10 ** th[0], event.grid["log_s"])
            or not in_range(10 ** th[1], event.grid["log_q"]) or not np.isfinite(chi2_1l2s(th[3:], event))):
        return None
    r = flux_residuals(event, model_A(event, th))
    ld = split(th[3:], event)[2]
    return np.concatenate([r, [(a - m) / s for (_, m, s), a in zip(event.ld_prior, ld)]]) if np.all(np.isfinite(r)) else None


def objective(th, event):
    r = resid(th, event)
    return np.inf if r is None else float(r @ r)


def steps(th):
    return np.array([0.005, 0.05, 0.02, *two_src.steps(th[3:])])


def scan_source(task):
    """Pool task: saved 2L1S fixed, point-source source 2 at every observed epoch x LOG_QF -> its best start."""
    best, w, sign = task
    ev, p = search.EVENT, as_binary(best)
    A1 = binary_A(ev, best)
    t = np.concatenate([i.time for i in ev.instruments])
    top = (np.inf, 0.0, 0.0)
    for t2 in np.unique(np.round(t[np.abs(t - p.t0) <= 2 * p.tE] / (w / 2))) * w / 2:
        A2 = [binary_magnification_vbm(binary_trajectory(i.time, t2, sign * w / p.tE, p.tE, p.alpha, p.piE_N, p.piE_E,
                                                         i.dsN, i.dsE), p.s, p.q, 0, i.ld) for i in ev.instruments]
        top = min(top, *((chi2(ev, [(a + 10 ** q * b) / (1 + 10 ** q) for a, b in zip(A1, A2)]), t2, q) for q in LOG_QF))
    return top[0], np.array([np.log10(p.s), np.log10(p.q), p.alpha, p.t0, p.u0 * p.tE, p.tE, max(p.rho, 2 * RHO_MIN) * p.tE,
                             p.piE_N, p.piE_E, top[1], sign * w, w / 2, *[top[2]] * len(bands(ev)), *best[NB:]])


def scan_planet(th):
    return objective(th, search.EVENT), th


def descend(th):
    """Pool task: bounded-step least squares (as search.lm), then one short Nelder-Mead."""
    ev, st = search.EVENT, steps(th)

    def res(x):
        r = resid(x, ev)
        return np.full(sum(i.time.size for i in ev.instruments) + len(ev.ld_prior), 1e3) if r is None else r
    x = least_squares(res, th, x_scale=st, diff_step=0.01 * st / np.maximum(1, np.abs(th)), max_nfev=40).x
    x = min(x, th, key=lambda v: objective(v, ev))
    return nelder_mead(lambda v: objective(v, ev), x, steps(x), maxfev=2000)


def finish(task):
    k, x = task  # CTX = the event on each error scaling
    return k, *polish(lambda v: objective(v, search.CTX[k]), x, steps)


def plot_fit(ev):
    """fit_lc.png: every model on fit_1l2s.plot()'s footing (K at FSPL), data aligned by the 2L2S, caustics in the inset."""
    b, b2 = (np.load(Path(d) / ev.short_name / "best.npz") for d in ("scratch/1l2s", "scratch/2l2s"))
    e = rescale(with_t0_par(ev, float(b2["t0_par"])), b2["k"])
    models = {"FSPL": (b["fspl"], fspl_A), "1L2S": (b["theta"], two_src.model_A), "2L1S": (b["two"], binary_A),
              "2L2S": (b2["theta"], model_A)}
    two_src.plot(e, models, float(b2["t0_par"]), Path("scratch/2l2s") / ev.short_name / "fit_lc.png", main="2L2S",
                 inset=lambda ax, e, th, t0: two_src.plot_source_plane(ax, e, th[3:], t0, lens=th[:3]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--replot", action="store_true", help="redraw fit_lc.png from best.npz, no fitting")
    a = ap.parse_args()
    ev = load_event(a.config)
    if a.replot:
        plot_fit(ev)
        sys.exit()
    out = Path("scratch/2l2s") / ev.short_name
    out.mkdir(parents=True, exist_ok=True)
    b = np.load(Path("scratch/1l2s") / ev.short_name / "best.npz")
    res = Path("results") / ev.short_name
    ev = with_t0_par(ev, float(b["t0_par"]))._replace(tE_max=TE_FACTOR * float(np.load(res / "refined.npz")["plain"][2]))
    k2 = error_scale(ev, binary_A(ev, b["two"]))
    evs = rescale(ev, b["k"]), rescale(ev, k2)
    p = as_binary(b["two"])  # self-check: two identical sources are one, whatever qF
    one = [p.t0, p.u0 * p.tE, p.rho * p.tE]
    same = [np.log10(p.s), np.log10(p.q), p.alpha, *one[:2], p.tE, one[2], p.piE_N, p.piE_E, *one, *[-1.0] * len(bands(ev)),
            *b["two"][NB:]]
    assert np.isclose(chi2(evs[0], model_A(evs[0], same)), chi2_binary(b["two"], evs[0]), rtol=1e-4), "2L2S != 2L1S for equal sources"
    modes = []
    for f in sorted(param_dir(res).glob("mcmc_mode*_chain.npz")):
        d = np.load(f)
        modes.append(d["chain"][np.unravel_index(np.argmax(d["log_prob"]), d["log_prob"].shape)])
    with pool(evs[0], *evs) as ex:
        src = list(ex.map(scan_source, product(modes, np.geomspace(W_MIN, p.tE, N_W), (1, -1))))
        per = len(src) // len(modes)
        starts = [x for m in range(len(modes)) for _, x in sorted(src[m * per:(m + 1) * per], key=lambda r: r[0])[:3]]
        g = ev.grid["log_s"], ev.grid["log_q"]
        lenses = product(axis([g[0][0], g[0][1], 0.1]), np.arange(g[1][0], -1.5), np.arange(0, 2 * np.pi, np.pi / 6))
        planets = sorted(ex.map(scan_planet, [np.array([*l, *b["theta"]]) for l in lenses]), key=lambda r: r[0])
        n_src = len(starts)
        starts += [x for c, x in planets[:15] if np.isfinite(c)]
        print(f"[2l2s] {n_src} starts from 2L1S modes, {len(starts) - n_src} from the 1L2S (best scan {planets[0][0]:.1f})")
        fits = []
        futs = {ex.submit(descend, x): "2L1S" if n < n_src else "1L2S" for n, x in enumerate(starts)}
        for fu in as_completed(futs):  # saved as they land: a killed job keeps them
            fits.append((*fu.result(), futs[fu]))
            fits.sort(key=lambda r: r[1])
            np.savez(out / "refined.npz", theta=[f[0] for f in fits], chi2=[f[1] for f in fits], family=[f[2] for f in fits])
            print(f"[2l2s] {len(fits)}/{len(starts)} chi2+prior best {fits[0][1]:.2f} ({fits[0][2]} start)")
        done = list(ex.map(finish, [(k, f[0]) for k in (0, 1) for f in fits[:N_POLISH]]))
    best = [min((d for d in done if d[0] == k), key=lambda d: d[2])[1] for k in (0, 1)]
    np.savez(out / "best.npz", theta=best[0], theta_k2=best[1], k=b["k"], k2=k2, t0_par=b["t0_par"])
    lines = [f"# {ev.short_name}: 2L2S (static sources) vs the simpler models", "",
             *(f"{n} = {v:.10g}" for n, v in zip([*LENS, *names(ev)], best[0]))]
    for label, e, th in zip(("K at FSPL (headline)", "K at 2L1S (the simpler models not re-refined: favours the 2L2S)"), evs, best):
        lines += ["", f"## {label}"]
        for name, A, n in (("FSPL", fspl_A(e, b["fspl"]), len(b["fspl"])), ("1L2S", two_src.model_A(e, b["theta"]), len(b["theta"])),
                           ("2L1S", binary_A(e, b["two"]), len(b["two"])), ("2L2S", model_A(e, th), len(th))):
            night = flux_residuals(e, A)[np.concatenate([(i.time < i.time[0] + 0.5) if i.name == "MDM" else np.zeros(i.time.size, bool)
                                                         for i in e.instruments])]
            lines.append(f"{name}: k {n}, chi2 {chi2(e, A):.2f}, BIC {bic(chi2(e, A), n, e):.2f} | {per_instrument(e, A)}"
                         + (" | MDM night 1 runs z {:+.2f}, lag-1 {:+.2f}".format(*wave(night)) if night.size else ""))
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    plot_fit(ev)
