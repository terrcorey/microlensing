"""Blind single-lens (FSPL) search (session 35): the layer the 1L2S / 2L2S searches and their K stand on.

    cd slurm && sbatch single_lens.sbatch --config input/<short>.toml                 # real data -> scratch/single_lens/<short>/
    cd slurm && sbatch --array=0-13 single_lens.sbatch --config input/<short>.toml --inject   # the gate, seed = array index

Why: search.fit_fspl() starts every fit at rho = 1e-4 and misses large sources (u0 < rho, the lens crossing the
source): both 1L2S null injections (O-05-BLG169's single lens, t* 0.081 d) stuck at chi2 ~880 vs ~580 for the truth.
Here: starts on a (t_eff = u0 tE, t_star = rho tE) grid in days -- what a high-magnification peak constrains,
whatever tE -- at 0.2 dex, no parallax, all four of (t0, t_eff, tE, t_star) Nelder-Mead'd from each, fs/fb profiled
exactly; the distinct results within DCHI2 of the best each through search.parallax_search() (unchanged), the best
polished. The cells are starts, not fixed values (session 35's first run held t_eff, t_star fixed at 0.1 dex: a 26%
step costs hundreds in chi2 at MDM's precision, so no cell sat near the right basin -- 3 of 14 missed).
Gate (`--inject`): CASES = u0/rho x t*, then O-05-BLG169's own single lens twice (seeds 12, 13); PASS = within 1 of
the truth's own refit. search.fit_fspl() stays as it is until this passes (user, session 35)."""
import argparse
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, "/sharedscratch/gyc1/microlensing")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import median_filter

import search
from event import ld_penalty, load_event, with_t0_par
from inject import base_event, flux
from mcmc_fit import nelder_mead, polish
from search import (FSPL, NB, NF, RHO_MAX, RHO_MIN, as_fspl, chi2_fspl, fspl_A, fspl_steps, ld_steps,
                    parallax_search, pool)
from zoom_utils import save_fig

T_EFF = 10 ** np.arange(-3, np.log10(30) + 0.05, 0.2)  # start values, days
T_STAR = 10 ** np.arange(-3, 0.05, 0.2)  # start values, days; rho is clamped at RHO_MIN, so the fit can reach point source
SAME = 0.05  # dex in both t_eff and t_star: two converged starts closer than this are one solution
TE_STARTS = (3.0, 10.0, 30.0, 100.0)
DCHI2 = 10.0  # the best solution of each finite-source regime this close to the best gets its own parallax search
N_POLISH = 30  # ponytail: distinct grid solutions within DCHI2 polished (seconds each); raise if one regime is ever crowded out
CASES = list(product((0.1, 0.5, 2.0, 10.0), (0.01, 0.05, 0.3)))  # --inject: (u0 / rho, t_star in days)
OUT = Path("scratch/single_lens")


def cell_model(t0, t_eff, tE, t_star):
    return FSPL(t0, t_eff / tE, tE, max(t_star / tE, RHO_MIN), 0.0, 0.0)


def cell_chi2(x, event):
    """No parallax, config LD; rho > RHO_MAX rejected (VBM's ESPL table also reads past its end above rho 100)."""
    return chi2_fspl(cell_model(*x), event) if x[2] > 0 and x[3] / x[2] <= RHO_MAX else np.inf


def cell(task):
    """Pool task: (t0, t_eff, tE, t_star) Nelder-Mead from (t_eff, t_star) = the cell and the best 2 of the t0 x tE
    starts. -> (chi2, x)."""
    te, ts = task
    ev, (t0s,) = search.EVENT, search.CTX
    f = lambda x: cell_chi2(x, ev)
    starts = sorted(([t0, te, tE, ts] for t0, tE in product(t0s, TE_STARTS)), key=f)[:2]
    x, c = min((nelder_mead(f, s, (0.5 * max(te, ts, 0.01), 0.2 * te, 0.3 * s[2], 0.2 * ts), maxfev=1500) for s in starts),
               key=lambda r: r[1])
    return c, x


def distinct(res):
    """Converged (chi2, x), best first, one per SAME-dex box in (|t_eff|, t_star)."""
    out = []
    for c, x in sorted(res, key=lambda r: r[0]):
        p = cell_model(*x)
        key = np.log10([abs(p.u0) * p.tE, p.rho * p.tE])
        if np.isfinite(c) and all(np.any(np.abs(key - k) > SAME) for _, _, k in out):
            out.append((c, p, key))
    return out


def polish_plain(p):
    """Pool task: (t0, u0, tE, rho) restarted Nelder-Mead, no parallax -> (chi2, cell coordinates)."""
    q, c = polish(lambda v: chi2_fspl((*v, 0.0, 0.0), search.EVENT), p[:4], lambda v: fspl_steps(FSPL(*v, 0.0, 0.0))[:4])
    return c, [q[0], q[1] * q[2], q[2], q[3] * q[2]]


def objective(theta, event):
    return chi2_fspl(theta, event) + ld_penalty(event, theta[NF:])


def fit(event):
    """Grid -> minima -> parallax. Returns (plain, fspl, event with parallax offsets at plain.t0, grid dict) --
    search.fit_fspl() + parallax_search() in one, so a caller swaps both at once. Errors as given (not rescaled)."""
    t0s = sorted({float(i.time[np.argmax(median_filter(i.flux, size=5))]) for i in event.instruments})
    tasks = list(product(T_EFF, T_STAR))
    with pool(event, t0s) as ex:
        res = list(ex.map(cell, tasks, chunksize=8))
    c2 = np.array([c for c, _ in res]).reshape(T_EFF.size, T_STAR.size)
    sols = distinct(res)
    for c, _, key in sols[:10]:
        print(f"[single] grid solution t_eff={10 ** key[0]:.4g} t_star={10 ** key[1]:.4g} chi2={c:.2f}")
    with pool(event) as ex:
        polished = sorted(ex.map(polish_plain, [p for c, p, _ in sols if c <= sols[0][0] + DCHI2][:N_POLISH]),
                          key=lambda r: r[0])
    # one parallax search per finite-source regime -- the lens crosses the source (u0 < rho), passes near it (< 10 rho),
    # point-like: the basins parallax_search can't move between. Ranking by chi2 alone spent every slot on one basin
    # and lost O-05-BLG169's point-source one (781.9 with parallax, the old search's).
    best = {}
    for c, x in polished:
        p = cell_model(*x)
        if np.isfinite(c):
            best.setdefault(int(np.digitize(np.log10(abs(p.u0) / p.rho), [0, 1])), (c, p))
    plains = sorted(r for r in best.values() if r[0] <= polished[0][0] + DCHI2)
    for c, p in plains:
        print(f"[single] -> parallax search from chi2={c:.2f} (no parallax) {p}")
    ev = with_t0_par(event, plains[0][1].t0)
    fits = []
    for _, p in plains:
        with pool(ev, p) as ex:
            fits.append((p, parallax_search(ev, p, p, ex)[0]))
    plain, fspl = min(fits, key=lambda r: objective(r[1], ev))
    fspl = polish(lambda th: objective(th, ev), fspl, lambda th: [*fspl_steps(as_fspl(th)), *ld_steps(th, NF)])[0]
    return plain, fspl, ev, dict(t_eff=T_EFF, t_star=T_STAR, chi2=c2, solutions=[k for _, _, k in sols],
                                 plains=[p for _, p in plains])  # best first, one per finite-source regime


def plot_map(grid, path, truth=None, ylabel="log10 t_eff (d)"):
    """Delta chi2 reached from each start cell (the basins), the distinct solutions circled at where they converged,
    the injected truth starred."""
    c2 = grid["chi2"]
    fig, ax = plt.subplots(figsize=(6, 5))
    m = ax.pcolormesh(np.log10(grid["t_star"]), np.log10(grid["t_eff"]), np.log10(1 + c2 - np.nanmin(c2[np.isfinite(c2)])),
                      shading="nearest")
    fig.colorbar(m, label=r"log10(1 + $\Delta\chi^2$) reached from the start")
    for k in grid["solutions"]:
        ax.plot(k[1], k[0], "wo", mfc="none", ms=10)
    if truth is not None:
        ax.plot(np.log10(truth.rho * truth.tE), np.log10(abs(truth.u0) * truth.tE), "r*", ms=12)
    ax.set(xlabel="log10 t_star (d)", ylabel=ylabel)
    fig.tight_layout()
    save_fig(fig, path, dpi=150)
    plt.close(fig)


def injection(path, seed):
    """Synthetic FSPL on the real run's footing (inject.base_event: timestamps, fs/fb, noise): its single lens with
    (u0, rho) from CASES[seed], or as is for seed >= len(CASES). -> (event, truth vector)."""
    real, best, _, fsfb, sigma = base_event(path)
    p = as_fspl(best)
    if seed < len(CASES):
        r, ts = CASES[seed]
        p = p._replace(u0=np.sign(p.u0) * r * ts / p.tE, rho=ts / p.tE)
    truth = np.array([*p, *best[NB:]])
    rng = np.random.default_rng(seed)
    return real._replace(instruments=[i._replace(flux=flux(i, c, a) + s * rng.standard_normal(a.size), flux_err=s)
                                      for i, c, a, s in zip(real.instruments, fsfb, fspl_A(real, truth), sigma)]), truth


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--inject", type=int, help="seed: CASES[seed], or O-05-BLG169's own single lens past them")
    a = ap.parse_args()
    if a.inject is None:
        ev = load_event(a.config)
        plain, fspl, ev, grid = fit(ev)
        print(f"[single] best: chi2+prior={objective(fspl, ev):.2f} " + " ".join(f"{v:.6g}" for v in fspl))
        (OUT / ev.short_name).mkdir(parents=True, exist_ok=True)
        plot_map(grid, OUT / ev.short_name / "map.png")
    else:
        syn, truth = injection(a.config, a.inject)
        steps = lambda x: [*fspl_steps(as_fspl(x)), *ld_steps(x, NF)]
        ref = polish(lambda x: objective(x, syn), truth, steps)[1]
        plain, fspl, ev, grid = fit(syn)
        found, t, f = objective(fspl, ev), as_fspl(truth), as_fspl(fspl)
        (OUT / syn.short_name).mkdir(parents=True, exist_ok=True)
        plot_map(grid, OUT / syn.short_name / f"inj{a.inject:02d}_map.png", truth=t)
        print(f"[inject] seed {a.inject}: truth u0/rho={abs(t.u0) / t.rho:.3g} t_star={t.rho * t.tE:.4g} t_eff={t.u0 * t.tE:.4g} "
              f"tE={t.tE:.4g} | found u0/rho={abs(f.u0) / f.rho:.3g} t_star={f.rho * f.tE:.4g} t_eff={f.u0 * f.tE:.4g} "
              f"tE={f.tE:.4g} | chi2+prior found {found:.2f} vs truth refit {ref:.2f} -> {'PASS' if found <= ref + 1 else 'MISSED'}")
