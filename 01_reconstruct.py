"""Step 1. Reconstruct pseudo-individual-patient overall survival data (Guyot-type inversion).

Input : data/source_curves.csv        digitized Kaplan-Meier coordinates (16 arms)
        data/risk_tables.csv          published numbers at risk
        data/published_arm_level.csv  published patients, deaths and landmark percentages
Output: data/pseudo_ipd.csv           one row per reconstructed patient
        results/reconstruction_log.csv

Method. Within each risk-table interval the number of censored patients is the value that reproduces the next
published number at risk. Censoring times follow u**k within the interval, where u is evenly spaced on (0, 1).
The exponent k is 1 unless the published total number of deaths is not reproduced; then the k closest to 1
(log scale, 0.5 to 2) that gives the smallest difference from the published total is used. If one published death
is still missing, it cannot be seen on the curve, and one censored patient is recoded as a death: a patient still at
risk at the end of the published risk table when there is one, otherwise the patient censored after 48 months with
the largest risk set. This does not change any estimate through 36 months.
A curve step digitized within a small tolerance (0, 0.05, 0.1 or 0.15 months) after a risk-table time is assigned to the
interval ending at that time; per arm, the tolerance with the smallest mean distance between the reconstructed and the
source curve through 36 months is used, among those that reproduce every reported percentage within 0.35 points.
Finally, an event digitized within 0.6 months after a reported landmark is assigned to the landmark time when this
improves agreement with the reported percentage and keeps the risk table (events within 0.6 months before it are moved to just after it when
that improves agreement). A risk table is reproduced when every published number
lies between the numbers at risk just after and just before the grid time (they differ only if an event falls on it).
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent
TRIALS = ["NRG-GY018", "RUBY Part 1", "AtTEnd", "DUO-E"]


def km(time, event):
    u = np.sort(np.unique(time[event == 1]))
    n = np.array([(time >= x).sum() for x in u]); d = np.array([((time == x) & (event == 1)).sum() for x in u])
    return u, np.cumprod(1 - d / n), n, d


def surv_at(time, event, h):
    u, s, _, _ = km(time, event); m = u <= h + 1e-9
    return s[m][-1] if m.any() else 1.0


def invert(t, S, grid, N, k, tol):
    """Return event and censoring times for one arm. A step digitized within `tol` months after a grid time belongs to the
    interval that ends there (and is dated to the grid time)."""
    ev, ce, level = [], [], 1.0
    for i in range(len(grid) - 1):
        a, b = grid[i], grid[i + 1]
        m = ((t > a + tol + 1e-6) if i else (t >= 0)) & (t <= b + tol)
        tt, ss = np.minimum(t[m], b), S[m]
        cpos = lambda c: a + (b - a) * ((np.arange(c) + .5) / max(c, 1)) ** k

        def run(c):
            ct, lev, dd, D = cpos(c), level, [], 0
            for x, s in zip(tt, ss):
                n = N[i] - D - (ct < x).sum()
                if n <= 0: break
                d = int(round(n * (1 - s / lev)))
                if d > 0: dd += [x] * d; D += d; lev *= 1 - d / n
            return dd, ct
        best = min((abs(N[i] - len(run(c)[0]) - c - N[i + 1]), c) for c in range(N[i] - N[i + 1] + 1))
        dd, ct = run(best[1])
        if best[0]:
            c2 = N[i] - N[i + 1] - len(dd)
            if c2 >= 0: ct = cpos(c2)
            else: dd, ct = dd[:N[i] - N[i + 1]], np.array([])
        ev += dd; ce += list(ct)
        for x in np.unique(dd):
            n = N[i] - (np.array(dd) < x).sum() - (np.asarray(ct) < x).sum(); level *= 1 - dd.count(x) / n
    ce += [grid[-1] + .1] * N[-1]
    return np.array(ev + ce), np.array([1] * len(ev) + [0] * len(ce))


def risk_ok(time, grid, N):
    return all((time > g).sum() <= n <= (time >= g).sum() for g, n in zip(grid, N))


def align(time, event, landmarks, grid, N, tol=.6):
    """Snap single events next to a reported landmark when that reduces the deviation from the reported percentage."""
    time = time.copy(); moved = 0
    for h, target in landmarks.items():
        for _ in range(4):
            dev = abs(100 * surv_at(time, event, h) - target); best = None
            for new, sel in ((h, (time > h) & (time <= h + tol)), (h + .01, (time <= h) & (time > h - tol))):
                j = np.where(sel & (event == 1))[0]
                if not len(j): continue
                j = j[np.argmin(abs(time[j] - h))]; t2 = time.copy(); t2[j] = new
                e = abs(100 * surv_at(t2, event, h) - target)
                if not risk_ok(t2, grid, N): continue
                if e < dev - 1e-6 and (best is None or e < best[0]): best = (e, t2)
            if best is None: break
            time = best[1]; moved += 1
    return time, moved


def main():
    (ROOT / "results").mkdir(exist_ok=True)
    cur = pd.read_csv(ROOT / "data/source_curves.csv"); rk = pd.read_csv(ROOT / "data/risk_tables.csv")
    pub = pd.read_csv(ROOT / "data/published_arm_level.csv")
    out, log = [], []
    for p in pub.itertuples():
        q = lambda d: d[(d.trial == p.trial) & (d.population == p.population) & (d.arm == p.arm)]
        c, r = q(cur), q(rk); t, S = c.time_months.values, c.survival.values
        grid, N = r.time_months.values, r.n_at_risk.values.astype(int)
        lm = {h: getattr(p, f"os{h}") for h in (12, 24, 36) if not np.isnan(getattr(p, f"os{h}"))}
        def search(tol):
            cand = []
            for step in range(21):                   # search outwards from k = 1
                for sign in ((1,) if step == 0 else (1, -1)):
                    k = np.exp(sign * step * np.log(2) / 20); tm, ev = invert(t, S, grid, N, k, tol)
                    cand.append((abs(int(ev.sum()) - p.deaths), step, k, tm, ev))
                if min(x[0] for x in cand) == 0: break
            return min(cand, key=lambda x: x[:2])
        def distance(tm, ev):
            u, s, _, _ = km(tm, ev); m = t <= 36; return np.abs(np.r_[1, s][np.searchsorted(u, t[m], side="right")] - S[m]).mean()
        fits = []
        for tol in (0, .05, .1, .15):
            x = search(tol); t2, _ = align(x[3], x[4], lm, grid, N); worst = max(abs(100 * surv_at(t2, x[4], h) - v) for h, v in lm.items())
            fits.append((x[0], worst > .35, round(distance(x[3], x[4]), 5), tol, x))
        tol, (_, _, k, tm, ev) = min(fits, key=lambda x: x[:4])[3:]; recoded = p.deaths - int(ev.sum())
        if recoded == 1:
            late = np.where((ev == 0) & (tm > grid[-1]))[0]
            j = late[0] if len(late) else min(np.where((ev == 0) & (tm > 48))[0], key=lambda q: tm[q])
            ev[j] = 1
        tm, moved = align(tm, ev, lm, grid, N)
        o = np.lexsort((1 - ev, tm)); tm, ev = tm[o], ev[o]
        assert len(tm) == p.n
        ok = risk_ok(tm, grid, N)
        u, s, _, _ = km(tm, ev)
        log.append(dict(trial=p.trial, population=p.population, arm=p.arm, n=p.n, deaths_published=p.deaths, deaths_reconstructed=int(ev.sum()),
                        censoring_exponent=round(k, 3), boundary_tolerance=tol, mean_distance_pp=round(100 * distance(tm, ev), 3), events_aligned=moved, deaths_recoded=recoded, risk_table_reproduced=ok,
                        median=round(u[s <= .5][0], 2) if (s <= .5).any() else np.nan,
                        **{f"dev{h}": round(100 * surv_at(tm, ev, h) - v, 3) for h, v in lm.items()}))
        out.append(pd.DataFrame(dict(trial=p.trial, population=p.population, arm=p.arm, patient=np.arange(1, p.n + 1), time_months=tm.round(5), event=ev)))
    pd.concat(out).to_csv(ROOT / "data/pseudo_ipd.csv", index=False)
    log = pd.DataFrame(log); log.to_csv(ROOT / "results/reconstruction_log.csv", index=False)
    print(log.to_string())


if __name__ == "__main__":
    main()
