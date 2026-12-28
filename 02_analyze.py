"""Step 2. All meta-analyses and reconstructed-data analyses. Writes results/results.json and one CSV per analysis."""
from pathlib import Path
import json
import numpy as np, pandas as pd
from scipy import stats, optimize
from statsmodels.duration.hazard_regression import PHReg

ROOT = Path(__file__).resolve().parent; RES = ROOT / "results"
RES.mkdir(exist_ok=True)
TR = ["NRG-GY018", "RUBY Part 1", "AtTEnd", "DUO-E"]; POP = ["dMMR", "pMMR"]; H = [12, 18, 24, 30, 36]
SETS = {"All four trials": TR, "Excluding AtTEnd": ["NRG-GY018", "RUBY Part 1", "DUO-E"], "Excluding NRG-GY018": TR[1:],
        "Excluding RUBY Part 1": ["NRG-GY018", "AtTEnd", "DUO-E"], "Excluding DUO-E": TR[:3], "PD-1 trials": TR[:2], "PD-L1 trials": TR[2:]}
Z = 1.96
out = {}


def save(name, rows):
    d = pd.DataFrame(rows); d.to_csv(RES / f"{name}.csv", index=False); out[name] = json.loads(d.to_json(orient="records", double_precision=10)); return d


# ---------------------------------------------------------------- aggregate-data meta-analysis
def tau2_reml(y, v):
    def nll(t):
        w = 1 / (v + t); m = (w * y).sum() / w.sum(); return .5 * (np.log(v + t).sum() + np.log(w.sum()) + (w * (y - m) ** 2).sum())
    r = optimize.minimize_scalar(nll, bounds=(0, 4), method="bounded", options=dict(xatol=1e-11)); return 0. if nll(0) <= r.fun + 1e-10 else r.x


def tau2_dl(y, v):
    w = 1 / v; m = (w * y).sum() / w.sum(); q = (w * (y - m) ** 2).sum(); return max(0, (q - len(y) + 1) / (w.sum() - (w ** 2).sum() / w.sum()))


def tau2_pm(y, v):
    f = lambda t: ((y - ((y / (v + t)).sum() / (1 / (v + t)).sum())) ** 2 / (v + t)).sum() - (len(y) - 1)
    return 0. if f(0) <= 0 else optimize.brentq(f, 0, 50)


def pool(y, v, tau="reml", hk=True):
    y, v = np.asarray(y, float), np.asarray(v, float); k = len(y)
    t2 = dict(reml=tau2_reml, dl=tau2_dl, pm=tau2_pm, ce=lambda a, b: 0.)[tau](y, v)
    w = 1 / (v + t2); m = (w * y).sum() / w.sum(); se = w.sum() ** -.5
    if hk: se *= np.sqrt(max(1, (w * (y - m) ** 2).sum() / (k - 1))); c = stats.t.ppf(.975, k - 1); p = 2 * stats.t.sf(abs(m) / se, k - 1)
    else: c = Z; p = 2 * stats.norm.sf(abs(m) / se)
    w0 = 1 / v; m0 = (w0 * y).sum() / w0.sum(); q = (w0 * (y - m0) ** 2).sum()
    return dict(k=k, est=m, lcl=m - c * se, ucl=m + c * se, p=p, se=se, tau2=t2, i2=max(0, (q - k + 1) / q) * 100 if q > 0 else 0., q=q, pq=stats.chi2.sf(q, k - 1), w=100 * w / w.sum())


hr = pd.read_csv(ROOT / "data/published_hr.csv"); oth = pd.read_csv(ROOT / "data/other_published_hr.csv")
L = lambda d: (np.log(d.hr.values), (np.log(d.ucl.values / d.lcl.values) / 3.92) ** 2)
def pick(p, ts): return hr[(hr.population == p)].set_index("trial").loc[ts].reset_index()
def ex(r): return dict(hr=np.exp(r["est"]), lcl=np.exp(r["lcl"]), ucl=np.exp(r["ucl"]), **{k: r[k] for k in ("k", "p", "tau2", "i2", "q", "pq")})
rows = []
for p in POP:
    y, v = L(pick(p, TR))
    for lab, tau, hk in (("REML + modified HK", "reml", True), ("REML + Wald", "reml", False), ("DL + Wald", "dl", False), ("PM + modified HK", "pm", True), ("Common effect + Wald", "ce", False)):
        rows.append(dict(population=p, model=lab, **ex(pool(y, v, tau, hk))))
save("hr_models", rows)
rows = []
for p in POP:
    for s, ts in SETS.items():
        y, v = L(pick(p, ts)); a, b = ex(pool(y, v)), ex(pool(y, v, hk=False)); rows.append(dict(population=p, set=s, **a, wald_lcl=b["lcl"], wald_ucl=b["ucl"], wald_p=b["p"]))
save("hr_sets", rows)
save("hr_weights", [dict(population=p, trial=t, weight=w) for p in POP for t, w in zip(TR, pool(*L(pick(p, TR)))["w"])])
rows = []
for p in POP:
    for an in ("MITO published", "MITO re-estimated"):
        x = oth[(oth.analysis == an) & (oth.population == p)]
        for lab, ts in (("four phase III + MITO END-3", TR), ("PD-L1 trials + MITO END-3", TR[2:])):
            rows.append(dict(population=p, analysis=an, set=lab, **ex(pool(*L(pd.concat([pick(p, ts), x]))))))
save("hr_mito", rows)
rows = []
for lab, d in (("contemporaneous", None), ("updated RUBY", "2026"), ("excluding DUO-E", "noduo")):
    ts = TR[:3] if d == "noduo" else TR; a, b = pick("dMMR", ts), pick("pMMR", ts)
    if d != "2026":
        x = oth[oth.analysis == "RUBY 2023 cutoff"].iloc[0]; i = ts.index("RUBY Part 1"); a.loc[i, ["hr", "lcl", "ucl"]] = [x.hr, x.lcl, x.ucl]
    (ya, va), (yb, vb) = L(a), L(b); r = ex(pool(ya - yb, va + vb)); rows.append(dict(analysis=lab, **r))
    if d is None: save("interaction_trials", [dict(trial=t, rhr=np.exp(m), lcl=np.exp(m - Z * s), ucl=np.exp(m + Z * s)) for t, m, s in zip(ts, ya - yb, np.sqrt(va + vb))])
save("interaction", rows)
def ratio(A, B):
    f = lambda ts: (lambda y, v: (y[0], v[0] ** .5) if len(ts) == 1 else (lambda r: (r["est"], r["se"]))(pool(y, v, hk=False)))(*L(pick("pMMR", ts)))
    (a, sa), (b, sb) = f(A), f(B); d, s = a - b, np.hypot(sa, sb); return dict(ratio=np.exp(d), lcl=np.exp(d - Z * s), ucl=np.exp(d + Z * s), p=2 * stats.norm.sf(abs(d) / s))
save("set_ratio", [dict(comparison="AtTEnd vs other three", **ratio(["AtTEnd"], SETS["Excluding AtTEnd"])), dict(comparison="PD-1 vs PD-L1", **ratio(TR[:2], TR[2:]))])
rows = []
for e in ("PFS", "OS"):
    y, v = L(oth[(oth.analysis == "PARP strategy") & (oth.endpoint == e)]); c = ex(pool(y, v, "ce", False)); rows.append(dict(endpoint=e, **ex(pool(y, v)), ce_hr=c["hr"], ce_lcl=c["lcl"], ce_ucl=c["ucl"]))
save("parp", rows)

# ---------------------------------------------------------------- reconstructed-data analyses
ipd = pd.read_csv(ROOT / "data/pseudo_ipd.csv"); risk = pd.read_csv(ROOT / "data/risk_tables.csv"); pub = pd.read_csv(ROOT / "data/published_arm_level.csv")
KEY = ["trial", "population", "arm"]
D = {k: (g.time_months.values, g.event.values) for k, g in ipd.groupby(KEY)}


def km(d):
    T, E = d; u = np.unique(T[E == 1]); n = np.array([(T >= x).sum() for x in u]); e = np.array([((T == x) & (E == 1)).sum() for x in u]); return u, np.cumprod(1 - e / n), n, e


def surv(d, h):
    """Kaplan-Meier survival and Greenwood variance at h."""
    u, S, n, e = km(d); m = u <= h + 1e-9; s = S[m][-1] if m.any() else 1.
    return s, s * s * np.sum(e[m] / (n[m] * np.maximum(n[m] - e[m], 1e-9)))


def rmst(d, h):
    """Restricted mean survival time and its Greenwood-type variance."""
    u, S, n, e = km(d); m = u < h; ar = np.r_[1, S[m]] * np.diff(np.r_[0, u[m], h]); tail = ar[::-1].cumsum()[::-1][1:]
    return ar.sum(), np.sum(tail ** 2 * e[m] / (n[m] * (n[m] - e[m])))


def contrast(D, p, h, ts, weights="equal"):
    """Trial-standardized arm values and difference; weights are fixed by trial."""
    N = np.array([len(D[(t, p, "ICI")][0]) + len(D[(t, p, "Control")][0]) for t in ts], float); w = np.ones(len(ts)) / len(ts) if weights == "equal" else N / N.sum(); o = {}
    for nm, f, k in (("rmst", rmst, 1), ("os", surv, 100)):
        a = np.array([f(D[(t, p, "ICI")], h) for t in ts]); b = np.array([f(D[(t, p, "Control")], h) for t in ts])
        d = k * (w @ a[:, 0] - w @ b[:, 0]); s = k * np.sqrt(w ** 2 @ (a[:, 1] + b[:, 1]))
        o |= {f"{nm}_ici": k * w @ a[:, 0], f"{nm}_ctl": k * w @ b[:, 0], f"{nm}_diff": d, f"{nm}_se": s, f"{nm}_lcl": d - Z * s, f"{nm}_ucl": d + Z * s}
        for arm, x in (("ici", a), ("ctl", b)): e, q = k * w @ x[:, 0], k * np.sqrt(w ** 2 @ x[:, 1]); o |= {f"{nm}_{arm}_lcl": e - Z * q, f"{nm}_{arm}_ucl": e + Z * q}
    return o


def cox(D, p, cuts, ts=TR, tmax=36.):
    """Trial-stratified Cox model through tmax; one treatment coefficient per interval in `cuts` (constant if one interval)."""
    T, E, X, S = [], [], [], []; k = len(cuts) - 1; fine = [0, 6, 12, 18, 24, 36]
    for i, t in enumerate(ts):
        for a in ("ICI", "Control"):
            tt, ee = D[(t, p, a)]; ee = np.where(tt > tmax, 0, ee); tt = np.minimum(tt, tmax)
            for j in range(len(fine) - 1):          # follow-up split into fine intervals, each its own stratum
                m = tt > fine[j]; q = np.searchsorted(cuts, fine[j], side="right") - 1; x = np.zeros((m.sum(), k)); x[:, q] = a == "ICI"
                T.append(np.minimum(tt[m], fine[j + 1])); E.append(np.where(tt[m] <= fine[j + 1], ee[m], 0)); X.append(x); S.append(np.full(m.sum(), 10 * i + j))
    return PHReg(np.concatenate(T), np.vstack(X), status=np.concatenate(E), strata=np.concatenate(S), ties="efron").fit()


def deaths(D, p, a, b): return int(sum(((T > a) & (T <= b) & (E == 1)).sum() for (t, q, arm), (T, E) in D.items() if q == p))
def cox_rows(r, i): ci = np.exp(r.conf_int()[i]); return dict(hr=np.exp(r.params[i]), lcl=ci[0], ucl=ci[1], p=r.pvalues[i])


# trial-standardized contrasts, all horizons, both weightings; every trial set
save("standardized", [dict(population=p, horizon=h, weights=w, **contrast(D, p, h, TR, w)) for p in POP for h in H for w in ("equal", "size")])
save("standardized_sets", [dict(population=p, set=s, horizon=h, **contrast(D, p, h, ts)) for p in POP for s, ts in SETS.items() for h in (24, 36)])
rows = []
for p in POP:
    for t in TR:
        for h in (24, 36):
            c = contrast(D, p, h, [t]); rows.append(dict(population=p, trial=t, horizon=h, **c))
tl = save("trial_level", rows)
rows = []
for p in POP:
    for h in (24, 36):
        for s in ["All four trials"] + [f"Excluding {t}" for t in TR]:
            x = tl[(tl.population == p) & (tl.horizon == h) & tl.trial.isin(SETS[s])]; r = pool(x.rmst_diff.values, x.rmst_se.values ** 2); r.pop("w"); rows.append(dict(population=p, horizon=h, set=s, **r))
save("rmst_meta", rows)
# Cox models
rows, lr = [], []
for p in POP:
    one = cox(D, p, [0, 36]); rows.append(dict(population=p, model="constant", interval="0-36", deaths=deaths(D, p, 0, 36), **cox_rows(one, 0)))
    for nm, c in (("four", [0, 6, 12, 24, 36]), ("three", [0, 12, 24, 36]), ("two", [0, 18, 36])):
        r = cox(D, p, c); x = 2 * (r.llf - one.llf); lr.append(dict(population=p, model=nm, chi2=x, df=len(c) - 2, p=stats.chi2.sf(x, len(c) - 2)))
        rows += [dict(population=p, model=nm, interval=f"{c[i]}-{c[i+1]}", deaths=deaths(D, p, c[i], c[i + 1]), **cox_rows(r, i)) for i in range(len(c) - 1)]
save("cox", rows); save("cox_lr", lr)
# conditional survival, dMMR
rows = []
for a in ("ICI", "Control"):
    for t1, t2 in ((12, 24), (24, 36)):
        e, v = [], []
        for t in TR:
            u, S, n, d = km(D[(t, "dMMR", a)]); m = (u > t1) & (u <= t2); s = np.prod(1 - d[m] / n[m]); e.append(s); v.append(s * s * np.sum(d[m] / (n[m] * (n[m] - d[m]))))
        m, s = np.mean(e), np.sqrt(sum(v)) / len(TR); rows.append(dict(arm=a, start=t1, end=t2, est=100 * m, lcl=100 * (m - Z * s), ucl=100 * (m + Z * s)))
save("conditional", rows)
# censoring-allocation scenarios: censoring times moved within their risk-table interval, event times and risk table kept
def shift(k, d, q):
    g = risk[(risk.trial == k[0]) & (risk.population == k[1]) & (risk.arm == k[2])].time_months.values; T, E = d; T = T.copy(); m = (E == 0) & (T < g[-1]) & (T > 0)
    j = np.clip(np.searchsorted(g, T, side="left") - 1, 0, len(g) - 2); a, b = g[j], g[j + 1]; T[m] = (a + (b - a) * np.clip((T - a) / (b - a), 0, 1) ** q)[m]; return T, E
rows = []
for p in POP:
    for nm, q in (("Baseline reconstruction", 1), ("Front-loaded interval censoring", 1.5), ("Back-loaded interval censoring", 2 / 3)):
        X = {k: shift(k, d, q) for k, d in D.items() if k[1] == p}; a, b = contrast(X, p, 24, TR), contrast(X, p, 36, TR); r = cox_rows(cox(X, p, [0, 36]), 0)
        dev = max(abs(100 * surv(X[(z.trial, p, z.arm)], h)[0] - getattr(z, f"os{h}")) for z in pub[pub.population == p].itertuples() for h in H[::2] if not np.isnan(getattr(z, f"os{h}")))
        rows.append(dict(population=p, scenario=nm, rmst24=a["rmst_diff"], rmst36=b["rmst_diff"], lcl36=b["rmst_lcl"], ucl36=b["rmst_ucl"], hr=r["hr"], hr_lcl=r["lcl"], hr_ucl=r["ucl"], deaths=deaths(X, p, 0, 36), max_landmark_dev=dev))
save("censoring", rows)
# validation against the published values
rows = []
for p in POP:
    for t in TR:
        A, B = D[(t, p, "ICI")], D[(t, p, "Control")]; r = PHReg(np.r_[A[0], B[0]], np.r_[np.ones(len(A[0])), np.zeros(len(B[0]))][:, None], status=np.r_[A[1], B[1]], ties="efron").fit()
        md = []
        for d in (A, B): u, S, _, _ = km(d); md.append(u[S <= .5][0] if (S <= .5).any() else np.nan)
        z = pub[(pub.trial == t) & (pub.population == p)]; dev = max(abs(100 * surv(D[(t, p, q.arm)], h)[0] - getattr(q, f"os{h}")) for q in z.itertuples() for h in (12, 24, 36) if not np.isnan(getattr(q, f"os{h}")))
        c = pd.read_csv(ROOT / "data/source_curves.csv"); g = {}
        for a in ("ICI", "Control"):
            q = c[(c.trial == t) & (c.population == p) & (c.arm == a)]; x, s = q.time_months.values, q.survival.values; f = np.arange(0, 36, .01); g[a] = {h: (np.r_[1, s][np.searchsorted(x, f, side="right")] * .01)[f < h].sum() for h in (24, 36)}
        rows.append(dict(population=p, trial=t, n_ici=len(A[0]), n_ctl=len(B[0]), deaths_ici=int(A[1].sum()), deaths_ctl=int(B[1].sum()), **cox_rows(r, 0), median_ici=md[0], median_ctl=md[1], max_dev=dev, trace24=g["ICI"][24] - g["Control"][24], trace36=g["ICI"][36] - g["Control"][36]))
save("validation", rows)
json.dump(out, open(RES / "results.json", "w"), indent=1)
if __name__ == "__main__":
    pd.set_option("display.width", 250, "display.max_columns", 40)
    for k, v in out.items(): print("\n==", k); print(pd.DataFrame(v).round(4).to_string())
