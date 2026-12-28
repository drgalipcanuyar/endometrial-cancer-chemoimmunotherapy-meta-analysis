"""Step 3. Draw the data figures from results/results.json, data/pseudo_ipd.csv and data/source_curves.csv (600 dpi PNG)."""
from pathlib import Path
import json
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon

ROOT = Path(__file__).resolve().parent; FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
R = {k: pd.DataFrame(v) for k, v in json.load(open(ROOT / "results/results.json")).items()}
TR = ["NRG-GY018", "RUBY Part 1", "AtTEnd", "DUO-E"]
ICI, CTL, INK, GREY = "#1F4E8C", "#C4661F", "#222222", "#6B6B6B"
from matplotlib import font_manager
_have = {f.name for f in font_manager.fontManager.ttflist}
mpl.rcParams.update({"font.family": [n for n in ("Arial", "Liberation Sans", "DejaVu Sans") if n in _have], "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42, "savefig.facecolor": "white"})
LAB = {"dMMR": "dMMR", "pMMR": "pMMR/non-dMMR"}
def save(f, n, pdf=False):
    f.savefig(FIG / f"{n}.png", dpi=600)
    if pdf: f.savefig(FIG / f"{n}.pdf")
    plt.close(f)
def ci(a, b, c, k=2): return f"{a:.{k}f} ({b:.{k}f} to {c:.{k}f})".replace("-", "\u2212")
def pv(p): return "<0.001" if p < .001 else (f"={p:.3f}" if p < .0995 else f"={p:.2f}")


def figure1():
    f = plt.figure(figsize=(7.2, 8.4)); a = f.add_axes([0, 0, 1, 1]); a.set(xlim=(0, 100), ylim=(0, 117)); a.axis("off")
    def box(x, y, w, h, title, lines=(), fc="white", ec="#333333", ls="-", fs=8.6):
        a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.7", fc=fc, ec=ec, lw=.9, ls=ls)); yy = y + h - 2.1
        for s in title.split("\n"): a.text(x + 1.6, yy, s, weight="bold", fontsize=fs, va="center"); yy -= 2.5
        for s in lines: a.text(x + 1.6, yy, s, fontsize=fs - .5, va="center"); yy -= 2.45
    def arrow(p, q): a.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", lw=1, color="#333333", shrinkA=0, shrinkB=0))
    for y, h, s in ((97, 18, "Identification"), (47.5, 47, "Screening"), (2, 43, "Included")):
        a.add_patch(FancyBboxPatch((1, y), 4.2, h, boxstyle="round,pad=0,rounding_size=.7", fc="#D6E4F2", ec="#333333", lw=.8)); a.text(3.1, y + h / 2, s, rotation=90, ha="center", va="center", weight="bold", fontsize=9)
    box(8, 97, 42, 18, "Records identified (n=7,812)", ["PubMed (n=1,836)", "Embase (n=5,239)", "Cochrane Central Register of", "Controlled Trials (n=383)", "ClinicalTrials.gov (n=354)"])
    box(56, 102, 42.5, 10, "Records removed before screening", ["Duplicate records (n=2,041)", "Automation or other reasons (n=0)"])
    box(8, 86.5, 42, 7, "Records screened", ["(n=5,771)"]); box(56, 86.5, 42.5, 7, "Records excluded", ["(n=5,551)"])
    box(8, 76, 42, 7, "Reports sought for retrieval", ["(n=220)"]); box(56, 76, 42.5, 7, "Reports not retrieved", ["(n=0)"])
    box(8, 65.5, 42, 7, "Reports assessed for eligibility", ["(n=220)"])
    box(56, 50.5, 42.5, 22, "Full-text reports excluded (n=77)", ["Previously treated or ineligible comparator (n=26)", "Different regimen or chemotherapy (n=17)", "Adjuvant or curative-intent setting (n=13)", "Checkpoint inhibitor monotherapy (n=9)", "Different maintenance contrast (n=6)", "Noncomparative or single-arm design (n=4)", "Additional active co-intervention (n=2)"])
    box(8, 53, 42, 7, "Eligible reports from the database search", ["(n=143)"], fs=8.4)
    box(56, 38.5, 42.5, 8.7, "Targeted surveillance to October 30, 2026", ["Updated survival report from DUO-E (n=1)"], fs=8.4)
    box(8, 2, 42, 33, "Randomized trials included (n=5)\nReports of included trials (n=144)", [])
    for y, t, l in ((19.4, "Primary meta-analysis (n=4)", ["NRG-GY018, RUBY Part 1, AtTEnd, DUO-E"]), (11.2, "Sensitivity meta-analysis (n=5)", ["Four phase III trials and MITO END-3"]), (3, "Reconstructed survival data (n=4)", ["NRG-GY018, RUBY Part 1, AtTEnd, DUO-E"])):
        box(9.5, y, 39, 7.2, t, l, fc="#EEF4FA", ec=ICI, fs=8.2)
    box(56, 2, 42.5, 26, "Post hoc exploratory extension", ["PARP inhibitor-containing strategies in pMMR", "disease, outside the registered protocol", "", "DUO-E: durvalumab plus olaparib arm", "RUBY Part 2: dostarlimab plus niraparib", "(separately randomized cohort)", "", "Not counted among the included trials"], ls="--", ec=GREY)
    for y0, y1 in ((97, 93.5), (86.5, 83), (76, 72.5), (65.5, 60), (53, 35)): arrow((29, y0), (29, y1))
    for y in (107, 90, 79.5, 69): arrow((50, y), (56, y))
    a.plot([56, 45, 45], [42.8, 42.8, 36], color="#333333", lw=1); arrow((45, 37), (45, 35))
    save(f, "Figure_1", True)


def forest(ax, rows, x_txt, fs=8.5):
    tr = ax.get_yaxis_transform()
    for y, lab, h, l, u, kind, w in rows:
        if kind == "sq": ax.plot([l, u], [y, y], color=ICI, lw=1.3); ax.plot(h, y, "s", color=ICI, ms=3.2 + (0 if w is None else .11 * w))
        else: ax.add_patch(Polygon([(l, y), (h, y + .27), (u, y), (h, y - .27)], closed=True, fc=INK if kind == "dia" else "#8a8a8a", ec="none", zorder=3))
        ax.text(x_txt, y, ci(h, l, u), transform=tr, va="center", fontsize=fs, weight="bold" if kind == "dia" else "normal")


def logaxis(ax, lim, ticks, xl):
    ax.set_xscale("log"); ax.minorticks_off(); ax.set(xlim=lim, xticks=ticks, xticklabels=[f"{t:g}" for t in ticks], yticks=[]); ax.spines["left"].set_visible(False); ax.set_xlabel(xl)
def favors(ax, l, r, y):
    t = ax.get_xaxis_transform(); ax.text(.95, y, "\u2190 " + l, transform=t, ha="right", va="center", fontsize=7.8); ax.text(1.06, y, r + " \u2192", transform=t, ha="left", va="center", fontsize=7.8)


def figure2():
    H = pd.read_csv(ROOT / "data/published_hr.csv"); f = plt.figure(figsize=(7.2, 4.8)); ax = f.add_axes([.26, .16, .42, .80]); tr = ax.get_yaxis_transform(); lx = -.60; y = 12
    logaxis(ax, (.15, 2.2), [.2, .5, 1, 2], "Hazard ratio for overall survival (log scale)"); ax.set_ylim(-2.1, 13.4); ax.xaxis.labelpad = 17
    for x, s, h in ((lx, "Trial", "left"), (1.05, "Hazard ratio (95% CI)", "left"), (1.72, "Weight, %", "right")): ax.text(x, 13.1, s, transform=tr, weight="bold", ha=h, va="center")
    for p, L in (("dMMR", "A"), ("pMMR", "B")):
        ax.text(lx, y, f"{L}  {LAB[p]}", transform=tr, weight="bold", fontsize=9.5, va="center"); y -= 1
        for t in TR:
            h = H[(H.trial == t) & (H.population == p)].iloc[0]; w = R["hr_weights"].query("population==@p and trial==@t").weight.iloc[0]
            forest(ax, [(y, t, h.hr, h.lcl, h.ucl, "sq", w)], 1.05); ax.text(lx, y, t, transform=tr, va="center"); ax.text(1.72, y, f"{w:.1f}", transform=tr, ha="right", va="center"); y -= 1
        s = R["hr_sets"].query("population==@p and set=='All four trials'").iloc[0]; forest(ax, [(y, "", s.hr, s.lcl, s.ucl, "dia", None)], 1.05)
        ax.text(lx, y, "Pooled effect", transform=tr, va="center", weight="bold"); ax.text(1.72, y, "100.0", transform=tr, ha="right", va="center", weight="bold"); y -= .9
        ax.text(lx, y, f"p{pv(s.p)}; heterogeneity: I\u00b2={s.i2:.0f}%, \u03c4\u00b2={s.tau2:.3f}", transform=tr, va="center", fontsize=7.8, color="#333333"); y -= 1.2
    ax.plot([1, 1], [-2.1, 12.5], color=GREY, lw=.9, ls="--", zorder=0); favors(ax, "Favors chemoimmunotherapy", "Favors chemotherapy", -.085); save(f, "Figure_2", True)


ipd = pd.read_csv(ROOT / "data/pseudo_ipd.csv")
def km(t, p, a):
    d = ipd[(ipd.trial == t) & (ipd.population == p) & (ipd.arm == a)]; T, E = d.time_months.values, d.event.values; u = np.unique(T[E == 1])
    return np.r_[0, u], np.r_[1, np.cumprod([1 - ((T == x) & (E == 1)).sum() / (T >= x).sum() for x in u])]
def averaged(p, a, g): return 100 * np.mean([(lambda u, s: s[np.searchsorted(u, g + 1e-9, side="right") - 1])(*km(t, p, a)) for t in TR], axis=0)


def figure3():
    rk = pd.read_csv(ROOT / "data/risk_tables.csv"); g = np.arange(0, 36.001, .01); f = plt.figure(figsize=(7.2, 5.6)); T = [0, 12, 20, 24, 36]
    for i, (p, L) in enumerate((("dMMR", "A"), ("pMMR", "B"))):
        ax = f.add_axes([.215 + .435 * i, .53, .335, .40]); 
        for a, c, n, ls in (("ICI", ICI, "Chemoimmunotherapy", "-"), ("Control", CTL, "Chemotherapy", (0, (4, 1.2)))): ax.step(g, averaged(p, a, g), where="post", color=c, lw=1.6, ls=ls, label=n)
        ax.set(xlim=(0, 36), ylim=(0, 100), xticks=range(0, 37, 6), yticks=range(0, 101, 20), xlabel="Months since randomization"); ax.grid(axis="y", color="#e8e8e8", lw=.6); ax.set_axisbelow(True)
        if i == 0: ax.set_ylabel("Overall survival (%)")
        ax.text(0, 1.06, f"{L}  {LAB[p]}", transform=ax.transAxes, weight="bold", fontsize=9.5)
        s = R["hr_sets"].query("population==@p and set=='All four trials'").iloc[0]
        ax.text(.04, .165, f"Pooled hazard ratio {s.hr:.2f}\n(95% CI {s.lcl:.2f} to {s.ucl:.2f}); p{pv(s.p)}", transform=ax.transAxes, fontsize=8.2, va="top", linespacing=1.35); ax.legend(loc="lower left", bbox_to_anchor=(.02, .215), frameon=False, fontsize=8.2, handlelength=2.4, borderpad=0)
        b = f.add_axes([.215 + .435 * i, .02, .335, .40]); b.set(xlim=(0, 36), ylim=(0, 13.4)); b.axis("off"); x0 = -21.5
        if i == 0: b.text(x0, 12.8, "Numbers at risk", weight="bold", fontsize=8.2, va="center")
        y = 11.6
        for x in T: b.text(x, 12.8, str(x), ha="center", weight="bold", fontsize=8.2, va="center") if x else b.text(x + .6, 12.8, "0", ha="center", weight="bold", fontsize=8.2, va="center")
        for t in TR:
            if i == 0: b.text(x0, y, t, fontsize=8, va="center", weight="bold")
            y -= .98
            for a, c, n in (("ICI", ICI, "Chemoimmunotherapy" if i == 0 else ""), ("Control", CTL, "Chemotherapy" if i == 0 else "")):
                q = rk[(rk.trial == t) & (rk.population == p) & (rk.arm == a)].set_index("time_months").n_at_risk
                if i == 0: b.text(x0 + 1, y, n, color=c, fontsize=7.8, va="center")
                else: b.plot([-6.6, -4.0], [y, y], color=c, lw=1.6, ls="-" if a == "ICI" else (0, (2.5, .8)), clip_on=False)
                for x in T: b.text(x if x else .6, y, str(int(q[x])) if x in q.index else "\u2013", ha="center", fontsize=7.8, va="center", color=INK)
                y -= .9
            y -= .12
    save(f, "Figure_3", True)


def s2():
    f = plt.figure(figsize=(7.2, 6.6))
    M = R["hr_mito"]; S = R["hr_sets"]; g = lambda p, s: S.query("population==@p and set==@s").iloc[0]; m = lambda p, a, s: M.query("population==@p and analysis==@a and set==@s").iloc[0]
    def panel(pos, title, rows, lim, ticks):
        ax = f.add_axes(pos); tr = ax.get_yaxis_transform(); logaxis(ax, lim, ticks, "Hazard ratio (log scale)"); n = len(rows); ax.set_ylim(-.7, n + .2); y = n - 1
        ax.text(-1.02, n + .55, title, transform=tr, weight="bold", fontsize=9)
        for r in rows:
            if isinstance(r, str): ax.text(-1.02, y, r, transform=tr, weight="bold", fontsize=7.8, va="center")
            else: ax.text(-1.02, y, r[0], transform=tr, fontsize=7.6, va="center"); forest(ax, [(y, "", r[1].hr, r[1].lcl, r[1].ucl, "sq", 10)], 1.05, 7.4)
            y -= 1
        ax.plot([1, 1], [-.7, n - .3], color=GREY, lw=.8, ls="--", zorder=0)
    lo = [(f"Omit {t}", f"Excluding {t}") for t in TR]
    panel([.182, .66, .165, .26], "A  dMMR: leave-one-trial-out", [(a, g("dMMR", b)) for a, b in lo], (.18, 1.6), [.25, .5, 1]); panel([.682, .66, .165, .26], "B  pMMR/non-dMMR: leave-one-trial-out", [(a, g("pMMR", b)) for a, b in lo], (.5, 1.6), [.5, 1, 1.5])
    A4, MP, MR = "All four trials", "MITO published", "MITO re-estimated"
    c = []; d = []
    for p in ("dMMR", "pMMR"):
        c += [LAB[p], ("Four phase III trials", g(p, A4)), ("Omit DUO-E", g(p, "Excluding DUO-E")), ("+ MITO END-3, published", m(p, MP, "four phase III + MITO END-3")), ("+ MITO END-3, re-estimated", m(p, MR, "four phase III + MITO END-3"))]
        d += [LAB[p], ("PD-1: 2 trials", g(p, "PD-1 trials")), ("PD-L1: 2 trials", g(p, "PD-L1 trials")), ("PD-L1 + MITO END-3", m(p, MP, "PD-L1 trials + MITO END-3"))]
    panel([.182, .08, .165, .44], "C  Study composition", c, (.2, 1.6), [.25, .5, 1]); panel([.682, .08, .165, .44], "D  Checkpoint inhibitor class", d, (.015, 12), [.02, .1, 1, 10]); save(f, "Supplementary_Figure_S2")


def s3():
    src = pd.read_csv(ROOT / "data/source_curves.csv"); pub = pd.read_csv(ROOT / "data/published_arm_level.csv"); V = R["validation"]; f, A = plt.subplots(2, 4, figsize=(10, 5.4), sharex=True, sharey=True); f.subplots_adjust(left=.055, right=.99, top=.86, bottom=.09, wspace=.1, hspace=.28)
    for i, p in enumerate(("dMMR", "pMMR")):
        for j, t in enumerate(TR):
            ax = A[i, j]; v = V.query("population==@p and trial==@t").iloc[0]
            for a, c in (("ICI", ICI), ("Control", CTL)):
                q = src[(src.trial == t) & (src.population == p) & (src.arm == a)]; q = q[q.time_months <= 36]; ax.plot(q.time_months, 100 * q.survival, color=c, alpha=.35, lw=3.4, drawstyle="steps-post", solid_capstyle="butt")
                u, s = km(t, p, a); m = u <= 36; ax.step(np.r_[u[m], 36], 100 * np.r_[s[m], s[m][-1]], where="post", color=c, lw=1)
                z = pub[(pub.trial == t) & (pub.population == p) & (pub.arm == a)].iloc[0]
                for h in (12, 24, 36):
                    if not np.isnan(z[f"os{h}"]): ax.plot(h, z[f"os{h}"], "x", color=INK, ms=5.5, mew=1.2, clip_on=False, zorder=5)
            nm = "non-dMMR" if (t == "AtTEnd" and p == "pMMR") else p; ax.set_title(f"{'ABCDEFGH'[4*i+j]}  {t}, {nm}", loc="left", fontsize=8.8, weight="bold")
            ax.text(.03, .05, f"n={int(v.n_ici)}/{int(v.n_ctl)}\nMaximum deviation {v.max_dev:.2f} percentage points", transform=ax.transAxes, fontsize=7.2, va="bottom"); ax.set(xlim=(0, 36), ylim=(0, 100), xticks=range(0, 37, 6)); ax.grid(axis="y", color="#ececec", lw=.6)
            if j == 0: ax.set_ylabel("Overall survival (%)")
            if i == 1: ax.set_xlabel("Months since randomization")
    h = [plt.Line2D([], [], color=c, lw=w, alpha=al) for c, w, al in ((ICI, 3.4, .35), (ICI, 1, 1), (CTL, 3.4, .35), (CTL, 1, 1))] + [plt.Line2D([], [], color=INK, marker="x", ls="", ms=5.5, mew=1.2)]
    f.legend(h, ["Chemoimmunotherapy, source curve", "Chemoimmunotherapy, reconstructed", "Chemotherapy, source curve", "Chemotherapy, reconstructed", "Reported percentage"], loc="upper center", ncols=5, frameon=False, fontsize=7.8); save(f, "Supplementary_Figure_S3")


def eb(ax, x, d, v, c, m, l, ls="-"): ax.errorbar(x, d[f"{v}_diff"], [d[f"{v}_diff"] - d[f"{v}_lcl"], d[f"{v}_ucl"] - d[f"{v}_diff"]], color=c, marker=m, ms=4.5, lw=1.3, capsize=2.6, ls=ls, label=l)
def st(p, w): return R["standardized"].query("population==@p and weights==@w").reset_index(drop=True)


def piecewise(ax, models, x0, x_txt, xp=None):
    tr = ax.get_yaxis_transform(); C = R["cox"].query("population=='pMMR'"); rows = []; y = 0
    for m, head in models[::-1]:
        q = C[C.model == m].iloc[::-1]
        for r in q.itertuples(): rows.append((y, r)); y += 1
        if head: ax.text(x0, y, head + f": p{pv(R['cox_lr'].query('population==@P and model==@m', local_dict=dict(P='pMMR', m=m)).p.iloc[0])}", transform=tr, weight="bold", fontsize=8, va="center"); y += 1.4
    for yy, r in rows:
        ax.plot([r.lcl, r.ucl], [yy, yy], color=ICI, lw=1.3); ax.plot(r.hr, yy, "s", color=ICI, ms=5); a, b = r.interval.split("-")
        ax.text(x0, yy, f"{a} to {b} mo (n={r.deaths})", transform=tr, va="center", fontsize=8); ax.text(x_txt, yy, ci(r.hr, r.lcl, r.ucl), transform=tr, va="center", fontsize=8)
        if xp: ax.text(xp, yy, pv(r.p).strip("="), transform=tr, va="center", fontsize=8)
    ax.text(x_txt, y - (.4 if models[0][1] else 0), "HR (95% CI)", transform=tr, weight="bold", fontsize=8, va="center"); xp and ax.text(xp, y, "p", transform=tr, weight="bold", fontsize=8, va="center"); ax.set_ylim(-.6, y + .4); ax.plot([1, 1], [-.6, y - .6], color=GREY, ls="--", lw=.8, zorder=0)


def s4():
    f = plt.figure(figsize=(7.6, 5.9)); X = np.array([12, 18, 24, 30, 36.])
    for pos, p, L, yl in (([.075, .60, .39, .32], "dMMR", "A", (-.6, 8.4)), ([.585, .60, .39, .32], "pMMR", "B", (-.8, 2.6))):
        ax = f.add_axes(pos); eb(ax, X - .3, st(p, "equal"), "rmst", ICI, "o", "Equal trial weights"); eb(ax, X + .3, st(p, "size"), "rmst", CTL, "s", "Trial-size weights", "--"); ax.axhline(0, color=GREY, ls="--", lw=.8, zorder=0)
        ax.set(ylim=yl, xticks=X, xlabel="Restriction horizon (months)", ylabel="RMST difference (months)"); ax.legend(loc="upper left", frameon=False, fontsize=7.8); ax.set_title(f"{L}  {LAB[p]}: alternative weighting", loc="left", weight="bold", fontsize=9)
    ax = f.add_axes([.195, .09, .135, .33]); logaxis(ax, (.6, 1.5), [.7, 1, 1.4], "HR (log scale)"); piecewise(ax, [("three", "Three intervals"), ("two", "Two intervals")], -1.05, 1.08); ax.text(-1.05, 1.08, "C  pMMR/non-dMMR: alternative intervals", transform=ax.transAxes, weight="bold", fontsize=9)
    ax = f.add_axes([.585, .09, .39, .33]); C = R["conditional"]
    for a, c, m, dx, n in (("ICI", ICI, "o", -.06, "Chemoimmunotherapy"), ("Control", CTL, "s", .06, "Chemotherapy")):
        q = C[C.arm == a]; ax.errorbar(np.arange(2) + dx, q.est, [q.est - q.lcl, q.ucl - q.est], color=c, marker=m, ms=4.5, lw=1.3, capsize=2.6, label=n, ls="none")
        for x, r in zip(np.arange(2) + dx, q.itertuples()): ax.text(x + (.05 if dx > 0 else -.05), r.est, f"{r.est:.1f}", ha="left" if dx > 0 else "right", va="center", fontsize=8)
    ax.set(xlim=(-.5, 1.5), ylim=(60, 101), xticks=[0, 1], xticklabels=["12 to 24 months", "24 to 36 months"], ylabel="Conditional survival (%)"); ax.legend(loc="lower left", frameon=False, fontsize=7.8); ax.set_title("D  dMMR: 12-month conditional survival", loc="left", weight="bold", fontsize=9); save(f, "Supplementary_Figure_S4")


def s5():
    O = pd.read_csv(ROOT / "data/other_published_hr.csv").query("analysis=='PARP strategy'"); f = plt.figure(figsize=(7.2, 5.4))
    for i, (e, t) in enumerate((("PFS", "A  Progression-free survival, pMMR"), ("OS", "B  Overall survival, pMMR"))):
        ax = f.add_axes([.25, .63 - .5 * i, .48, .30]); tr = ax.get_yaxis_transform(); logaxis(ax, (.09, 11), [.1, .2, .5, 1, 2, 5, 10], "Hazard ratio (log scale)"); ax.set_ylim(-1.6, 3.7); ax.xaxis.labelpad = 17; r = R["parp"].query("endpoint==@e").iloc[0]; y = 3
        for z in O[O.endpoint == e].itertuples(): forest(ax, [(y, "", z.hr, z.lcl, z.ucl, "sq", 20)], 1.05); ax.text(-.46, y, z.trial, transform=tr, va="center"); y -= 1
        forest(ax, [(y, "", r.hr, r.lcl, r.ucl, "dia", None), (y - 1, "", r.ce_hr, r.ce_lcl, r.ce_ucl, "dia2", None)], 1.05); ax.text(-.46, y, "Random effects", transform=tr, va="center", weight="bold"); ax.text(-.46, y - 1, "Common effect", transform=tr, va="center")
        ax.text(-.46, y - 1.95, f"Heterogeneity: I\u00b2={r.i2:.1f}%, \u03c4\u00b2={r.tau2:.3f}", transform=tr, va="center", fontsize=7.8, color="#333333"); ax.text(-.46, 4.15, t, transform=tr, weight="bold", fontsize=9.5, va="center"); ax.text(1.05, 3.75, "Hazard ratio (95% CI)", transform=tr, weight="bold", va="center")
        ax.plot([1, 1], [-1.6, 3.5], color=GREY, lw=.9, ls="--", zorder=0); favors(ax, "Favors PARP inhibitor strategy", "Favors chemotherapy", -.205)
    save(f, "Supplementary_Figure_S5")


def s6():
    f, A = plt.subplots(1, 3, figsize=(7.2, 3.2), gridspec_kw=dict(width_ratios=[1.15, 1, 1])); f.subplots_adjust(left=.165, right=.985, top=.90, bottom=.36, wspace=.12); S = ["All four trials", "Excluding AtTEnd", "PD-1 trials"]
    for y, s in zip((2, 1, 0), S):
        h = R["hr_sets"].query("population=='pMMR' and set==@s").iloc[0]; z = R["standardized_sets"].query("population=='pMMR' and set==@s").set_index("horizon")
        A[0].plot([h.lcl, h.ucl], [y + .14] * 2, color=ICI, lw=1.6); A[0].plot(h.hr, y + .14, "s", color=ICI, ms=5); A[0].plot([h.wald_lcl, h.wald_ucl], [y - .16] * 2, color=GREY, lw=1.2, ls=(0, (3, 1.5))); A[0].plot(h.hr, y - .16, "o", mfc="white", mec=GREY, ms=4.6)
        for t, dy, c, m in ((24, .14, ICI, "o"), (36, -.16, CTL, "D")): A[1].plot([z.os_lcl[t], z.os_ucl[t]], [y + dy] * 2, color=c, lw=1.6); A[1].plot(z.os_diff[t], y + dy, m, color=c, ms=4.6); A[2].plot([z.rmst_lcl[t], z.rmst_ucl[t]], [y + dy] * 2, color=c, lw=1.6); A[2].plot(z.rmst_diff[t], y + dy, m, color=c, ms=4.6)
    A[0].set_xscale("log"); A[0].minorticks_off(); A[0].set(xlim=(.22, 3.2), xticks=[.25, .5, 1, 2], xticklabels=["0.25", "0.5", "1", "2"], xlabel="Hazard ratio for overall\nsurvival (log scale)"); A[1].set(xlim=(-5, 17), xlabel="Overall survival difference\n(percentage points)"); A[2].set(xlim=(-1, 3.4), xlabel="RMST difference\n(months)")
    for i, a in enumerate(A): a.axvline(1 if i == 0 else 0, color="#999999", lw=.8, zorder=0); a.set(ylim=(-.55, 2.55), yticks=[2, 1, 0], yticklabels=["Primary analysis\n(4 trials)", "AtTEnd excluded\n(3 trials)", "FDA-approved for\npMMR (2 trials)"] if i == 0 else []); a.tick_params(axis="y", length=0); a.text(0, 1.04, "ABC"[i], transform=a.transAxes, weight="bold", fontsize=10)
    L = plt.Line2D; f.legend([L([], [], color=ICI, marker="s", lw=1.6, ms=5), L([], [], color=GREY, marker="o", mfc="white", lw=1.2, ls=(0, (3, 1.5)), ms=4.6), L([], [], color=ICI, marker="o", lw=1.6, ms=4.6), L([], [], color=CTL, marker="D", lw=1.6, ms=4.6)], ["Modified Hartung\u2013Knapp 95% CI (A)", "Wald 95% CI (A)", "24 months (B, C)", "36 months (B, C)"], loc="lower center", ncols=4, frameon=False, fontsize=7.8, columnspacing=1.2); save(f, "Supplementary_Figure_S6")


def s7():
    f = plt.figure(figsize=(7.6, 5.7)); A = f.add_axes([.08, .60, .36, .32]); C = R["cox"].query("population=='pMMR' and model=='four'").reset_index(drop=True); e = [0, 6, 12, 24, 36]
    A.stairs(C.hr, e, color=ICI, lw=1.8, baseline=None); A.fill_between(np.repeat(e, 2)[1:-1], np.repeat(C.lcl, 2), np.repeat(C.ucl, 2), color=ICI, alpha=.18, lw=0); A.axhline(1, color=GREY, ls="--", lw=.8); A.set(xlim=(0, 36), ylim=(.4, 2.1), xticks=range(0, 37, 6), yticks=[.5, .75, 1, 1.25, 1.5, 1.75, 2], xlabel="Months since randomization", ylabel="HR for overall survival"); A.text(.98, .95, f"Likelihood-ratio test: p{pv(R['cox_lr'].query('population==@P and model==@m', local_dict=dict(P='pMMR', m='four')).p.iloc[0])}", transform=A.transAxes, ha="right", va="center", fontsize=8); A.set_title("A  pMMR/non-dMMR: HR over time", loc="left", weight="bold", fontsize=9)
    B = f.add_axes([.665, .60, .125, .32]); logaxis(B, (.45, 2.2), [.5, 1, 2], "HR (log scale)"); piecewise(B, [("four", "")], -1.12, 1.08, 2.1); B.text(-1.12, 1.052, "B  pMMR/non-dMMR: interval-specific HR", transform=B.transAxes, weight="bold", fontsize=9)
    X = np.array([12, 18, 24, 30, 36.])
    for pos, v, yl, t, yy in (([.08, .09, .38, .34], "rmst", "RMST difference (months)", "C  RMST difference", (-1.5, 8.8)), ([.585, .09, .39, .34], "os", "Overall survival difference\n(percentage points)", "D  Absolute overall survival difference", (-6, 35))):
        ax = f.add_axes(pos); eb(ax, X - .3, st("dMMR", "equal"), v, CTL, "o", "dMMR"); eb(ax, X + .3, st("pMMR", "equal"), v, ICI, "s", "pMMR/non-dMMR"); ax.axhline(0, color=GREY, ls="--", lw=.8, zorder=0); ax.set(ylim=yy, xticks=X, xlabel="Months since randomization" if v == "os" else "Restriction horizon (months)", ylabel=yl); ax.legend(loc="upper left", ncols=2, frameon=False, fontsize=7.8); ax.set_title(t, loc="left", weight="bold", fontsize=9)
    save(f, "Supplementary_Figure_S7")


def graphical_abstract():
    g = np.arange(0, 36.001, .01); f = plt.figure(figsize=(10, 5)); f.text(.5, .945, "Does adding PD-1/PD-L1 blockade to first-line chemotherapy prolong overall survival in endometrial cancer?", ha="center", va="center", weight="bold", fontsize=12.2)
    f.text(.5, .885, "Meta-analysis of 4 phase III randomized trials, 2,316 patients: NRG-GY018, RUBY Part 1, AtTEnd, DUO-E", ha="center", va="center", fontsize=10.5, color="#444444")
    for i, (p, t, n, v) in enumerate((("dMMR", "Mismatch repair-deficient", 561, "Survival benefit supported"), ("pMMR", "Mismatch repair-proficient/non-deficient", 1755, "Survival benefit uncertain"))):
        ax = f.add_axes([.065 + .49 * i, .30, .42, .46]); s = R["hr_sets"].query("population==@p and set=='All four trials'").iloc[0]; z = st(p, "equal").iloc[4]
        for a, c, l in (("ICI", ICI, "Chemoimmunotherapy"), ("Control", CTL, "Chemotherapy")): ax.step(g, averaged(p, a, g), where="post", color=c, lw=2.4, label=l, ls="-" if a == "ICI" else (0, (4, 1.2)))
        ax.set(xlim=(0, 36), ylim=(0, 100), xticks=range(0, 37, 12), yticks=range(0, 101, 25), xlabel="Months since randomization"); ax.xaxis.label.set_size(10); ax.tick_params(labelsize=10); i or ax.set_ylabel("Overall survival (%)", fontsize=10); ax.legend(loc="lower left", frameon=False, fontsize=10)
        ax.set_title(f"{t} (n={n:,})", weight="bold", fontsize=11.5, loc="left"); x = .065 + .49 * i + .21
        f.text(x, .145, f"Hazard ratio {s.hr:.2f} (95% CI {s.lcl:.2f} to {s.ucl:.2f})\n36-month difference {z.os_diff:.1f} percentage points (95% CI {z.os_lcl:.1f} to {z.os_ucl:.1f})".replace("-1", "\u22121").replace("36\u22121", "36-1"), ha="center", va="center", fontsize=10.2, linespacing=1.5)
        f.text(x, .045, v, ha="center", va="center", fontsize=12, weight="bold", color="white", bbox=dict(boxstyle="round,pad=.45", fc=ICI if i == 0 else GREY, ec="none"))
    save(f, "Graphical_Abstract")


if __name__ == "__main__":
    for fn in (figure1, figure2, figure3, s2, s3, s4, s5, s6, s7, graphical_abstract): fn(); print("drew", fn.__name__)
