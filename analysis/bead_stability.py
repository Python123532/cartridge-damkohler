# Blank bead stability over 7 days: nutrient vs DI water, aerated vs static.
# csv: day, medium, aeration, container, bead_id, diameter_mm
# run: python analysis/bead_stability.py
# beads get averaged per container first. the container is the unit, not the bead
import csv
from pathlib import Path
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append((float(r["day"]), r["medium"], r["aeration"], r["container"], float(r["diameter_mm"])))
    return rows


def container_means(rows):
    # mean bead size per container per day
    acc = {}
    for day, med, aer, cont, d in rows:
        acc.setdefault(((med, aer), cont, day), []).append(d)
    return {k: float(np.mean(v)) for k, v in acc.items()}


def analyse(rows):
    cm = container_means(rows)
    conds = sorted({k[0] for k in cm})
    days = sorted({k[2] for k in cm})
    out = {}
    for c in conds:
        pts = [(day, v) for (cc, cont, day), v in cm.items() if cc == c]
        x = np.array([p[0] for p in pts])
        y = np.array([p[1] for p in pts])
        res = stats.linregress(x, y)
        tcrit = stats.t.ppf(0.975, max(len(x) - 2, 1))
        d0 = y[x == days[0]].mean()
        dl = y[x == days[-1]].mean()
        out[c] = dict(slope=res.slope, slope_ci=tcrit * res.stderr, pct_change=100 * (dl - d0) / d0,
                      last=[v for (cc, cont, day), v in cm.items() if cc == c and day == days[-1]])
    return out, days


def welch(a, b):
    if len(a) < 2 or len(b) < 2:
        return np.nan
    return stats.ttest_ind(a, b, equal_var=False).pvalue


def main():
    rows = load(ROOT / "data" / "bead_stability.csv")
    out, days = analyse(rows)
    for c, r in out.items():
        print(f"{c[0]:9s} {c[1]:8s} slope {r['slope']*1000:+.1f} ± {r['slope_ci']*1000:.1f} um/day, "
              f"change day {days[0]:g}->{days[-1]:g}: {r['pct_change']:+.1f}%")
    last = {c: r["last"] for c, r in out.items()}
    nut = sum((v for c, v in last.items() if c[0] == "nutrient"), [])
    di = sum((v for c, v in last.items() if c[0] == "DI"), [])
    aer = sum((v for c, v in last.items() if c[1] == "aerated"), [])
    sta = sum((v for c, v in last.items() if c[1] == "static"), [])
    print(f"day {days[-1]:g} Welch p: nutrient vs DI {welch(nut, di):.3f}, aerated vs static {welch(aer, sta):.3f}")

    fig, ax = plt.subplots(figsize=(5.5, 3.3))
    cm = container_means(rows)
    for c in out:
        means = [np.mean([v for (cc, cont, day), v in cm.items() if cc == c and day == d]) for d in days]
        ax.plot(days, means, "o-", label=f"{c[0]}, {c[1]}")
    ax.set_xlabel("day")
    ax.set_ylabel("mean bead diameter (mm)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("Blank alginate bead stability", loc="left", fontsize=10)
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "bead_stability.png", bbox_inches="tight", dpi=150)


if __name__ == "__main__":
    main()
