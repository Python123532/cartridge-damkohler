# Microsphere release (optional test). spheres don't grow, so this is physical release only.
# data/surrogate_standards.csv: spheres_per_mL, signal
# data/surrogate_release.csv: time_h, design, replicate, signal
# run: python analysis/surrogate_release.py
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]


def standard_curve(path):
    x, y = [], []
    with open(path) as f:
        for r in csv.DictReader(f):
            x.append(float(r["spheres_per_mL"]))
            y.append(float(r["signal"]))
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * np.array(x) + intercept
    r2 = 1 - np.sum((np.array(y) - pred) ** 2) / np.sum((np.array(y) - np.mean(y)) ** 2)
    return slope, intercept, r2


def saturating(t, N_inf, T):
    return N_inf * (1 - np.exp(-t / T))


def fit_jar(t, n):
    p, _ = curve_fit(saturating, t, n, p0=[max(n.max(), 1e-9), max(t.max() / 3, 1e-3)],
                     bounds=([0, 1e-3], [np.inf, 1e5]))
    return p


def bootstrap_ratio(a, b, n_boot=10000, seed=0):
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a), np.asarray(b)
    r = [rng.choice(a, len(a)).mean() / rng.choice(b, len(b)).mean() for _ in range(n_boot)]
    return a.mean() / b.mean(), np.percentile(r, [2.5, 97.5])


def main():
    slope, intercept, r2 = standard_curve(ROOT / "data" / "surrogate_standards.csv")
    print(f"standard curve R^2 = {r2:.4f}")
    jars = {}
    with open(ROOT / "data" / "surrogate_release.csv") as f:
        for r in csv.DictReader(f):
            n = (float(r["signal"]) - intercept) / slope
            jars.setdefault((r["design"], r["replicate"]), []).append((float(r["time_h"]), n))
    final = {}
    for (design, rep), pts in sorted(jars.items()):
        pts.sort()
        t = np.array([p[0] for p in pts])
        n = np.array([p[1] for p in pts])
        N_inf, T = fit_jar(t, n)
        final.setdefault(design, []).append(n[-1])
        print(f"{design} rep {rep}: N_inf = {N_inf:.3g}/mL, T = {T:.1f} h, last = {n[-1]:.3g}/mL")
    if "A" in final and "B" in final:
        ratio, ci = bootstrap_ratio(final["A"], final["B"])
        print(f"A/B at last time point: {ratio:.2f} (bootstrap 95% CI {ci[0]:.2f}-{ci[1]:.2f})")


if __name__ == "__main__":
    main()
