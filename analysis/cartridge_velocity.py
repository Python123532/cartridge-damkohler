# Speed of a dye front through the bead pack.
# csv: design, replicate, pack_length_mm, t_enter_s, t_exit_s
# run: python analysis/cartridge_velocity.py data/cartridge_velocity.csv --void 0.38
# front speed = what the beads feel. superficial = void * front speed
import sys, csv, argparse
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--void", type=float, default=0.38, help="bead-pack void fraction (random spheres ~0.36-0.40)")
    a = ap.parse_args()

    speeds = {}
    with open(a.csv) as f:
        for row in csv.DictReader(f):
            L = float(row["pack_length_mm"]) / 1000
            dt = float(row["t_exit_s"]) - float(row["t_enter_s"])
            speeds.setdefault(row["design"], []).append(L / dt)

    rows = []
    for design, v in speeds.items():
        v = np.array(v)
        m = v.mean()
        if len(v) > 1:
            half = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
        else:
            half = np.nan
        rows.append([design, len(v), m, half, a.void * m])
        print(f"{design}: interstitial {m*1000:.2f} ± {half*1000:.2f} mm/s (95% CI, n={len(v)}), "
              f"superficial {a.void*m*1000:.2f} mm/s")
    if "A" in speeds and "B" in speeds:
        print(f"A/B interstitial velocity ratio: {np.mean(speeds['A'])/np.mean(speeds['B']):.2f}")

    (ROOT / "results").mkdir(exist_ok=True)
    with open(ROOT / "results" / "cartridge_velocity.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["design", "n", "u_interstitial_ms", "ci95_half_ms", "u_superficial_ms"])
        for r in rows:
            w.writerow([r[0], r[1]] + [f"{x:.5f}" for x in r[2:]])


if __name__ == "__main__":
    main()
