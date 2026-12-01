# Predicted mixing map: when each of 36 windows settles to within 5%.
# Same grid as dye_analysis.py --map so the two maps line up.
# run: python analysis/predicted_maps.py
import sys, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from p2.designs import DESIGNS
from p2.fv_solver import run

N_WIN = 6
TOL = 0.05


def window_times(name, n=56, U0=0.05, Dt=3e-5, t_end=200.0, dt_rec=0.25):
    g, psi, c0 = DESIGNS[name](n, U0)
    times = list(np.arange(0, t_end, dt_rec))
    r = run(g, psi, Dt, c0, t_end=t_end, tol=-1, record_every=dt_rec, snapshot_times=times)
    T = np.array(sorted(r.snapshots))
    C = np.array([r.snapshots[t] for t in T])
    cbar = (c0 * g.vol).sum() / g.vol.sum()
    xs = np.linspace(0, g.nx, N_WIN + 1).astype(int)
    ys = np.linspace(0, g.ny, N_WIN + 1).astype(int)
    M = np.zeros((N_WIN, N_WIN))   # [row from top, column]
    for i in range(N_WIN):
        for j in range(N_WIN):
            v = g.vol[xs[i]:xs[i + 1], ys[j]:ys[j + 1]]
            w = (C[:, xs[i]:xs[i + 1], ys[j]:ys[j + 1]] * v).sum((1, 2)) / v.sum()
            dev = np.abs(w / cbar - 1)
            bad = np.where(dev > TOL)[0]
            t_win = T[bad[-1] + 1] if len(bad) else 0.0
            M[N_WIN - 1 - j, i] = t_win
    return M


def main():
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "figures").mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.2))
    for ax, name in zip(axes, DESIGNS):
        M = window_times(name)
        with open(ROOT / "results" / f"predicted_map_{name}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["row_from_top"] + [f"col{j}" for j in range(N_WIN)])
            for i in range(N_WIN):
                w.writerow([i] + [f"{x:.2f}" for x in M[i]])
        im = ax.imshow(M, cmap="Blues", vmin=0, vmax=25)
        ax.set_title(name, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        top = M[0].mean()
        rest = M[1:].mean()
        print(f"{name}: top row {top:.1f} s, rows below {rest:.1f} s, last window at row {np.unravel_index(M.argmax(), M.shape)[0]}")
    fig.colorbar(im, ax=axes, shrink=0.8, label="time to stay within ±5% (s)")
    fig.suptitle("Predicted mixing maps (top of image = top of jar), central case", fontsize=10)
    fig.savefig(ROOT / "figures" / "predicted_maps.png", bbox_inches="tight", dpi=150)


if __name__ == "__main__":
    main()
