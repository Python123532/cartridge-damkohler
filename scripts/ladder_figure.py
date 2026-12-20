# time-scale ladder: mixing vs biology on one log axis
# python scripts/ladder_figure.py   (needs results/t_uniform.csv for the solver bar)
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from p2 import timescales as ts
from p2.params import BIO_TIMESCALES

# mixing bars blue, biology bars gray
bars = [("mixing: correlations", ts.damkohler_table()[0], "tab:blue")]
solver = ts.solver_tmix_range()
if solver:
    bars.append(("mixing: 2-D solver", solver, "tab:blue"))
for name, rng in BIO_TIMESCALES.items():
    bars.append((name, rng, "gray"))

fig, ax = plt.subplots(figsize=(7, 2.8))
for i, (label, (lo, hi), color) in enumerate(reversed(bars)):
    ax.plot([lo, hi], [i, i], color=color, lw=7, solid_capstyle="round")
    ax.text(hi * 1.6, i, label, va="center", fontsize=8)

# reference lines
for t, label in [(60, "1 min"), (3600, "1 h"), (86400, "1 d"), (604800, "1 wk")]:
    ax.axvline(t, color="lightgray", lw=0.8, zorder=0)
    ax.text(t * 1.15, -0.55, label, fontsize=7)

ax.set_xscale("log")
ax.set_yticks([])
ax.set_xlim(0.5, 2e8)
ax.set_ylim(-0.8, len(bars) - 0.5)
ax.set_xlabel("time scale (s)")

# slowest mixing vs fastest biology
worst = min(lo for lo, hi in BIO_TIMESCALES.values()) / (solver[1] if solver else ts.damkohler_table()[0][1])
ax.set_title(f"Jar mixing vs biology: worst-case separation {worst:.0f}x", loc="left", fontsize=10)

(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures" / "fig1_timescale_ladder.png", dpi=150, bbox_inches="tight")
print("wrote figures/fig1_timescale_ladder.png")
