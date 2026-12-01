# Measured inputs: air flow, gas holdup, bubble size, jar size.
# run: python analysis/inputs.py data/inputs_<date>.csv
# writes results/measured_inputs.json and prints how far each is from params.py
#
# csv rows (quantity, value, unit, note):
#   air_volume_mL, air_time_s     one pair per cylinder trial
#   level_still_mm, level_aerated_mm
#   bubble_px (one row per bubble), scale_px_per_mm
#   jar_D_mm, fill_H_mm, outlet_h_mm, stone_x_frac
import sys, csv, json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from p2.params import JAR


def read(path):
    d = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            d.setdefault(row["quantity"].strip(), []).append(float(row["value"]))
    return d


def mean_sd(x):
    x = np.asarray(x, float)
    sd = x.std(ddof=1) if len(x) > 1 else 0.0
    return float(x.mean()), float(sd), len(x)


def summarise(d):
    out = {}
    if "air_volume_mL" in d and "air_time_s" in d:
        q = np.array(d["air_volume_mL"]) / np.array(d["air_time_s"]) * 60 / 1000   # L/min
        m, s, n = mean_sd(q)
        out["Q_air_Lpm"] = {"mean": m, "sd": s, "n": n}
        D = np.mean(d.get("jar_D_mm", [JAR.D * 1000])) / 1000
        ug = q / 1000 / 60 / (np.pi * D ** 2 / 4)
        m, s, n = mean_sd(ug)
        out["U_G_ms"] = {"mean": m, "sd": s, "n": n}
    if "level_still_mm" in d and "level_aerated_mm" in d:
        h0 = np.mean(d["level_still_mm"])
        h1 = np.mean(d["level_aerated_mm"])
        out["gas_holdup"] = {"mean": float((h1 - h0) / h1), "sd": None, "n": len(d["level_aerated_mm"])}
    if "bubble_px" in d and "scale_px_per_mm" in d:
        db = np.array(d["bubble_px"]) / np.mean(d["scale_px_per_mm"])
        d32 = float((db ** 3).sum() / (db ** 2).sum())   # Sauter mean diameter
        m, s, n = mean_sd(db)
        out["bubble_d_mm"] = {"mean": m, "sd": s, "n": n, "d32": d32}
    for key in ("jar_D_mm", "fill_H_mm", "outlet_h_mm", "stone_x_frac"):
        if key in d:
            m, s, n = mean_sd(d[key])
            out[key] = {"mean": m, "sd": s, "n": n}
    return out


def compare(out):
    design = {"Q_air_Lpm": JAR.Q_air_Lpm, "U_G_ms": JAR.U_G, "jar_D_mm": JAR.D * 1000,
              "fill_H_mm": JAR.H * 1000, "outlet_h_mm": JAR.y_outlet * 1000, "stone_x_frac": JAR.x_stone_frac}
    lines = []
    for k, v in design.items():
        if k in out:
            m = out[k]["mean"]
            lines.append(f"{k:14s} measured {m:.4g} ± {out[k]['sd']:.2g}  design {v:.4g}  diff {100*(m-v)/v:+.1f}%")
    return lines


def main():
    d = read(sys.argv[1])
    out = summarise(d)
    (ROOT / "results").mkdir(exist_ok=True)
    with open(ROOT / "results" / "measured_inputs.json", "w") as f:
        json.dump(out, f, indent=2)
    for line in compare(out):
        print(line)
    for k in ("gas_holdup", "bubble_d_mm"):
        if k in out:
            print(k, out[k])
    print("wrote results/measured_inputs.json. Update params.py and retag those values [MEASURED].")


if __name__ == "__main__":
    main()
