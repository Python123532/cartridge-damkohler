# Model vs data: E = S - D, compared to u_val = sqrt(u_num^2 + u_input^2 + u_D^2).
# |E| <= u_val pass, <= 3 u_val marginal, else fail.
# run: python analysis/vv20.py
#
# S: solver value, finest grid. u_num: from the GCI.
# u_input: rerun at measured U0 +- 20% if ptv data exist, else half the U0 sweep spread.
# D, u_D: dye mean and its standard error, plus half the dye-probe gap if probe data exist.
# if U0 or D_t get tuned to data, tune on B only and test on A.
import sys, csv, json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
RES = ROOT / "results"
MODEL_FOR = {"A": ["A_planar", "A_axisym"], "B": ["B_planar"]}


def read(path):
    if not path.exists():
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


def u_val(u_num, u_input, u_D):
    return float(np.sqrt(u_num ** 2 + u_input ** 2 + u_D ** 2))


def verdict(E, uv):
    if abs(E) <= uv:
        return "PASS (|E| <= u_val)"
    if abs(E) <= 3 * uv:
        return "MARGINAL (u_val < |E| <= 3 u_val)"
    return "FAIL (model off by about E)"


def solver_value(model):
    rows = read(RES / "t_uniform.csv")
    S = [float(r["t_uniform"]) for r in rows if r["design"] == model and r["N"] == "112"][0]
    sweep = [float(r["t_uniform"]) for r in rows if r["design"] == model and r["N"] == "56"
             and r["layer"] == "none" and float(r["Dt"]) == 3e-5]
    g = [r for r in read(RES / "grid_convergence.csv") if r["design"] == model][0]
    Fs = 1.25 if g["asymptotic"] == "True" else 3.0
    u_num = float(g["GCI_fine_pct"]) / 100 * S / Fs
    return S, u_num, (max(sweep) - min(sweep)) / 2


def u_input_measured(model, U0, sd):
    from p2.designs import DESIGNS
    from p2.fv_solver import run
    ts = []
    for u in (U0 - sd, U0 + sd):
        g, psi, c0 = DESIGNS[model](56, u)
        ts.append(run(g, psi, 3e-5, c0, t_end=1500, record_every=0.05).t_uniform)
    return abs(ts[1] - ts[0]) / 2


def data_value(design):
    dye = [float(r["t_uniform_s"]) for r in read(RES / "dye_tmix.csv")
           if r["design"] == design and r["t_uniform_s"] not in ("", "nan")]
    if not dye:
        return None
    D = float(np.mean(dye))
    u_D = float(np.std(dye, ddof=1) / np.sqrt(len(dye))) if len(dye) > 1 else D * 0.2
    probe = [float(r["t95_s"]) for r in read(RES / "probe_tmix.csv") if r["design"] == design and r["t95_s"]]
    gap = abs(D - np.mean(probe)) / 2 if probe else 0.0
    return D, float(np.sqrt(u_D ** 2 + gap ** 2)), len(dye), (float(np.mean(probe)) if probe else None)


def main():
    ptv = {r["design"]: r for r in read(RES / "ptv_speeds.csv")}
    out = []
    for design, models in MODEL_FOR.items():
        dv = data_value(design)
        if dv is None:
            print(f"{design}: no dye data yet")
            continue
        D, u_D, n, probe = dv
        for model in models:
            S, u_num, u_in_sweep = solver_value(model)
            if design in ptv:
                U0 = float(ptv[design]["p95_ms_U0"])
                u_in = u_input_measured(model, U0, 0.2 * U0)
                note = "u_input from measured U0 (+/-20%)"
            else:
                u_in = u_in_sweep
                note = "u_input from U0 sweep (no measured U0 yet)"
            E = S - D
            uv = u_val(u_num, u_in, u_D)
            v = verdict(E, uv)
            out.append(dict(design=design, model=model, S=S, D=D, n=n, E=E, u_num=u_num, u_input=u_in,
                            u_D=u_D, u_val=uv, verdict=v, note=note, probe_mean=probe))
            print(f"{model:9s} S = {S:.1f} s, D = {D:.1f} s (n={n}), E = {E:+.1f} s, "
                  f"u_val = {uv:.1f} s [num {u_num:.2f}, input {u_in:.1f}, data {u_D:.1f}] -> {v}   ({note})")
    if out:
        with open(RES / "vv20.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)


if __name__ == "__main__":
    main()
