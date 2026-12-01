# Salt pulse + conductivity probe -> mixing time and D_L.
# run: python analysis/tracer_probe.py --csv data/probe_A_rep1.csv --design A --replicate 1 --t-inject 10 --x0 0.78 --xp 0.25
# csv: t_s, reading
# x0 = injection height / H, xp = probe height / H
#
# fit 1, 1-D dispersion: c = 1 + 2 sum cos(n pi x0) cos(n pi xp) exp(-n^2 pi^2 D t / H^2)
# fit 2, circulation loop: c = 1 + A exp(-t/tau) cos(2 pi t / Tc + phi), and V_c ~ 2H / Tc
import sys, csv, argparse
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from p2.params import JAR

TOL = 0.05


def load(path):
    t, y = [], []
    with open(path) as f:
        for row in csv.DictReader(f):
            t.append(float(row["t_s"]))
            y.append(float(row["reading"]))
    return np.array(t), np.array(y)


def normalise(t, y, t_inject):
    # zero = before injection, one = last 10%
    base = y[t < t_inject - 0.5].mean()
    keep = t >= t_inject
    tt = t[keep] - t_inject
    yy = y[keep] - base
    final = yy[-max(1, len(yy) // 10):].mean()
    return tt, yy / final


def t95(tt, c, tol=TOL):
    # first time it stays within tol
    bad = np.where(np.abs(c - 1) > tol)[0]
    if len(bad) == 0:
        return float(tt[0])
    i = bad[-1] + 1
    return float(tt[i]) if i < len(tt) else np.nan


def adm(t, D, x0, xp, H, nterms=60):
    out = np.ones_like(t, dtype=float)
    for n in range(1, nterms + 1):
        out += 2 * np.cos(n * np.pi * x0) * np.cos(n * np.pi * xp) * np.exp(-(n * np.pi) ** 2 * D * t / H ** 2)
    return out


def fit_adm(tt, c, x0, xp, H=JAR.H):
    f = lambda t, logD: adm(t, 10 ** logD, x0, xp, H)
    p, cov = curve_fit(f, tt, c, p0=[-3.0], bounds=([-7], [0]))
    D = 10 ** p[0]
    sd_log = np.sqrt(cov[0, 0])
    resid = c - f(tt, *p)
    return dict(D_L=D, D_lo=10 ** (p[0] - 1.96 * sd_log), D_hi=10 ** (p[0] + 1.96 * sd_log),
                rmse=float(np.sqrt(np.mean(resid ** 2))))


def circ(t, A, tau, Tc, phi):
    return 1 + A * np.exp(-t / tau) * np.cos(2 * np.pi * t / Tc + phi)


def fit_circulation(tt, c, H=JAR.H):
    # try a few starting periods, keep the best fit
    best = None
    for Tc0 in (1.0, 2.0, 4.0, 8.0):
        try:
            p, cov = curve_fit(circ, tt, c, p0=[1.0, 5.0, Tc0, 0.0], maxfev=20000,
                               bounds=([-50, 0.05, 0.1, -np.pi], [50, 500, 120, np.pi]))
        except RuntimeError:
            continue
        r = np.sqrt(np.mean((c - circ(tt, *p)) ** 2))
        if best is None or r < best[2]:
            best = (p, cov, r)
    if best is None:
        return None
    p, cov, r = best
    Tc = p[2]
    return dict(T_c=Tc, tau=p[1], V_c_est=2 * H / Tc, rmse=float(r))


def append_row(path, header, row):
    new = not path.exists()
    with open(path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(header)
        w.writerow(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--design", required=True)
    ap.add_argument("--replicate", default="1")
    ap.add_argument("--t-inject", type=float, required=True)
    ap.add_argument("--x0", type=float, required=True, help="injection height / H")
    ap.add_argument("--xp", type=float, required=True, help="probe height / H")
    a = ap.parse_args()

    t, y = load(a.csv)
    tt, c = normalise(t, y, a.t_inject)
    tm = t95(tt, c)
    adm_fit = fit_adm(tt, c, a.x0, a.xp)
    cf = fit_circulation(tt, c)
    (ROOT / "results").mkdir(exist_ok=True)
    append_row(ROOT / "results" / "probe_tmix.csv",
               ["design", "replicate", "file", "t95_s", "D_L_m2s", "D_L_lo", "D_L_hi", "adm_rmse",
                "T_c_s", "V_c_est_ms", "circ_rmse"],
               [a.design, a.replicate, a.csv, f"{tm:.2f}", f"{adm_fit['D_L']:.3e}", f"{adm_fit['D_lo']:.3e}",
                f"{adm_fit['D_hi']:.3e}", f"{adm_fit['rmse']:.4f}",
                f"{cf['T_c']:.2f}" if cf else "", f"{cf['V_c_est']:.4f}" if cf else "",
                f"{cf['rmse']:.4f}" if cf else ""])
    print(f"{a.design} rep {a.replicate}: t95 = {tm:.1f} s, D_L = {adm_fit['D_L']:.2e} m^2/s "
          f"[{adm_fit['D_lo']:.1e}, {adm_fit['D_hi']:.1e}]" + (f", T_c = {cf['T_c']:.1f} s" if cf else ""))


if __name__ == "__main__":
    main()
