# How many jars per group to show A and B are the same (TOST)?
# same = 90% CI of log10(A/B) inside +- log10(SESOI)
# run: python analysis/tier2_tost_power.py --sd 0.15 0.25 --sesoi 1.28 1.5 2.0
# sd = jar-to-jar SD of log10 CFU/mL. get it from a pilot
import argparse
import numpy as np
from scipy import stats


def tost_power(n, sd, sesoi, true_ratio=1.0, sims=20000, seed=0):
    rng = np.random.default_rng(seed)
    bound = np.log10(sesoi)
    a = rng.normal(np.log10(true_ratio), sd, (sims, n))
    b = rng.normal(0, sd, (sims, n))
    diff = a.mean(1) - b.mean(1)
    va = a.var(1, ddof=1) / n
    vb = b.var(1, ddof=1) / n
    se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (n - 1) + vb ** 2 / (n - 1))   # Welch
    t = stats.t.ppf(0.95, df)
    return float(np.mean((diff - t * se > -bound) & (diff + t * se < bound)))


def jars_needed(sd, sesoi, target=0.8, n_max=200):
    for n in range(3, n_max + 1):
        if tost_power(n, sd, sesoi, sims=4000) >= target:
            return n
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sd", type=float, nargs="+", default=[0.15, 0.25])
    ap.add_argument("--sesoi", type=float, nargs="+", default=[1.28, 1.5, 2.0])
    a = ap.parse_args()
    print("SESOI   SD     jars/group for 80% power   power at 4 jars/group")
    for s in a.sesoi:
        for sd in a.sd:
            print(f"{s:<6}  {sd:<5}  {str(jars_needed(sd, s)):>8}                   {tost_power(4, sd, s):.2f}")


if __name__ == "__main__":
    main()
