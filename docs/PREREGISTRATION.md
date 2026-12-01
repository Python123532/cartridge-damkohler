# Pre-registration: mixing time, Designs A and B

Predictions come from the 2-D solver (`results/t_uniform.csv`, made by `scripts/run_designs.py`).
Once the first dye run happens, nothing above the addenda gets edited. Corrections go in a dated
addendum below.

## Predicted time to ±5% uniformity

Central case: $`U_0 = 0.05`$ m/s, $`D_t = 3\times10^{-5}`$ m²/s, finest grid ($`N = 112`$, GCI ≤ 2.3%).

| design | central | sweep ($`U_0 \times D_t`$, N = 56) | with stagnant layer |
|---|---|---|---|
| A, planar model | 24.6 s | 8.0–71 s | 30–302 s |
| A, axisymmetric model | 20.5 s | 6.7–58 s | 21–248 s |
| B, planar model | 22.9 s | 7.5–63 s | — |

## Predictions

1. **Range.** The measured $`t_{\text{uniform}}`$ for both designs falls inside **6.7–302 s**.
2. **No big geometry effect.** The mean measured $`t_{\text{uniform}}`$ for A and B differ by
   **less than 2×**. The model puts them within 20% of each other.
3. **Deliberately not predicted:** which design is faster. The model lacks the resolution to call
   it, so neither outcome confirms anything.

## Falsifier

A measured $`t_{\text{uniform}}`$ **above 600 s** for either design would give
$`\mathrm{Da} > 0.17`$ against 1 h root capture. In that case the claim that the jar is well
mixed relative to the biology is in trouble and the time-scale argument needs rework.

## Expected bias

The camera sees a depth-averaged image and the analysis averages over windows, so measured
values should come out **at or below** the solver's cell-wise values.

## Addenda

### Addendum 1 — 2026-11-23 (before any dye run)

Written after correcting a units error in the Deckwer correlation (`p2/timescales.py`: the
coefficient 2.7 is cgs; 0.678 had been applied to cgs inputs). No dye data existed when this
was written. The original predictions above are unchanged.

1. **Correlation estimate.** With the corrected coefficient, the two bubble-column correlations
   (Deckwer 1974; Baird & Rice 1975) give $`D_L \approx 2\times10^{-3}`$ m²/s and
   $`t_{\text{mix}} \approx 0.8`$–$`2.4`$ s. That is an order-of-magnitude estimate only: the jar
   is below both correlations' data range in diameter, gas rate and $`L/d`$.
2. **A reading below 6.7 s is not a failure of the Damköhler argument.** The solver's $`D_t`$
   sweep stops at $`10^{-4}`$ m²/s, about 20× below the corrected $`D_L`$, so it never covered
   the correlation's regime. A measured $`t_{\text{uniform}}`$ below 6.7 s would miss Prediction 1
   as written, but it would also show *stronger* mixing than the sweep covered, which makes
   $`\mathrm{Da}`$ smaller and the claim stronger. I will report it as a miss of Prediction 1
   with this explanation attached, and I will not retroactively call it a hit.
3. **The falsifier stands.** A measured $`t_{\text{uniform}}`$ above 600 s for either design
   still counts against the time-scale argument.

### Addendum 2 — 2026-11-30 (Tier 1 criteria, before any Tier 1 run)

Adds pass criteria for the Tier 1 bench tests (`docs/TIER1_PROTOCOLS.md`). No Tier 1 data existed
when this was written. Predictions 1–3 and Addendum 1 are unchanged.

**Confirmatory criteria**

1. **Model vs data (ASME V&V 20 form).** For each design, $`E = S - D`$, where $`S`$ is the solver's
   central value at $`N = 112`$ (A: both the planar and the axisymmetric model are reported) and
   $`D`$ is the mean dye $`t_{\text{uniform}}`$. Validation uncertainty
   $`u_{\text{val}} = \sqrt{u_{\text{num}}^2 + u_{\text{input}}^2 + u_D^2}`$, computed exactly as in
   `analysis/vv20.py`. Pass if $`|E| \le u_{\text{val}}`$; marginal if $`|E| \le 3u_{\text{val}}`$;
   otherwise fail.
2. **Two methods agree.** Mean dye and mean conductivity-probe $`t_{\text{uniform}}`$ agree within a
   factor of 2 for each design. Their disagreement is carried into $`u_D`$ either way.
3. **Measured $`D_L`$.** The effective $`D_L`$ from fitting probe curves to the axial-dispersion
   model falls within a factor of 3 of the corrected correlations (≈ $`2.2\times10^{-3}`$ m²/s), i.e.
   inside $`7\times10^{-4}`$–$`7\times10^{-3}`$ m²/s.
4. **Spatial pattern, Design A (discriminating, not directional).** From the measured mixing map
   (6×6 windows), compute top-row mean minus mean of the other rows. The axisymmetric model
   predicts **+5.7 s** (top mixes last); the planar model predicts **−2.6 s** (top mixes earlier;
   `results/predicted_map_*.csv`). The model whose sign matches is favoured. If $`|\text{difference}| < 2`$
   s, the result is called undecided.
5. **Spatial pattern, Design B.** The windows in the column above the air stone mix earlier than the
   jar-average window (planar model: ≈14 s against ≈18 s).

**Exploratory (no directional prediction; labelled exploratory in any write-up)**

- Bead stability: diameter and mass change over 7 days, by medium × aeration. A change of more
  than 10% in nutrient solution is flagged as a risk to the shear-release model.
- Velocity through the bead pack, A/B ratio, compared with the assumed slip-velocity priors.
- Circulation velocity from the probe fit and from particle tracking, compared with
  Joshi–Sharma's 0.116 m/s.
- Microsphere release surrogate, if run.

**Calibration rule.** If $`U_0`$ or $`D_t`$ is tuned to data, it is fitted on Design B only, and only
Design A then counts toward criterion 1.

**Exclusion rules (fixed now).** A run is excluded only if: measured air flow is outside
0.25 ± 0.03 L/min; water temperature is more than 2 °C from the session mean; that day's
calibration has $`R^2 < 0.98`$; camera settings changed mid-run; or the probe saturated. Every
excluded run stays in `data/run_log.csv` with its reason. No exclusion is decided after looking at
its $`t_{\text{uniform}}`$.

**Replicates.** At least 5 per design per method, in randomised order.
