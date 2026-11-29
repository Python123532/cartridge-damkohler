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
