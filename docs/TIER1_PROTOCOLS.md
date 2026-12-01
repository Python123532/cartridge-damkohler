# Tier 1: physical validation, no bacteria

Bench tests that need no SRC, cabinet or strain. Each section says what it measures, how,
which script analyses it, and what it feeds. Pass criteria are pre-registered in
`docs/PREREGISTRATION.md`, Addendum 2. **Commit that addendum before the first run.**

Run order: **1.1-inputs → 1.1 dye + probe → 1.4 → 1.3 → 1.5 (runs 7 days, start early) → 1.6 (optional)**.

---

## 1.1 Mixing time, two methods

### a. Measure the inputs first (30 min)
| quantity | how | template row |
|---|---|---|
| air flow | invert a water-filled 100 mL cylinder over the outlet, time 100 mL of air, 3 trials per session | `air_volume_mL`, `air_time_s` |
| gas holdup | liquid level with air off vs on (mark with tape, read with calipers) | `level_still_mm`, `level_aerated_mm` |
| bubble size | photo with a ruler in frame, measure ≥30 bubbles in ImageJ (pixels) | `bubble_px`, `scale_px_per_mm` |
| geometry | calipers, 3 readings each: jar diameter, fill height, A outlet-hole height, B stone position | `jar_D_mm` … |

Copy `data/inputs_TEMPLATE.csv` → `data/inputs_<date>.csv`, fill it, run
`python analysis/inputs.py data/inputs_<date>.csv`. Update `p2/params.py` and retag the measured
values `[MEASURED]` (date + method in the comment).

### b. Dye method (camera)
Follow `docs/dye_protocol.md`, plus these upgrades:
- **Frame rate:** 30 or 60 fps (multiples of US 60 Hz mains, so room lights can't strobe). The backlight should be DC-powered LED.
- **Square water jacket** around the jar if available; otherwise keep ROIs off the curved walls.
- **Median filter:** `--median 3` removes bubble specks.
- **Spatial map:** add `--map`. Writes `results/dye_map_<design>_<rep>.csv`, which is compared with `results/predicted_map_*.csv` (`python analysis/predicted_maps.py`).
- **Decolorization cross-check** (2 runs per design, to expose unmixed pockets hidden in a dark image): fill with water + bromothymol blue (a few drops of 0.04%) made just basic (pinch of baking soda → blue). Inject vinegar at ≥2× the amount that just turns a test cup yellow (reagent ratio ≥2:1). Mixed = last blue gone. Analyse with
  `python analysis/dye_analysis.py --mode decolor --channel 0 --video … --design A --replicate 1 --t-inject … --roi … --map`
  (no calibration needed; blue → yellow shows as a red-channel change).

### c. Conductivity-probe method (point measurement, independent of the camera)
- **Build:** Arduino + two stainless (or pencil-graphite) electrodes ~5 mm apart + 1 kΩ resistor. Sketch: `firmware/conductivity_logger/conductivity_logger.ino` (AC drive, 20 Hz). Log with `python analysis/probe_logger.py --port … --out data/probe_A_rep1.csv`.
- **Placement:** probe at ~25% of the liquid height, out of the bubble plume. Record its height and the injection height.
- **Tracer:** 0.5 mL saturated salt solution at the cartridge release point. Check the probe reading is linear over the range first: add the same pulse to a stirred cup in 3 steps.
- **Analyse:** `python analysis/tracer_probe.py --csv data/probe_A_rep1.csv --design A --replicate 1 --t-inject … --x0 <inj height/H> --xp <probe height/H>`
  This gives $`t_{95}`$ plus two fits (§1.2).

**Replicates:** ≥5 per design per method, run order randomised (shuffle a list of A/B labels before the session) and logged in `data/run_log.csv`.

---

## 1.2 Fit the tracer curve: a measured $`D_L`$

`tracer_probe.py` fits each probe curve two ways:
- **Axial-dispersion model** (closed 1-D column, point release at $`x_0`$, probe at $`x_p`$) gives a **measured $`D_L`$ with a 95% CI**, which can be set directly against Deckwer and Baird & Rice (both ≈ $`2.2\times10^{-3}`$ m²/s for this jar).
- **Circulation model** (damped loop): the period $`T_c`$ gives $`V_c \approx 2H/T_c`$, against Joshi–Sharma's 0.116 m/s.

**One sentence to have ready for judges:** $`D_L`$ is a 1-D *effective* dispersion that lumps the
whole circulation into one number; the solver's $`D_t`$ is local turbulent diffusion *on top of* an
explicit circulation. They are different quantities, which is why $`D_t`$ (10⁻⁵–10⁻⁴) is far below
$`D_L`$ (~10⁻³). A 1-D fit in a jar with $`H/D \approx 1`$ is itself an approximation; report it as "effective $`D_L`$".

---

## 1.3 Circulation speed $`U_0`$ by particle tracking (PTV)

- **Seed:** a few neutrally buoyant particles, 1–3 mm. Polypropylene beads float slightly in water; dissolve salt until they hover. Or use commercial PIV seeding.
- **Light:** backlight (simplest), or a line laser for a sheet. **A laser needs school approval**; use only a ≤1 mW (Class 2) line module and never look along the beam.
- **Film:** 60 fps (or slow-motion), ruler in frame for scale. Mask the bubble plume out of the ROI.
- **Analyse:** `python analysis/ptv.py --video data/ptv_A.mp4 --scale <px/mm> --roi … --design A`. The **95th-percentile speed** is the $`U_0`$ estimate (the solver's $`U_0`$ is a peak speed). For a full velocity field: OpenPIV (`pip install openpiv`).
- **Feeds:** `vv20.py` uses the measured $`U_0`$ for $`u_{\text{input}}`$, and the sweep $`U_0 \in \{0.02, 0.05, 0.12\}`$ becomes one value with an error bar.

---

## 1.4 Velocity through the bead pack

- Cartridge loaded with blank beads, air on. Inject a small dye pulse just upstream of the pack; film close-up at 60 fps.
- Read the frame where the front enters and leaves the pack; measure pack length with calipers. ≥5 replicates per design.
- Fill `data/cartridge_velocity.csv`, run `python analysis/cartridge_velocity.py data/cartridge_velocity.csv --void 0.38`.
- **Output:** interstitial velocity (what the beads feel) ± 95% CI per design, and the A/B ratio. This replaces the assumed slip-velocity priors in the shear chain.

---

## 1.5 Bead stability in the real nutrient solution (7 days, start early)

- **Design:** blank Ca-alginate beads (2% alginate into 0.1 M CaCl₂, 2–4 mm). 2 × 2: **medium** (nutrient solution at grow strength vs deionized water) × **aeration** (static vs aerated at 0.25 L/min). **3 containers per condition** (12 total), ~0.25 g beads each.
- **Measure** on days 0, 1, 3, 5, 7: diameter of ≥30 beads per container (calipers, or a photo with a ruler + ImageJ); per container: blotted wet mass, turbidity (or a photo against a black/white card), pH.
- **Analyse:** `python analysis/bead_stability.py` (copy the templates to `data/bead_stability.csv` and `data/bead_containers.csv`). The **container is the experimental unit**; beads are averaged per container first.
- **Why:** phosphate in the nutrient solution can pull calcium out of the gel, while calcium in it pushes the other way. If beads erode or swell substantially, release may be degradation-driven, and the shear model $`R_0[1+\beta(\tau/\tau_{\text{ref}})^m]`$ would be mis-specified.

---

## 1.6 Bacteria-free release surrogate (optional)

- Load beads with ~1 µm polystyrene microspheres (bacterium-sized) instead of cells. Same loading in A and B jars, ≥4 jars per design.
- Sample 1 mL at 0, 6, 12, 24, 48, 96, 168 h; read turbidity or fluorescence. Run a standard curve (known sphere concentrations) on the same reader.
- **Analyse:** `python analysis/surrogate_release.py` → release curve per jar, A/B ratio with a bootstrap CI.
- **Caveat to state:** microspheres don't grow. This bounds only the **physical, non-growth** part of release. Peyton & Characklis (1993) found detachment tracks growth, so the surrogate can't settle $`\beta`$ on its own.

---

## Validation step (after 1.1–1.3)

```bash
python analysis/plot_measured_vs_predicted.py
python analysis/vv20.py        # E = S - D vs u_val, per design and model
```

**Calibration is not validation.** If you tune $`U_0`$ or $`D_t`$ to match data, fit them on
**Design B only**, then predict A blind. Only A then counts as validation.
