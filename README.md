# cartridge-damkohler

Does the shape of a bacteria-releasing cartridge control what reaches the plant in a small
hydroponic jar? This project treats that as a mechanical-engineering problem, by comparing how
fast the jar mixes against how fast the biology happens.

**Result:** the jar mixes in 6.7–302 s, at least 12× faster than the fastest biological step
($`\mathrm{Da} \le 0.084`$), so cartridge geometry is very unlikely to control dispersal at jar
scale. The one-page summary is in [`docs/RESULT.md`](docs/RESULT.md).

**Status:** the mechanical side is finished. What remains is a biological uncertainty: how much
flow shear changes bead release ($`\beta`$). Settling that needs live bacteria and a flow rig.
See [`docs/OPEN_QUESTION.md`](docs/OPEN_QUESTION.md).

| layer | what | status |
|---|---|---|
| math | $`V_c`$, $`D_L`$, $`t_{\text{mix}}`$, Damköhler numbers, $`L^*`$ | done |
| computation | 2-D solver, designs A and B, 3 grids, tests | done |
| experiment | Tier 1 bench tests: dye + conductivity $`t_{\text{mix}}`$, measured $`D_L`$, $`U_0`$, bead stability | protocols, analysis and pre-registered criteria ready; **measurement pending** |
| biology | the open question on $`\beta`$ | written up, not attempted |

## Run

```bash
pip install -r requirements.txt
python -m pytest -q                  # 14 tests: solver (decay, mass, flow direction) + Tier 1 tools
python -m p2.timescales              # analytical ladder + Damköhler bracket
python scripts/run_designs.py        # A and B at 28/56/112 + sweep (~8 min)
python scripts/ladder_figure.py      # figure 1
python analysis/dye_analysis.py --self-test
```

After each dye video (protocol in `docs/dye_protocol.md`):

```bash
python analysis/dye_analysis.py --video ... --design A --replicate 1 --calibration ... --t-inject ... --roi ...
python analysis/plot_measured_vs_predicted.py
```

Tier 1 bench tests (protocols in `docs/TIER1_PROTOCOLS.md`, pass criteria in
`docs/PREREGISTRATION.md` Addendum 2):

```bash
python analysis/predicted_maps.py                 # predicted mixing maps
python analysis/inputs.py data/inputs_<date>.csv  # measured flow, holdup, bubbles, geometry
python analysis/tracer_probe.py --csv ... --design A --t-inject ... --x0 ... --xp ...   # probe t95 + measured D_L
python analysis/ptv.py --video ... --scale ...    # circulation speed U0
python analysis/cartridge_velocity.py data/cartridge_velocity.csv
python analysis/bead_stability.py
python analysis/vv20.py                           # model vs data, ASME V&V 20 form
```

## Files

| path | what |
|---|---|
| `p2/params.py` | all inputs, each tagged [DESIGN] / [ASSUMED] / [LITERATURE] / [PROPERTY] |
| `p2/timescales.py` | correlations, $`\kappa`$, Damköhler numbers, $`L^*`$ |
| `p2/fv_solver.py` | finite-volume transport solver, planar + axisymmetric |
| `p2/designs.py` | flow fields for A and B |
| `p2/gci.py` | grid convergence index |
| `scripts/run_designs.py` | → `results/t_uniform.csv`, `results/grid_convergence.csv` |
| `analysis/` | dye video → $`t_{\text{uniform}}`$ (plus decolor mode and mixing maps); conductivity probe; particle tracking; bead stability; V&V 20 comparison |
| `firmware/` | Arduino conductivity-probe logger |
| `data/` | templates for every Tier 1 measurement and the run log |
| `docs/` | derivation, pre-registration, dye protocol, Tier 1 protocols, open question, result |

## Assumed vs measured

No input here has been measured. Jar size, pump setting and source positions are design values
taken from CAD. Flow speed $`U_0`$ and eddy diffusivity $`D_t`$ are assumed, then swept across a
range. The biological time scales are literature values, and they were obtained for other strains.

## Limitations

The flow field is prescribed; the solver never computes it. Everything is 2-D. The
bubble-column correlations get applied well outside the range of the data they were fitted to,
since the jar is small and the gas rate very low. Roots, chemotaxis and 3-D effects
are all absent.
