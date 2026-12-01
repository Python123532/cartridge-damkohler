# Tier 1 tools, each run on fake data where the answer is known.
import importlib.util
import pathlib
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "analysis" / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_probe_fit_recovers_D_L():
    tp = load("tracer_probe")
    t = np.linspace(0, 30, 600)
    c = tp.adm(t, 2.2e-3, 0.78, 0.25, 0.0737) + np.random.default_rng(0).normal(0, 0.01, t.size)
    fit = tp.fit_adm(t, c, 0.78, 0.25)
    assert fit["D_L"] == pytest.approx(2.2e-3, rel=0.05)
    assert fit["D_lo"] < 2.2e-3 < fit["D_hi"]


def test_probe_t95_and_circulation():
    tp = load("tracer_probe")
    t = np.linspace(0, 60, 1200)
    c = tp.circ(t, 1.5, 8.0, 4.0, 0.0)
    assert tp.t95(t, c) == pytest.approx(8.0 * np.log(1.5 / 0.05), abs=2.5)
    cf = tp.fit_circulation(t, c)
    assert cf["T_c"] == pytest.approx(4.0, rel=0.02)


def test_ptv_recovers_speed():
    ptv = load("ptv")
    fps, scale, speed_mm_s = 30.0, 5.0, 40.0          # 5 px/mm, 40 mm/s
    step = speed_mm_s * scale / fps                    # px per frame
    frames = []
    for k in range(20):
        img = np.zeros((200, 300))
        for y0 in (40, 100, 160):
            x = 20 + k * step
            img[y0 - 2:y0 + 3, int(x) - 2:int(x) + 3] = 255
        frames.append(img)
    v = ptv.track(frames, fps, scale, max_step_px=15)
    assert np.median(v) == pytest.approx(speed_mm_s / 1000, rel=0.1)


def test_decolor_tmix():
    da = load("dye_analysis")
    t = np.linspace(0, 60, 601)
    W = np.stack([100 * np.exp(-t / tau) + 10 for tau in (3, 5, 8)], axis=1)
    tm, dev, times = da.decolor_tmix(t, W)
    assert tm == pytest.approx(8 * np.log(1 / 0.05), abs=0.5)    # slowest window


def test_vv20_logic():
    vv = load("vv20")
    assert vv.u_val(3, 4, 0) == pytest.approx(5)
    assert vv.verdict(4.0, 5.0).startswith("PASS")
    assert vv.verdict(12.0, 5.0).startswith("MARGINAL")
    assert vv.verdict(30.0, 5.0).startswith("FAIL")


def test_bead_stability_slope():
    bs = load("bead_stability")
    rng = np.random.default_rng(1)
    rows = []
    for day in (0, 1, 3, 5, 7):
        for cont in ("c1", "c2", "c3"):
            for b in range(30):
                rows.append((day, "nutrient", "aerated", cont, 3.0 - 0.02 * day + rng.normal(0, 0.05)))
    out, days = bs.analyse(rows)
    r = out[("nutrient", "aerated")]
    assert r["slope"] == pytest.approx(-0.02, abs=0.004)


def test_surrogate_fit_and_ratio():
    sr = load("surrogate_release")
    t = np.array([0, 6, 12, 24, 48, 96, 168.0])
    N_inf, T = sr.fit_jar(t, sr.saturating(t, 1e5, 30.0))
    assert N_inf == pytest.approx(1e5, rel=0.01) and T == pytest.approx(30.0, rel=0.01)
    ratio, ci = sr.bootstrap_ratio([2, 2.1, 1.9, 2.0], [1, 1.05, 0.95, 1.0])
    assert ratio == pytest.approx(2.0, rel=0.01) and ci[0] < 2.0 < ci[1]


def test_inputs_flow_and_holdup():
    inp = load("inputs")
    d = {"air_volume_mL": [100, 100, 100], "air_time_s": [24, 24, 24],
         "level_still_mm": [73.7], "level_aerated_mm": [74.4], "jar_D_mm": [74.4]}
    out = inp.summarise(d)
    assert out["Q_air_Lpm"]["mean"] == pytest.approx(0.25)
    assert out["U_G_ms"]["mean"] == pytest.approx(9.58e-4, rel=0.01)
    assert out["gas_holdup"]["mean"] == pytest.approx(0.7 / 74.4, rel=1e-6)
