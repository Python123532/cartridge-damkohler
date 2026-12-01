# Particle tracking -> circulation speed U0.
# run: python analysis/ptv.py --video data/ptv_A.mp4 --scale 8.2 --roi y0 y1 x0 x1
#   --scale = pixels per mm, --dark if particles are darker than the background
# keep the bubble plume out of the roi
# U0 = 95th percentile speed, since the solver's U0 is a peak, not an average
import sys, csv, argparse
from pathlib import Path
import numpy as np
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]


def centroids(gray, thresh, dark=False, min_px=3):
    mask = gray < thresh if dark else gray > thresh
    lab, n = ndimage.label(mask)
    if n == 0:
        return np.zeros((0, 2))
    sizes = ndimage.sum(mask, lab, range(1, n + 1))
    keep = [i + 1 for i, s in enumerate(sizes) if s >= min_px]
    if not keep:
        return np.zeros((0, 2))
    return np.array(ndimage.center_of_mass(mask, lab, keep))


def link_speeds(points, fps, scale_px_per_mm, max_step_px=15):
    speeds = []
    for a, b in zip(points[:-1], points[1:]):
        if len(a) == 0 or len(b) == 0:
            continue
        for p in a:
            d = np.sqrt(((b - p) ** 2).sum(axis=1))
            j = d.argmin()
            # keep only if they pick each other as nearest
            back = np.sqrt(((a - b[j]) ** 2).sum(axis=1)).argmin()
            if d[j] <= max_step_px and np.allclose(a[back], p):
                speeds.append(d[j] / scale_px_per_mm / 1000 * fps)   # m/s
    return np.array(speeds)


def track(frames, fps, scale, roi=None, dark=False, max_step_px=15):
    pts = []
    for fr in frames:
        g = fr.mean(axis=-1) if fr.ndim == 3 else fr.astype(float)
        if roi:
            y0, y1, x0, x1 = roi
            g = g[y0:y1, x0:x1]
        thresh = g.mean() - 3 * g.std() if dark else g.mean() + 3 * g.std()
        pts.append(centroids(g, thresh, dark))
    return link_speeds(pts, fps, scale, max_step_px)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--video", required=True)
    ap.add_argument("--scale", type=float, required=True, help="pixels per mm")
    ap.add_argument("--roi", type=int, nargs=4)
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--max-step", type=float, default=15)
    ap.add_argument("--design", default="")
    a = ap.parse_args()

    import imageio.v3 as iio
    frames = np.asarray(iio.imread(a.video))
    try:
        fps = iio.immeta(a.video).get("fps", 30.0)
    except Exception:
        fps = 30.0
    v = track(frames, fps, a.scale, a.roi, a.dark, a.max_step)
    if len(v) == 0:
        print("no tracks found: check threshold, ROI, --dark")
        return
    p50, p95 = np.percentile(v, [50, 95])
    print(f"{len(v)} displacements: median {p50*1000:.1f} mm/s, 95th pct (U0 estimate) {p95*1000:.1f} mm/s")
    (ROOT / "results").mkdir(exist_ok=True)
    out = ROOT / "results" / "ptv_speeds.csv"
    new = not out.exists()
    with open(out, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["design", "video", "n_displacements", "median_ms", "p95_ms_U0"])
        w.writerow([a.design, a.video, len(v), f"{p50:.4f}", f"{p95:.4f}"])


if __name__ == "__main__":
    main()
