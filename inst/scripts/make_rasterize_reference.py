"""Reference images from the Python package, for tests/testthat/test-rasterize.R.

Runs STalign's rasterize (STalign/_raster.py, imported by path so that torch is not needed) on a few
small point clouds and writes inputs and outputs as raw little-endian float64 files plus a manifest.
inst/scripts/make_rasterize_reference.R calls this and packs the result into
tests/testthat/fixtures/rasterize-reference.rds.

Usage: python3 make_rasterize_reference.py <path to STalign/_raster.py> <output directory>
"""
import importlib.util
import json
import sys

import numpy as np

raster_py, out = sys.argv[1], sys.argv[2]
spec = importlib.util.spec_from_file_location("_raster", raster_py)
_raster = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_raster)

rng = np.random.default_rng(7)

# 250 cells: two blobs and a uniform background, micrometers
n = 250
x = np.concatenate([rng.normal(500, 150, 100), rng.normal(1000, 250, 100), rng.uniform(0, 1500, 50)])
y = np.concatenate([rng.normal(700, 120, 100), rng.normal(500, 200, 100), rng.uniform(0, 1400, 50)])
w = rng.random(n) * 10
# integer cells with expand = 1 and dx = 2: (x - x0) / dx is exactly k + 0.5 for odd differences, so
# these cells sit on rounding ties (numpy rounds half to even)
ix = rng.integers(0, 41, 150).astype(float)
iy = rng.integers(0, 41, 150).astype(float)

cases = [
    # name, x, y, g, arguments
    ("default", x, y, None, dict(dx=50.0)),
    ("blur_um", x, y, None, dict(dx=25.0, blur_um=60.0)),
    ("weights", x, y, w, dict(dx=50.0, blur=1.5)),
    ("weights_recycled", x, y, np.array([1.0, 5.0, 2.0]), dict(dx=50.0, blur=1.0)),
    ("multiscale", x, y, None, dict(dx=50.0, blur=[3.0, 1.5, 0.5])),
    ("wavelet", x, y, w, dict(dx=50.0, blur=[3.0, 1.5, 0.5], wavelet_magnitude=True)),
    ("ties", ix, iy, None, dict(dx=2.0, blur=1.0, expand=1.0)),
    ("no_window", x[:60], y[:60], None, dict(dx=60.0, blur=1.0, use_windowing=False)),
    ("expand", x, y, None, dict(dx=40.0, blur=2.5, expand=1.5)),
    ("coarse", x, y, None, dict(dx=300.0, blur=2.0)),
]

manifest = []
for name, cx, cy, g, kw in cases:
    gx, gy, M = _raster.rasterize(cx, cy, g=np.ones(1) if g is None else g, draw=0, **kw)
    M = np.ascontiguousarray(M)  # (channels, rows, columns), C order
    parts = {"x": cx, "y": cy, "gridx": gx, "gridy": gy, "M": M}
    if g is not None:
        parts["g"] = g
    for key, arr in parts.items():
        np.asarray(arr, dtype="<f8").tofile(f"{out}/{name}.{key}.bin")
    manifest.append(dict(name=name, args=kw, has_g=g is not None, shape=list(M.shape)))
json.dump(manifest, open(f"{out}/manifest.json", "w"))
