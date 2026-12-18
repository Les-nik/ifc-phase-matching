"""Makes data/fem20_250mT.json from the COMSOL dispersion surface of the 20 nm CoFeB film (Q = 0.6, 250 mT).

Usage: python tools/make_fem_grid.py <folder with the four COMSOL files>

Input: four text files exported from COMSOL (k in rad/um, f in GHz), each with 81 values of k from 0 to 160 rad/um and
9 directions of k, 0-pi/8, pi/8-pi/4, pi/4-3pi/8 and 3pi/8-pi/2 measured from the normal to M (the last direction of
a file repeats in the next one). The files are not part of this repository.
Output: f(k, theta) on a polar grid, k = 0, 1, ..., 160 rad/um and 65 directions from 0 (k perpendicular to M) to pi/2
(k parallel to M), sampled from a bicubic spline (scipy RectBivariateSpline) of the 81 x 33 data, as float32 in base64.
"""
import sys
import json
import base64
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline

NAMES = ["cofeb_d20_H0.250_rewritten_iso_0-pi.8.txt", "cofeb_d20_H0.250_rewritten_iso_pi.8-pi.4.txt",
         "cofeb_d20_H0.250_rewritten_iso_pi.4-3pi.8.txt", "cofeb_d20_H0.250_rewritten_iso_3pi.8.4-pi.2.txt"]


def main():
    src = Path(sys.argv[1])
    th, f = [], []
    for i, name in enumerate(NAMES):
        data = np.loadtxt(src/name, comments="%")
        k = data[::9, 0]
        for j in range(9 if i == len(NAMES) - 1 else 8):
            th.append(i*np.pi/8 + j*np.pi/64)
            f.append(data[j::9, 1])
    spl = RectBivariateSpline(k, np.array(th), np.array(f).T)
    kg, tg = np.arange(0, 160.0001, 1.0), np.linspace(0, np.pi/2, 65)
    grid = spl(kg, tg).astype(np.float32)
    out = Path(__file__).resolve().parent.parent/"data"/"fem20_250mT.json"
    out.write_text(json.dumps({"k0": 0, "dk": 1.0, "nk": len(kg), "nth": len(tg),
                               "b64": base64.b64encode(grid.tobytes()).decode()}))
    print("saved", out, "| f from %.3f to %.3f GHz" % (grid.min(), grid.max()))


if __name__ == "__main__":
    main()
