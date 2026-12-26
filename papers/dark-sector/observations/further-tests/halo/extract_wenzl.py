"""Extract six covariance-aware posterior curves from Wenzl et al. Figure 16.

Run with python extract_wenzl.py wenzl.pdf. Public arXiv PDF 2405.12795v2.
PyMuPDF and NumPy required. Uses only the plot's published vector coordinates.
"""
import hashlib
import sys
from pathlib import Path

import fitz
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE_SHA256 = "cd068e0555f7f1dc3a65ecae728ae26400a24cfd58965fd7ca9301b105fc9664"
# Panel, bottom-axis tick indices and their displayed labels, PDF-curve indices.
PANELS = (
    ("cmass", (429, 434), (0.0, 0.2), (526, 527, 528)),
    ("lowz", (596, 601), (0.2, 0.4), (710, 711, 712)),
)


def main():
    path = Path(sys.argv[1])
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise SystemExit("Input PDF differs from the figure calibration.")
    with fitz.open(path) as doc:
        page = doc[23]
        assert "FIG. 16." in page.get_text()
        paths = page.get_drawings()
    for name, ticks, xlabels, curve_indices in PANELS:
        (t1, t2) = [paths[i]["items"][0][1] for i in ticks]
        factor = (xlabels[1] - xlabels[0]) / (t2.x - t1.x)
        out = []
        for source, idx in zip(("ACT", "Planck", "Combined"), curve_indices):
            path_ = paths[idx]
            assert path_["type"] == "s" and all(e[0] == "l" for e in path_["items"])
            vertices = [path_["items"][0][1], *(e[2] for e in path_["items"])]
            x = np.array([xlabels[0] + (p.x-t1.x)*factor for p in vertices])
            y = np.array([max(0., t1.y-p.y) for p in vertices])
            assert (np.diff(x) > -1e-5).all() and max(y) > 10
            area = np.trapezoid(y, x)
            out.extend((source, xv, yv/area) for xv, yv in zip(x, y))
        with (HERE / f"wenzl_{name}.csv").open("w") as f:
            f.write("curve,eg,density\n")
            for row in out:
                f.write("%s,%.9f,%.9f\n" % row)


if __name__ == "__main__":
    main()
