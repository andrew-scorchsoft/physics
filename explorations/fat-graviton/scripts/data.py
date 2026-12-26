"""Read the 95 runs from appendix A.1 of J. G. Lee's thesis. We don't keep a copy: get the PDF from
http://hdl.handle.net/1773/45542 and set THESIS to its path. Needs pdftotext."""
import os, re, subprocess
import numpy as np

def load():
    txt = subprocess.run(["pdftotext", "-layout", os.environ["THESIS"], "-"], capture_output=True, text=True, check=True).stdout
    txt = txt[txt.rindex("A.1   Data"):txt.rindex("A.2     Gravitational") if "A.2     Gravitational" in txt else None]
    num = r"(-?\d+\.\d+) ± (\d+\.\d+)"
    rows = re.findall(r"[rk]un(\d+)[a-d]?\s+" + r"\s+".join([num] * 4), txt)
    a = np.array([[float(x) for x in r] for r in rows])
    assert len(a) == 95, f"expected 95 runs, found {len(a)}"
    return dict(run=a[:, 0].astype(int), s=a[:, 1], ds=a[:, 2], N=a[:, [3, 5, 7]], dN=a[:, [4, 6, 8]])  # 120, 18, 54

def yukawa_table():
    """Table 11.4: range in mm, best strength, its error, chi-squared."""
    txt = subprocess.run(["pdftotext", "-layout", os.environ["THESIS"], "-"], capture_output=True, text=True, check=True).stdout
    f = lambda t: float(t.replace("×10", "e").replace("−", "-"))
    n = r"(-?\d+\.?\d*(?:×10\d+)?)"
    r = re.findall(r"^\s*(\d\.\d{4})\s+" + n + r" ± " + n + r"\s+" + n + r"\s+" + n + r"\s+" + n + r"\s+(\d{3}\.\d\d)", txt, re.M)
    return np.array([[f(x) for x in q] for q in r])

def published_curves():
    """The fitted Newton curves drawn in figure 5 of arXiv 2002.11761, read from the vector file fig5a.pdf in the
    paper's source (set LEE_SRC to the unpacked folder). Returns gap (mm) and torque for 120, 18 and 54."""
    t = subprocess.run(["pdftocairo", "-svg", os.environ["LEE_SRC"] + "/fig5a.pdf", "-"], capture_output=True, text=True, check=True).stdout
    out = []
    for m in re.finditer(r'<path([^>]*stroke-width="15"[^>]*)/>', t):
        d = re.search(r' d="([^"]*)"', m.group(1)).group(1)
        p = np.array([[float(a) for a in q.split()] for q in re.findall(r"[ML] ([-\d.]+ [-\d.]+)", d)])
        if len(p) > 10:                       # axis marks: 1e-4 m at x = 1376.797, 1e-3 at 3333.242; 0 at y = 629.844, 0.5 fN m = 569.4
            out.append((10 ** ((p[:, 0] - 1376.797) / 1956.445 - 1), (p[:, 1] - 629.844) / 1138.8))
    return out

if __name__ == "__main__":
    d = load(); t = yukawa_table()
    print(len(d["s"]), "runs, gaps", d["s"].min(), "to", d["s"].max(), "micrometres;", len(t), "Yukawa rows"); print(t[:3], t[-1])
