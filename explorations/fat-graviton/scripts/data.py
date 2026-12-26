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

if __name__ == "__main__":
    d = load(); t = yukawa_table()
    print(len(d["s"]), "runs, gaps", d["s"].min(), "to", d["s"].max(), "micrometres;", len(t), "Yukawa rows"); print(t[:3], t[-1])
