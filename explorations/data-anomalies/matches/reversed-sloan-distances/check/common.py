"""Shared readers. Nothing here knows which sign is expected."""
import numpy as np
from scipy.integrate import cumulative_trapezoid

C_KMS = 299792.458


def read_tsv(path):
    """VizieR asu-tsv export -> dict of columns (float where possible)."""
    lines = [l.rstrip("\n") for l in open(path) if l.strip() and l[0] != "#"]
    head = lines[0].split("\t")
    rows = [l.split("\t") for l in lines[3:]]
    out = {}
    for i, name in enumerate(head):
        col = [r[i].strip() for r in rows]
        try:
            out[name] = np.array([float(x) if x else np.nan for x in col])
        except ValueError:
            out[name] = np.array(col)
    return out


def read_sdss(path):
    lines = open(path).read().split("\n")
    head = lines[0].lstrip("#").split()
    rows = [l.split() for l in lines[1:] if l.strip()]
    assert all(len(r) == len(head) for r in rows)
    text = ("coords", "objid", "specObjID")
    return {k: np.array([r[i] if k in text else float(r[i]) for r in rows]) for i, k in enumerate(head)}


def mu_z(zcmb, zhel, om=0.31, h=1.0):
    """Luminosity-distance modulus for a galaxy moving with the Hubble flow."""
    g = np.linspace(0, 0.5, 50001)
    dc = 2997.92458 / h * cumulative_trapezoid(1 / np.sqrt(om * (1 + g) ** 3 + 1 - om), g, initial=0)
    return 5 * np.log10(np.interp(zcmb, g, dc) * (1 + zhel)) + 25


def index_by(ids, wanted):
    """Row in ids for each wanted id, or -1."""
    d = {int(p): k for k, p in enumerate(ids)}
    return np.array([d.get(int(p), -1) for p in wanted])


def sky(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
