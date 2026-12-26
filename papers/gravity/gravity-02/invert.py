"""Recover a spacetime metric and R_abcd using only a scalar two-point oracle.

Labels are a smooth local four-coordinate chart. W(a,b) is real at strictly
spacelike separation, with leading singularity 1/(4 pi^2 times squared length).
No field equation, connection, geodesic solver or background metric enters here.
"""
from itertools import combinations_with_replacement
import numpy as np

BASIS = np.eye(4)
t, x, y, z = BASIS
VECTORS = np.array([x,y,z,x+y,x+z,y+z,x+.5*t,x-.5*t,y+.5*t,z+.5*t])
IJ = list(combinations_with_replacement(range(4),2))
I, J = np.asarray(IJ).T
DESIGN = VECTORS[:,I]*VECTORS[:,J]*np.where(I == J, 1., 2.)
INV = np.linalg.inv(DESIGN)

def local_metric(W, centre, h):
    values = np.array([W(centre-.5*h*v, centre+.5*h*v) for v in VECTORS])
    if np.iscomplexobj(values) or np.any(values<=0) or not np.isfinite(values).all():
        raise ValueError('Need real positive short-distance data along calibrated spacelike directions')
    estimates = INV @ (1/(4*np.pi**2*h*h*values))
    g = np.zeros((4,4))
    g[I,J] = g[J,I] = estimates
    return g

def curvature(g, dg, ddg):
    """Indices are dg[a,b,c] = partial_a g_bc. R_uxux = -k for H = k (x²-y²)."""
    if (np.linalg.eigvalsh(g)<0).sum()!=1:
        raise ValueError('Reconstruction lacks Lorentz signature (-+++)')
    # First-kind connection Gamma[a,b,c] = g_ad Gamma^d_bc.
    gamma = (dg.transpose(1,0,2)+dg.transpose(1,2,0)-dg)/2
    prod = np.einsum('mn,mad,nbc->abcd',np.linalg.inv(g), gamma, gamma)
    mixed = ddg.transpose(2,0,1,3)  # g_ad,bc
    other = mixed.swapaxes(0,1)
    return ((mixed-other-mixed.swapaxes(2,3)+other.swapaxes(2,3))/2
            + prod-prod.swapaxes(2,3))

def recover(W, p, h):
    """Centred finite differences use 33 midpoints times 10 spacelike chords."""
    if h<=0:
        raise ValueError('h must be positive')
    def at(offset):
        return local_metric(W, p+h*offset, h)
    g = at(np.zeros(4))
    first = np.empty((4,4,4))
    second = np.empty((4,4,4,4))
    for i,ei in enumerate(BASIS):
        plus, minus = at(ei), at(-ei)
        first[i] = (plus-minus)/(2*h)
        second[i,i] = (plus-2*g+minus)/h**2
        for j in range(i):
            ej = BASIS[j]
            second[i,j] = second[j,i] = (at(ei+ej)-at(ei-ej)-at(-ei+ej)+at(-ei-ej))/(4*h*h)
    return g,curvature(g,first,second)
