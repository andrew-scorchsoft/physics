"""Shared helper only: negativity. (Each script keeps its own dynamics code.)"""
import numpy as np
def neg(rho, dA, dB):
    r = rho.reshape(dA,dB,dA,dB).transpose(0,3,2,1).reshape(dA*dB,dA*dB)
    w = np.linalg.eigvalsh((r+r.conj().T)/2)
    return float(-w[w<0].sum())
