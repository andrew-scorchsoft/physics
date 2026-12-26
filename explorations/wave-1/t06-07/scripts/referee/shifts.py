"""First-order exponent shifts for every operator in the referee's own basis."""
import sys, numpy as np
from lin import *
def frame(l,al,g):
    A=M0(l,al,g,0); k=(np.linalg.svd(A,compute_uv=False)<1e-8).sum()
    U,s,V=np.linalg.svd(A); NR=V[-k:].T; NL=U[:,-k:]
    d=(M0(l,al,g+.5,0)-M0(l,al,g-.5,0)); d2=(M0(l,al,g+1,0)-M0(l,al,g-1,0))/2
    assert abs(d-d2).max()<1e-7*max(1,abs(d).max())
    return NR,NL,NL.T@d@NR
def reduce(B,A):
    U,s,V=np.linalg.svd(B); k=(s>1e-7).sum()
    # physical 2x2 (or k x k) block, plus leak = part of A outside it (must vanish: gauge consistency)
    P=U.T@A@V.T; leak=max([abs(P[k:]).max() if k<len(s) else 0, abs(P[:,k:]).max() if k<len(s) else 0])
    return -P[:k,:k]/s[:k,None],leak
def shift(l,al,g,want,bg):
    NR,NL,B=frame(l,al,g); m1=M1op(l,al,g,0,want); r={}
    for op in want:
        u=[bg[op][0][0]]
        re=M1back(l,al,g,0,[u[0].real]); im=M1back(l,al,g,0,[u[0].imag])
        r[op]=reduce(B,NL.T@(m1[op]+re+1j*im)@NR)
    return r
if __name__=='__main__':
    np.set_printoptions(precision=8,suppress=True,linewidth=170)
    want=['S2','SSb','FWF','S3','S2Sb','SWW','FWWF','SWbWb','N','W3','SbFWF','dSdSb','SFWF','dS2F4']
    al=0.; bg=corrected_background(al,want)
    print({k:bg[k][1] for k in want})
    for l in (0,1,2,3,4):
        for g in ([1] if l==0 else [2] if l==1 else [l-1,l+1]):
            r=shift(l,al,g,want,bg)
            for op in want: print(l,g,op,np.round(r[op][0],8).tolist(),'leak %.1e'%r[op][1])
