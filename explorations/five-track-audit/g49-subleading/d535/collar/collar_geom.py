"""Shared geometry and test states for the collar checks."""
import numpy as np
from collar_engine import *
class Geo:
    def __init__(s,al=3.,rho=1/6,R=.4): s.al,s.rho,s.R,s.t=al,rho,R,1/(2*al)
    def g(s,e,w): return e*s.t+w/(s.al**2*(1-e*s.t*w))
    def dg(s,e,w): return 1/(s.al**2*(1-e*s.t*w)**2)
    def pts(s,e,m,q):
        """side e=+-1, image m=+1 (V at z, Y at y) or -1 (V at y, Y at z): (pV,pV',pY,pY',u,x)"""
        k=1j*s.rho; a=m*k
        return (s.g(e,a*q),a*s.dg(e,a*q),s.g(e,-a*q),-a*s.dg(e,-a*q),e*s.t,-e*s.t)
def Phi(v,y,x): return mul(V(v),Y(y),W(x))
def bPhi(v,dv,y,dy,x):
    """descent at fixed x: V even, c removed from the left of Y_d"""
    return add(scal(dv,mul(J(v),Y(y),W(x))),scal(dy,mul(V(v),Yd(y),W(x))))
L=[1.3+.2j,-1.5+.4j,.3+1.7j,-.2-1.6j,1.9-.7j,-1.1-1.2j,2.3+1.1j,.9-1.9j]
def tests(ch,sh=0.,turn=1.):
    """outer test states; each entry (name,T,qR)"""
    l=[(p+sh)*turn for p in L]; R=[(1.,[('R',l[0])])]
    hard=mul(b(l[3]),xi(l[4],1),eta(l[5]),ex(2.,l[6]),ex(-2.,l[7]))
    if ch=='A': T0=mul(c(l[1]),c(l[2]));       qR=-.5
    if ch=='B': T0=mul(c(l[1]),eta(l[2]));     qR=.5
    if ch=='C': T0=mul(eta(l[1]),eta(l[2]));   qR=1.5
    out=[(ch+' bare',mul(T0,R),qR),
         (ch+' +c b',mul(T0,c(l[4]),b(l[3]),R),qR),
         (ch+' +dxi eta',mul(T0,xi(l[4],1),eta(l[5]),R),qR),
         (ch+' +e2phi e-2phi',mul(T0,ex(2.,l[6]),ex(-2.,l[7]),R),qR),
         (ch+' +c b dxi eta e2phi e-2phi',mul(T0,c(.5*l[3]+1.5*l[2]+1.1),hard,R),qR)]
    return out
