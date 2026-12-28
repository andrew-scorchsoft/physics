"""Strength and scatter of the plain and corrected rules from drive.py output. No fitting: every constant is fixed in flat space."""
import sys,json,numpy as np
from math import lgamma,exp,pi,sqrt
import trees as TT, profile as P
Q=[(1,0),(2,0),(3,0),(4,0),(5,0),(1,1),(2,1),(2,2),(3,2)]
def vec(d): return np.array([d.get((0,0),0)]+[d.get(q,0) for q in Q],float)
def t6():
    from fractions import Fraction as F; import os
    d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'series6.json'))); return {tuple(map(int,k.split(','))):float(F(v)) for k,v in d['T6'].items()}
g=lambda n:exp(lgamma(n+.5)-lgamma(n+1))/sqrt(pi)
def rules(H,N0,win):
    """sum over x of weight*F for each run and bin; win = which of the three count windows, equal weight per pair"""
    norm=sum(g(n) for i in win for n in range(N0<<i,N0<<(i+1)))
    S=sum(H[:,:,1+10*i:11+10*i] for i in win)/norm
    out={'links':H[:,:,0]}
    for k,b in(('flat window',{(0,0):1}),('T2',TT.T2),('T4',TT.T4),('G4',TT.G4),('T6',t6())): out[k]=S@vec(b)
    return out
def load(fs):
    r=[np.load(f,allow_pickle=True) for f in fs]; H=np.concatenate([k['H'] for k in r]); return r[0],H
def truth(d,nb,strength=None):
    T=float(d['T']); a=lambda t:np.interp(t,np.linspace(0,T,4001),d['a']); x,w=np.polynomial.legendre.leggauss(40); e=np.linspace(0,T,nb+1); o=[]; m=[]
    for i in range(nb):
        t=e[i]+(e[i+1]-e[i])*(x+1)/2; W=w/2*(e[i+1]-e[i]); f=W*a(t)**3*t/a(0.); o.append(f.sum())
        if strength: m.append([np.sum(f*np.array([strength(lambda s,t0=t0:a(t0*(1-np.asarray(s))),k) for t0 in t]))/f.sum() for k in(None,TT.T2,TT.T4,TT.G4,t6())])
    return np.array(o),np.array(m)
def report(fs,win=(0,1,2),theory=False):
    d,H=load(fs); N0=int(d['N0']); nb=H.shape[1]; rho=float(d['rho']); c=sqrt(rho/6)/(2*pi)/rho
    tr,m=truth(d,nb,(lambda a,k:TT.tree(a,[(1,0)])[1] if k is None else TT.strength(a,k)) if theory else None)
    print('\n==',d['model'],float(d['x']),'rho %.3g'%rho,'windows',win,'N0',N0,'runs',len(H),str(d['info']),'S2/T^2 %.4f'%(float(d['S2'])/float(d['T'])**2))
    r=rules(H,N0,win); n=len(H)
    for j,(k,v) in enumerate(r.items()):
        q=c*v/tr; tot=c*v.sum(1)/tr.sum(); print('%-12s cone %.4f +- %.4f  scatter %.4f | bins'%(k,tot.mean(),tot.std(ddof=1)/sqrt(n),tot.std(ddof=1)),' '.join('%.3f(%.0f)'%(a,1000*b) for a,b in zip(q.mean(0),q.std(0,ddof=1)/sqrt(n))),'| bin scatter',' '.join('%.3f'%s for s in q.std(0,ddof=1)))
        if theory and k!='flat window':
            t=m[:,{'links':0,'T2':1,'T4':2,'G4':3,'T6':4}[k]]; print('%-12s cone %.4f                               '%('  predicted',np.sum(t*tr)/tr.sum()),' '.join('%.3f    '%x for x in t))
if __name__=="__main__":
    th='-t' in sys.argv; fs=[f for f in sys.argv[1:] if f!='-t']
    for w in((0,1,2),(1,2)): report(fs,w,th)
