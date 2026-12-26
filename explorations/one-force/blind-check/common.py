import numpy as np
from scipy.optimize import minimize
import os; P=os.environ['SPARC_DIR']+'/'  # folder holding the two .mrt files
LN10=np.log(10); KPC=3.0857e19
def gtab():
    G={}
    for l in open(P+'SPARC_Lelli2016c.mrt'):
        t=l.split()
        if len(t)>=18 and len(l)>95:
            try: G[t[0]]=dict(T=int(t[1]),D=float(t[2]),eD=float(t[3]),inc=float(t[5]),ei=float(t[6]),L=float(t[7]),Rd=float(t[11]),Q=int(t[17]))
            except ValueError: pass
    return G
def load(Yd=.5,Yb=.7,cut=True):
    G=gtab(); M={}
    for l in open(P+'MassModels_Lelli2016c.mrt'):
        t=l.split()
        if len(t)==10 and t[0] in G:
            try: M.setdefault(t[0],[]).append([float(z) for z in t[1:]])
            except ValueError: pass
    out=[]
    for n,a in M.items():
        a=np.array(a); g=G[n]
        if cut and (g['Q']>2 or g['inc']<30): continue
        R,V,eV,Vg,Vd,Vb,Sd,Sb=a[:,1:].T
        g2=Vg*abs(Vg); d2=Yd*Vd*abs(Vd); b2=Yb*Vb*abs(Vb); B=g2+d2+b2
        k=(B>0)&(V>0)&((eV/V<.1) if cut else True)
        if k.sum()<(3 if cut else 1): continue
        out.append(dict(name=n,**g,R=R[k],V=V[k],eV=eV[k],B=B[k],g2=g2[k],d2=d2[k],b2=b2[k],
          S=(Yd*Sd+Yb*Sb)[k],npts=len(R)))
    return out
def prep(gs,sigY=.11):
    """natural logs; J columns: distance, inclination, Yd, Yb, gas calibration"""
    for g in gs:
        g['y']=np.log(g['V']**2/g['B']); g['lg']=np.log(g['B']*1e6/(g['R']*KPC)/1e-10); g['lr']=np.log(g['R'])
        n=len(g['R']); o=np.ones(n); fd,fb,fg=g['d2']/g['B'],g['b2']/g['B'],g['g2']/g['B']
        sD=g['eD']/g['D']; si=np.radians(g['ei'])/np.tan(np.radians(g['inc']))
        sy=sigY*LN10
        g['Jy']=np.c_[-o*sD,-2*si*o,-fd*sy,-fb*sy,-fg*.1]
        g['Jg']=np.c_[0*o,0*o,fd*sy,fb*sy,fg*.1]
        g['Jr']=np.c_[o*sD,0*o,0*o,0*o,0*o]
        g['ls']=np.log(np.maximum(g['S'],1e-9)); g['Js']=np.c_[0*o,0*o,o*sy,0*o,0*o]
        g['ey']=2*g['eV']/g['V']; g['dl']=abs(g['lr'][:,None]-g['lr'][None])
    return gs
def xJ(g,mode,th):
    if mode=='S': return g['ls'],g['Js']
    c,s=np.cos(th),np.sin(th); return c*g['lg']-s*g['lr'],c*g['Jg']-s*g['Jr']
def law(x,p):  # floor + slope*soft-knee
    A,s,x0,w=p[0],p[1],p[2],np.exp(p[3]); u=(x0-x)/w
    return A+s*w*np.logaddexp(0,u), -s/(1+np.exp(-np.clip(u,-500,500)))
def nll(p,gs,mode,th,each=False,W=None):
    sc,ell,sw=np.exp(p[4:7]); t=th if th is not None else p[7]; L=[]
    for g in gs:
        x,Jx=xJ(g,mode,t); f,fp=law(x,p); r=g['y']-f; J=g['Jy']-fp[:,None]*Jx
        C=J@J.T+sc**2*np.exp(-g['dl']/ell); C[np.diag_indices(len(r))]+=g['ey']**2+sw**2
        try: c=np.linalg.cholesky(C)
        except np.linalg.LinAlgError: L.append(1e4);continue
        z=np.linalg.solve(c,r); L.append(.5*z@z+np.log(np.diag(c)).sum())
    L=np.array(L)
    if each: return L
    pr=.5*((p[3]-0)/1.0)**2+.5*((p[5]-0)/1.)**2+.5*(p[0]/.3)**2+.5*((p[6]+3.5)/1.5)**2
    return (L.sum() if W is None else W@L)+pr
def fit(gs,mode='g',th=0.,p0=None,W=None,maxiter=60):
    if p0 is None:
        t=th if th is not None else 0.
        X=np.concatenate([xJ(g,mode,t)[0] for g in gs])
        p0=[0,.5,np.percentile(X,75),0,np.log(.25),0,-3]
        if th is None: p0=p0+[0.]
    r=minimize(nll,p0,args=(gs,mode,th,False,W),method='L-BFGS-B',options=dict(maxiter=maxiter,ftol=1e-7))
    return r.x,r.fun
