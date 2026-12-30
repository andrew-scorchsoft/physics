"""Assemble the unfixed 50-parameter spin-0 pencil, gauge directions, physical modes."""
from core import *
import scipy.linalg as sl
class Modes:
    def __init__(s,bg):
        s.b=bg; n=bg.n
        s.T0=bg.inv(0,0); s.T1=bg.inv(1,0); s.TS=bg.inv(2,1); s.T2=bg.inv(2,0); s.T3=bg.inv(3,0)
        s.blocks=[('a',s.T0),('b',s.T0),('B',s.T1),('h',s.TS),('c3',s.T3),('c12',s.T2)]
        s.off={};k=0
        for nm,t in s.blocks: s.off[nm]=k; k+=len(t)
        s.N=k
    def expand(s,u,Del):
        """coefficients -> (h,c) frame components at phi=1"""
        b=s.b;L=b.L;n=b.n
        h=np.zeros((11,11,n),dtype=complex if np.iscomplexobj(u) or np.iscomplexobj(Del) else float); c=np.zeros((11,11,11,n),dtype=h.dtype)
        o=s.off; HH=np.diag([Del/L**2,-Del/L**2,-Del/L**2,-Del/L**2,Del**2/L**2])   # nabla nabla phi (frame; eta_ij*(-Del))
        for i,t in enumerate(s.T0):
            h[:5,:5]+=u[o['a']+i]*eta[:5,:5,None]*t+u[o['b']+i]*HH[:,:,None]*t
        for i,t in enumerate(s.T1):
            v=u[o['B']+i]*t*Del/L; h[4,5:]+=v; h[5:,4]+=v
        for i,t in enumerate(s.TS): h[5:,5:]+=u[o['h']+i]*t
        for i,t in enumerate(s.T3): c[5:,5:,5:]+=u[o['c3']+i]*t
        for i,t in enumerate(s.T2):
            v=u[o['c12']+i]*t*Del/L; c[4,5:,5:]+=v; c[5:,4,5:]-=v; c[5:,5:,4]+=v
        return h,c
    def project(s,dX,dM,Del):
        """decompose covariant equation tensors on the invariant basis: X_mn=A g phi+B nabla nabla phi, ..."""
        L=s.b.L; r=[]; bad=[]
        X=dX[:5,:5]
        B=(X[4,4]-X[1,1])/((Del**2+Del)/L**2); A=X[1,1]+B*Del/L**2
        HH=np.diag([Del/L**2,-Del/L**2,-Del/L**2,-Del/L**2,Del**2/L**2])
        bad.append(abs(X-eta[:5,:5,None]*A-HH[:,:,None]*B).max())
        r+=[np.vdot(t,A) for t in s.T0]+[np.vdot(t,B) for t in s.T0]
        bad.append(abs(dX[:4,5:]).max())
        Y=dX[4,5:]/(Del/L); r+=[(t*Y).sum() for t in s.T1]; Z=Y-sum((t*Y).sum()*t for t in s.T1); bad.append(abs(Z).max())
        for nm,T,tt in [('h',dX[5:,5:],s.TS),('c3',dM[5:,5:,5:],s.T3),('c12',dM[4,5:,5:]/(Del/L),s.T2)]:
            p=[(t*T).sum() for t in tt]; r+=p; bad.append(abs(T-sum(q*t for q,t in zip(p,tt))).max())
        bad.append(max(abs(dM[:4]).max(),abs(dM[4,4]).max()))
        s.bad=max(bad); return np.array(r)
    def E(s,Del,trrev=True):
        """50x50 matrix of the trace-reversed Einstein + 3-form equations at given Delta"""
        cols=[];w=0;cs=0
        for i in range(s.N):
            u=np.zeros(s.N);u[i]=1
            h,c=s.expand(u,Del); dX,dE,dM,dG=s.b.lin(h,c,Del)
            cols.append(s.project(dX if trrev else dE,dM,Del)); w=max(w,s.bad); cs=max(cs,s.b.CS)
        s.leak=w; s.cs=cs
        return np.array(cols).T
    def fit(s,trrev=True,deg=2):
        """E as polynomial in m^2 (L^2 units: x=m^2L^2)"""
        L2=s.b.L2; D=[4.7,5.3,6.1,-1.9,7.2][:deg+2]; xs=[d*(d-4) for d in D]
        Es=[s.E(d,trrev) for d in D]
        V=np.array([[x**k for k in range(deg+1)] for x in xs[:-1]]); co=np.tensordot(np.linalg.inv(V),np.array(Es[:-1]),1)
        s.fiterr=abs(sum(co[k]*xs[-1]**k for k in range(deg+1))-Es[-1]).max()
        return co
    def gauge(s):
        """pure-gauge directions in coefficient space (m^2 independent).  params: k (xi_mu=k d_mu phi), k_m (xi_m=k_m phi),
        Lam_mn phi, Lam_{mu m}=l_m d_mu phi"""
        b=s.b; n=b.n; o=s.off; G=[]; Gi=b.G[5:,5:,5:,5:]
        ex=lambda T,p: b.D(T,p,0.)      # internal covariant derivative (Del=0 kills AdS part)
        def pad(t,p):
            z=np.zeros((11,)*p+(n,)); z[(slice(5,None),)*p]=t; return z
        co=lambda tt,T:[(t*T).sum() for t in tt]
        I=(slice(5,None),)
        for t in s.T0:
            g=np.zeros(s.N); g[o['b']:o['b']+len(s.T0)]=[2*np.vdot(q,t) for q in s.T0]
            g[o['B']:o['B']+len(s.T1)]=co(s.T1,ex(pad(t,0),0)[5:]); G.append(('k',g))
        for t in s.T1:
            g=np.zeros(s.N); g[o['B']:o['B']+len(s.T1)]=co(s.T1,t)
            Dt=ex(pad(t,1),1)[5:,5:]; g[o['h']:o['h']+len(s.TS)]=co(s.TS,Dt+Dt.transpose(1,0,2))
            g[o['c3']:o['c3']+len(s.T3)]=co(s.T3,np.einsum('qmnp,qa->mnpa',Gi,t)); G.append(('km',g))
        for t in s.T2:
            g=np.zeros(s.N); g[o['c3']:o['c3']+len(s.T3)]=co(s.T3,3*antisym(ex(pad(t,2),2)[5:,5:,5:],3))
            g[o['c12']:o['c12']+len(s.T2)]=co(s.T2,t); G.append(('Lmn',g))
        for t in s.T1:   # Lam_{mu m}=l_m d_mu phi ; (dLam)_{mu m n}= -(D_m l_n-D_n l_m) d_mu phi
            Dt=ex(pad(t,1),1)[5:,5:]; g=np.zeros(s.N); g[o['c12']:o['c12']+len(s.T2)]=co(s.T2,-(Dt-Dt.transpose(1,0,2))); G.append(('Lmum',g))
        M=np.array([g for _,g in G]).T; u,sv,_=np.linalg.svd(M); r=(sv>1e-9).sum(); s.gsv=sv
        s.Gau=u[:,:r]; s.Comp=u[:,r:]; return M
    def spectrum(s,seeds=(0,1),tol=1e-6):
        """finite eigenvalues of the full rectangular pencil modulo gauge, by random row compression (no gauge fixing,
        no constraint elimination).  Returns eigenvalues common to both random compressions, with full-pencil kernel dims."""
        co=s.fit(); Gm=s.gauge(); s.co=co
        s.gres=max(abs(c@s.Gau).max() for c in co)
        cr=[c@s.Comp for c in co]; K=cr[0].shape[1]; res=[]
        for sd in seeds:
            R=np.linalg.qr(np.random.default_rng(sd).normal(size=(s.N,s.N)))[0][:K]
            c=[R@x for x in cr]
            if abs(c[2]).max()<1e-10: A,B=c[0],-c[1]
            else:
                I=np.eye(K);Z=0*I; A=np.block([[Z,I],[c[0],c[1]]]); B=np.block([[I,Z],[Z,-c[2]]])
            w=sl.eig(A,B,right=False); res.append(w[np.isfinite(w)&(abs(w)<1e5)])
        s.quad=abs(cr[2]).max()
        cand=[z for z in res[0] if min(abs(res[1]-z))<tol*max(1,abs(z))]
        s.res=res
        out=[]
        for z in sorted(cand,key=lambda z:z.real):
            sv=np.linalg.svd(cr[0]+cr[1]*z+cr[2]*z*z,compute_uv=False); out.append((z,sv[-1],(sv<1e-6).sum()))
        return out
    def pencil_x(s,x): return s.co[0]+s.co[1]*x+s.co[2]*x*x
