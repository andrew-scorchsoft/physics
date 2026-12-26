# independent test on Einstein-Maxwell + MASSLESS scalar, constant potential U=-6, Z=G=exp(a phi^2) (published scalarised planar branes, arXiv:2302.04654)
# phi here is twice theirs, so exponent a' = a/4. K=1/Z. horizon b=1.
import numpy as np, warnings
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
def run(Q2,ph,a,dense=False,tol=1e-10):
    K=lambda p:np.exp(-a*p*p); Kp=lambda p:-2*a*p*K(p)
    X=-6+Q2*K(ph)/2; Xp=Q2*Kp(ph)/2; p1=2*Xp/X
    # y=[phi, P=v*phi_b/(q b^2), lnq, v=q^2 f, C]; b r phi_b = v phi_b/(q b^2)
    Ch=-X/2.0  # v'(1)=q^2 f' = -C q => C_h; 2 r_b = X/(q b^4), r=v/(q b^3) => v'(1)=X/2
    d=1e-6; b0=1-d; v0=Ch*d
    y0=[ph-p1*d, v0*p1, -p1*p1/4*d, v0, Ch+Q2*K(ph)*d]
    def F(b,y):
        if not np.isfinite(y).all() or abs(y[2])>80: return [0]*5
        p,P,lq,v,C=y; q=np.exp(lq); pb=P*q*b*b/v; u=b*b*pb*pb/4
        return [pb,Q2*Kp(p)/(2*q),u/b,2*(u/b if b>0 else 0)*v-C*b*b*q,-Q2*K(p)/q]
    ev=lambda b,y:min(30-abs(y[0]),y[2]+60,1e6-abs(y[1]))
    ev.terminal=True
    return solve_ivp(F,[b0,1e-5],y0,rtol=tol,atol=tol*1e-2,first_step=1e-7,method='Radau',dense_output=dense,events=ev,max_step=0.05)
def solve(ph,a,lo,hi,n=25):
    g=lambda Q2:run(Q2,ph,a,tol=1e-8).y[0,-1]
    xs=np.linspace(lo,hi,n); vals=[g(x) for x in xs]; out=[]
    for i in range(n-1):
        if vals[i]*vals[i+1]<0 and max(abs(vals[i]),abs(vals[i+1]))<5: out.append(brentq(g,xs[i],xs[i+1],xtol=1e-10,maxiter=60))
    return out
def analyse(Q2,ph,a,N=4000):
    s=run(Q2,ph,a,True); C0=s.y[4,-1]; Ch=-(-6+Q2*np.exp(-a*ph*ph)/2)/2
    lam=np.exp(-s.y[2,-1])                       # q(0)=1 rescale: q->lam q, C->C/lam
    H=C0/Ch; delta=Ch/1.0                        # delta=C_h/q_h with q_h=lam, C_h->C_h/lam
    delta=Ch/lam/lam; v2=delta/4; x=H-1
    b=np.linspace(4e-3,1-2e-6,N+1); m=(b[1:]+b[:-1])/2; h=np.diff(b)
    def co(b):
        p,P,lq,v,C=s.sol(b); q=np.exp(lq); K=np.exp(-a*p*p); Kp=-2*a*p*K
        pb=P*q*b*b/v; u=b*b*pb*pb/4; Cb=-Q2*K/q; vb=2*u*v/b-C*b*b*q; Pb=Q2*Kp/(2*q)
        pbb=Pb*q*b*b/v+pb*(u/b+2/b-vb/v); ub=2*u/b+b*b*pb*pbb/2
        Ab=b*Q2*(Kp*pb/q-K*u/(q*b))+Cb*u+C*ub      # (C+Cw+Cu)_b, exact
        return Ab, 2*(v/q)*u/b**2, pb
    Ab,k,pb=co(m); dg=np.zeros(N+1); of=-k/h
    dg[:-1]+=k/h-Ab*h/2; dg[1:]+=k/h-Ab*h/2
    neg=int((eigh_tridiagonal(dg,of,eigvals_only=True,select='i',select_range=(0,2))<0).sum())
    nodes=int((np.diff(np.sign(s.y[0][np.abs(s.y[0])>1e-6]))!=0).sum())
    s2=np.sign(pb[np.abs(pb)>1e-7]); cr=int((np.diff(s2)!=0).sum())
    return x,v2,.75-x/2,3/(4+x),neg,nodes,cr,lam
if __name__=='__main__':
    import sys
    for a in [float(sys.argv[1])]:
        for ph in map(float,sys.argv[2:]):
            for Q2 in solve(ph,a,.02,min(12*np.exp(a*ph*ph),400)*.999):
                if abs(run(Q2,ph,a).y[0,-1])>1e-5 or run(Q2,ph,a).t[-1]>1e-4: continue
                r=analyse(Q2,ph,a); print('a=%.2f phih=%.1f Q2=%.5f x=%.4f v2=%.5f bound=%.5f FL=%.5f neg=%d nodes=%d phib-zeros=%d q_h=%.4f'%((a,ph,Q2)+r),'sharp=%.5f'%(.75*np.exp(-2*r[0]/(3-r[0])) if r[0]<3 else 0),'OK' if r[1]>(.75*np.exp(-2*r[0]/(3-r[0])) if r[0]<3 else 0) else 'BELOW',flush=True)
