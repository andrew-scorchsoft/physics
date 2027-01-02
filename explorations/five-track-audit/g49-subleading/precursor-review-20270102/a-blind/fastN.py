"""double-precision LU version of kernel.py (special functions in flint); k=1 or general by finite differences.
Also splits E into main (D unshifted) and source-shift part."""
import numpy as np, math, sys, time
from flint import arb, acb, ctx
from kernel import seqs
def E(P,Q,N,c,h=0.25,W=None,shift=1.0):
    W=W or 2*math.sqrt(N)+10
    S=P+Q; n=int(W/h); ctx.prec=200+6*N
    fac=np.sum(np.log(np.arange(1,N))) if N>1 else 0
    sq=np.sqrt(np.arange(N+2.))
    norm=sum(c**i for i in range(N+1))
    X0=np.zeros((N+1,N));  # rows r, cols i : -A
    for i in range(N):
        X0[i+1,i]=-sq[i+1]
        if i>0: X0[i-1,i]=-sq[i]
    D=np.eye(N+1,N)
    tot=np.zeros(3,complex)
    R_=N if c!=0 else 0
    for j in range(-n,n+1):
        w=j*h; x=w-0.5j*S; z0=acb(w,S/2)
        phi,psi=seqs(z0,N+1)
        # scale to double: phi_i psi_j products with common scale
        sc=(z0*z0/4).exp()
        p=np.array([complex(a/sc) for a in phi[:N+1]]); q=np.array([complex(a*sc) for a in psi[:N+1]])
        F=np.outer(p,q); iu=np.triu(np.ones((N+1,N+1)),0)
        Cm=np.where(iu>0,F,F.T)
        XX=X0+x*D
        M=(XX.T@XX)+(-P*Q)*np.eye(N)+1j*P*Q*S*Cm[:N,:N]
        s1,l1=np.linalg.slogdet(M); s2,l2=np.linalg.slogdet(M[:N-1,:N-1]) if N>1 else (1,0)
        R=XX[:R_+1].T
        sol=np.linalg.solve(M,R)
        B=np.where(np.triu(np.ones((N+1,N+1)),1)>0,F.T-F,0)[:R_+1,:N]*P*Q   # r<i : phi_i psi_r - phi_r psi_i
        cr=c**np.arange(R_+1) if c!=0 else np.ones(1)
        g=np.exp(-x*x/2)*h/math.sqrt(2*math.pi)
        a=np.sum(cr*np.einsum('ri,ir->r',XX[:R_+1],sol)); b=np.sum(cr*np.einsum('ri,ir->r',B,sol))
        d=s1*np.exp(l1-fac)/N/norm*g
        tot+=np.array([d*a,d*b,g*s2*np.exp(l2-fac)])
    return tot
def C(k,N,y,su,h=0.25):
    c=-1/N if su else 0.
    u=math.sqrt(4*math.pi*y); tot=np.zeros(3,complex); eps=1e-4
    for p in range(1,int(k**.5)+1):
        if k%p: continue
        q=k//p; P=u*p;Q=u*q
        al=-2*(p+q)/(p*q)/(2 if p==q else 1); be=-2*(p-q)/(p*q)
        tot+=al*E(P,Q,N,c,h)
        if p!=q: tot+=be*(E(P*(1+eps),Q*(1-eps),N,c,h)-E(P*(1-eps),Q*(1+eps),N,c,h))/(2*eps)
    return tot
if __name__=="__main__":
    k=int(sys.argv[1]); y=float(sys.argv[2]); su=sys.argv[4]=='SU'
    for N in map(int,sys.argv[3].split(',')):
        t=time.time(); m,s,d=C(k,N,y,su)
        print(k,y,N,sys.argv[4],'C=%.10f'%(m+s-d).real,'main-disc=%.8f'%(m-d).real,'shift=%.8f'%s.real,'disc=%.6f'%d.real,round(time.time()-t,1),flush=True)
