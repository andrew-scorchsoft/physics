"""True retarded wave on flat FRW (own characteristic solver) against the averaged count-only rule.
2D: G=psi, psi_uv=-(m^2a^2/4)psi, psi=1/2 on the cone.
4D: chi=a phi; tail f of r*chi obeys f_uv=-(1/4)(m^2a^2-(1-6xi)a''/a)f, f=0 at r=0,
    d_v f=-(M/4)/(4pi) on the cone. Minimal coupling xi=0 unless said.
Rule averages, infinite density: 2D (1/2)J0(m tau_V); 4D -m J1(m tau_V)/(4 pi tau_V)."""
import numpy as np
from scipy.special import j0,j1,jn_zeros,lpmv
def bg(kind,H):
    # conformal scale factor, start eta, a''/a (conformal), chosen so H=da/dt/a=H at the start
    if kind=='dS':  return (lambda e:1/(1-H*e)),(lambda e:2*H*H/(1-H*e)**2),1/H
    if kind=='rad': return (lambda e:1+H*e),(lambda e:0*e),1e9
    if kind=='mat': return (lambda e:(1+H*e/2)**2),(lambda e:(H*H/2)/(1+H*e/2)**2),1e9
    if kind=='flat':return (lambda e:1+0*e),(lambda e:0*e),1e9
def solve(kind,H,m,E,N,dim,xi=0.):
    a,app,_=bg(kind,H); h=E/N                       # u,v in [0,E]; eta=(u+v)/2 since 1->x comoving
    M=lambda e:m*m*a(e)**2-((1-6*xi)*app(e) if dim==4 else 0)
    # anti-diagonal sweep: P[j] value at (i=k-j, j), v index j>=i. r=(v-u)/2
    if dim==4:
        e=np.arange(N+1)*h/2; Mi=M((np.arange(N)+.5)*h/2)
        edge=np.concatenate([[0],-np.cumsum(Mi)*h/(16*np.pi)])
    else: edge=np.full(N+1,.5)
    out=np.zeros(N+1); out[0]=edge[0]
    full=lambda:np.zeros(N+2)
    P2=full();P1=full(); P2[0]=edge[0]; P1[1]=edge[1]; 
    if dim==2:P1[0]=edge[1]
    for k in range(2,2*N+1):
        lo=(k+1)//2; hi=min(k,N); j=np.arange(lo,hi+1); i=k-j
        P=full(); s=i>=1; jj=j[s]
        # neighbours (i-1,j)->P1[j], (i,j-1)->P1[j-1], (i-1,j-1)->P2[j-1]
        q=h*h/8*M((k-1)*h/2)
        A=P1[jj]; B=P1[jj-1].copy()
        if k%2==0 and dim==2: B[0]=A[0]              # mirror symmetry at i=j
        val=(1-q)*(A+B)-P2[jj-1]
        if k%2==0 and dim==4: val[0]=0.
        P[jj]=val
        if k<=N: P[k]=edge[k]
        if k%2==0: out[k//2]=P[k//2] if dim==2 else P[k//2+1]/h if k//2+1<=min(k,N) else np.nan
        P2,P1=P1,P
    eta=np.arange(N+1)*h
    if dim==4:                                       # point (n-1,n+1): r=h, eta=n h
        out[0]=np.nan; out=out/(a(eta)*a(0))
    return eta,out
def taus(kind,H,eta,dim):
    a,_,_=bg(kind,H); x,w=np.polynomial.legendre.leggauss(40); tau=[];V=[];Hm=[]
    d=dim-1; wd=2 if dim==2 else 4*np.pi/3; k=.5 if dim==2 else np.pi/24
    for E in eta:
        tau.append((a(E*(x+1)/2)*w).sum()*E/2)
        s=0
        for lo in(0,E/2):
            y=lo+E*(x+1)/4; r=np.minimum(y,E-y); s+=(a(y)**dim*wd*r**d*w).sum()*E/4
        V.append(s)
        z=E/2;e=1e-5; Hm.append((a(z+e)-a(z-e))/(2*e)/a(z)**2)
    return np.array(tau),(np.array(V)/k)**(1/dim),np.array(Hm)
if __name__=='__main__':
    # solver check: 2D de Sitter against the Legendre function; flat 4D against Bessel
    import mpmath as mp
    m,H=1.,.15; eta,g=solve('dS',H,m,.8/H,3000,2); t,_,_=taus('dS',H,eta[[600,1500,3000]],2)
    nu=mp.mpc(-.5,mp.sqrt(m*m/H/H-.25))
    print('2D dS solver vs (1/2)P_nu(cosh H tau):',[(round(float(T),3),round(float(g[i]),6),round(float(mp.re(mp.legenp(nu,0,mp.cosh(H*T),type=3))/2),6)) for i,T in zip((600,1500,3000),t)])
    eta,g=solve('flat',0,1.,12.,3000,4); i=np.array([500,1500,2900]); print('4D flat solver vs Bessel:',g[i],-j1(eta[i])/(4*np.pi*eta[i]))
    print()
    print('Phase of the averaged rule minus phase of the true wave, read at the zeros of the true wave (radians).')
    print('lead = m c H^2 tau^3;  full = lead + (1/6-xi) R tau/(2m);  exact V = m(tau_V-tau)')
    c={(2,'dS'):-1/48,(2,'rad'):1/48,(2,'mat'):1/96,(4,'dS'):-1/24,(4,'rad'):1/40,(4,'mat'):1/120}
    Af={'dS':1,'rad':-1,'mat':-.5}
    for dim in(2,4):
        for kind in('dS','rad','mat'):
            H=.02; m=1.; E={'dS':.36/H,'rad':28.,'mat':28.}[kind]; 
            eta,g=solve(kind,H,m,E,4000,dim)
            z=[i for i in range(2,len(g)-1) if g[i]*g[i+1]<0]
            ez=np.array([eta[i]+(eta[i+1]-eta[i])*g[i]/(g[i]-g[i+1]) for i in z])
            tau,tv,Hm=taus(kind,H,ez,dim); J=jn_zeros(0 if dim==2 else 1,len(ez))
            R=(2*Af[kind] if dim==2 else 6*(1+Af[kind]))*Hm**2
            lead=m*c[dim,kind]*Hm**2*tau**3
            print(f'{dim}D {kind}: H=0.02 at the start, m=1')
            for q in range(0,len(ez),2 if len(ez)<8 else 2):
                print(f'   m tau={tau[q]:6.2f}  measured {m*tv[q]-J[q]:+.5f}  lead {lead[q]:+.5f}  full {lead[q]+R[q]*tau[q]/12/m:+.5f}  exact V {m*(tv[q]-tau[q]):+.5f}')
