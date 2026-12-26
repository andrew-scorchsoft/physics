# double-trace hairy planar branes of 1702.00017 (n=3,d=4, BF scalar), U=-3(3+cosh(2 phi/sqrt3)) in brief's normalisation
import numpy as np
from scipy.integrate import solve_ivp
n,d=3,4; g=2/np.sqrt(3)
U=lambda p:-3*(3+np.cosh(g*p)); U1=lambda p:-3*g*np.sinh(g*p); U2=lambda p:-3*g*g*np.cosh(g*p)
def shoot(ph,dl=1e-6,lmin=-14):
    # l=ln b, b_h=1,q_h=1.  e=phi_l, lnq'=e^2/(2n), R=b^d r: R'= d R+U/(n q); (b^-d R... ) scalar: (b r phi_b)_b=U'/(q b^{n+2})
    # with r=R b^-d : (r e)_l = U'/(q b^d) -> R e' = U'/q - e*(U/(n q))   [r_l=U/(n q b^d)]
    e0=n*U1(ph)/U(ph)
    # chi: zero mode along phi_h at fixed b_h, by finite difference outside
    # e' at horizon by l'Hopital: R~ -dl*R', ignore O(dl)
    y0=[ph-dl*e0,e0,0.,-dl*U(ph)/n]
    def f(l,y):
        p,e,lq,R=y; q=np.exp(lq)
        return [e,(U1(p)-e*U(p)/n)/(q*R),e*e/(2*n),d*R+U(p)/(n*q)]
    s=solve_ivp(f,[-dl,lmin],y0,rtol=1e-11,atol=1e-14,method='LSODA',dense_output=True)
    l=np.linspace(-6,-3.5,1200)[:1] 
    out=[]
    for L in (-5.,-7.):
        p,e,lq,R=s.sol(L); b2=np.exp(2*L)
        # phi=b^2(-a l+be): phi_l=2phi - a b^2
        a=(2*p-e)/b2; be=p/b2+a*L; out.append((a,be,np.exp(lq)))
    a,be,q0=out[1]
    Ch=-U(ph)/(n*1.0)/1.0      # r_b=-C_h/b_h at horizon with q->q/q0, r->r*q0? handled below
    # normalise q(0)=1: q=q/q0; f(0)=1: r=q f/b^d ->R(0)=q0... R0 must equal q(0)
    R0=s.sol(-7.)[3]
    return a,be,q0,R0,s,out
rows=[]
def th(ph):
    a,be,q0,R0,s,out=shoot(ph)
    # time rescale: original q s.t. R=q f. If f(0)=N then t rescale; C_h b_h^d-type: R=2n vB^2 = -U_h/n... 
    # f=R/q, |f_b| at hor = |R_l| = |U_h|/n (q_h=1); T prop sqrt: metric f(-dt^2+dz^2): b_z=q f. z,t common scale: z->z/N => f->N^2 f, q->q/N. need f(0)=1,q(0)=1: N=q0, check R0/q0=1/q0^2
    chk=(R0/q0)*q0**2
    T=(abs(U(ph))/n)*q0/(4*np.pi)   # -f_b q /(4pi): T=|f_z|/4pi=|f_b| q=... f_b->N^2, q_h->1/N => N
    return a,be,T,chk
if __name__=="__main__":
    phs=np.concatenate([np.arange(.1,1,.1),np.arange(1,6.1,.25)])
    print(" phi_h   alpha1    z=b/a(+ln)   chk   u_h   cs2(family)  (1-u_h)/3 bound")
    for ph in phs:
        h=1e-3
        A=[th(ph+k*h) for k in(-1,0,1)]
        a,be,T,chk=A[1]
        # beta/alpha=lam: ln b_h = lam - be1/a1 (alpha=a1/bh^2, beta=(be1+a1 ln bh)/bh^2)
        z=[x[1]/x[0] for x in A]; 
        dlnbh=-(z[2]-z[0])/(2*h); dlnT1=(np.log(A[2][2])-np.log(A[0][2]))/(2*h)
        cs2=(dlnT1-dlnbh)/(-n*dlnbh)
        # stability: chi0 = dphi/dphi_h at fixed bh ; asymptotic a0,be0; stable iff nodeless(a0>0) and lam>be0/a0 at bh=1 (lam=z)
        a0=(A[2][0]-A[0][0])/(2*h); b0=(A[2][1]-A[0][1])/(2*h)
        s1=shoot(ph+h)[4];s0=shoot(ph-h)[4]; L=np.linspace(-13.5,-1e-5,4000)
        c=(s1.sol(L)[0]-s0.sol(L)[0])/(2*h)/np.exp(2*L); nod=int((np.diff(np.sign(c))!=0).sum())
        neg=max(nod,1 if a0<0 else 0)+(1 if (a0>0 and z[1]<b0/a0) else 0)  # a0<0: chi0 has a node at ln b=b0/a0, beyond the grid
        e=n*U1(ph)/U(ph); uh=e*e/(2*n)
        print("%5.2f %9.5f %9.5f %8.5f %7.4f %9.5f %9.5f  b0/a0=%8.4f nodes=%d  neg=%d %s"%(ph,a,z[1],chk,uh,cs2,(1-uh)/3,b0/a0,nod,neg,"no negative mode" if neg==0 else "unstable"))
