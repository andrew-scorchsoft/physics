# transverse eigenvalue M0^2(lambda,Delta) on exact bare solution. y=1-xi^2 in [0,1]
# q^2 a^2 + s(s+1) = M0^2  for Phi ~ eta^s phi(xi)
from sol import cheb; import numpy as np, scipy.linalg as sl, mpmath as mp
def M0(L,De,N=40,k=1):
    y,D=cheb(N); D2=D@D      # y=1 axis, y=0 boundary; xi^2=1-y
    # f(xi) with xi^2=1-y ; sqrt(-g)g^{xx}: in xi: w=1/(L^2 y^2); sqrt g ~ w^2*2L*xi ; g^xx=f/(4 L^2 w)
    f=1+y+(L-1)*y**2*(2-(L+3)*(1-y)); fp=1+(L-1)*(2*y*(2-(L+3)*(1-y))+y**2*(L+3))
    # Lap phi=(1/(w^2 xi)) d_xi( w xi f/(4L^2) phi_xi )... d_xi=-2 xi d_y, xi^2=1-y
    # = (y^4 L^4)(1/xi)(-2xi) d_y( (1/(L^2y^2)) xi f/(4L^2) (-2 xi) phi_y ) = y^4 d_y( (1-y) f phi_y / y^2 )
    # phi=y^De psi ; eq: y^4 (h phi'/y^2)' - m2 phi + kap L^2 y^2 phi=0, h=(1-y)f
    h=(1-y)*f; hp=-f+(1-y)*fp; m2=De*(De-3)
    # y^2 h phi''+ (y^2 hp-2 y h) phi' - m2 phi
    c2=y**2*h; c1=y**2*hp-2*y*h
    # divide by y^De : phi'=y^De(psi'+De psi/y), phi''= y^De(psi''+2De psi'/y+De(De-1)psi/y^2)
    hm=(h-1)/np.where(y==0,1,y) ; hm[-1]=fp[-1]-f[-1]  # h=1+hm*y
    hm=np.where(y==0,hp,hm)
    a2=y*h; a1=2*De*h+y*hp-2*h; # after dividing whole eq by y
    a0=De*(De-1)*hm+De*hp-2*De*hm  # (De(De-1)h -2De h +De y hp - m2)/y ; h=1 part: De(De-1)-2De-De(De-3)=0
    A=np.diag(a2)@D2+np.diag(a1)@D+np.diag(a0); B=-np.diag(L**2*y)
    w=sl.eigvals(A,B); w=w[np.isfinite(w)]; w=np.sort(w[(abs(w.imag)<1e-6)&(abs(w)<1e6)].real); return w[:k]
if __name__=='__main__':
    Ls=(np.sqrt(33)-3)/2; aa=lambda L:np.sqrt((L-1)*(L+3))/L**2
    print('AdS check',[M0(1.0,d)[0] for d in(2,4,6,8)],'expect',[d*(d-1) for d in(2,4,6,8)])
    for De in (2,4,6,8):
        print('Delta',De,'convergence M0^2 at a_max:',[M0(Ls,De,N)[0] for N in(16,24,32,48)])
        m=M0(Ls,De)[0]; am=aa(Ls)
        print('  at a_max: q_static=%.5f (%.4f q_W)   q_BF=%.5f (%.4f q_W)'%(np.sqrt(m)/am,np.sqrt(m)/am/De,np.sqrt(m+.25)/am,np.sqrt(m+.25)/am/De))
    print('lam a '+' '.join('qst/qW(%d) qBF/qW(%d)'%(d,d) for d in(2,4,6,8)))
    for L in list(np.linspace(1.02,Ls,10))+[1.6,2,2.5,3,3.5,4,4.3]:
        print('%.4f %.4f '%(L,aa(L))+' '.join('%.4f %.4f '%(np.sqrt(M0(L,d)[0])/aa(L)/d,np.sqrt(M0(L,d)[0]+.25)/aa(L)/d) for d in(2,4,6,8)))
