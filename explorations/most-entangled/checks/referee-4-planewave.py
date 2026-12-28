"""Referee 4. Flat space, finite ball, an EXACT vacuum solution.   Run: python referee-4-planewave.py   (2 s)
ds2 = -2dU dV + e H(U)(x^2-y^2) dU^2 + dx^2 + dy^2 is Ricci-flat for any profile H, with sqrt(-g) = 1. It contains every l >= 2 and
both parities. Diamond of p = (t=-R), q = (t=+R). Both light cones are known exactly from A''= +-eH A, so nothing here uses
Raychaudhuri, the slide, or the relation between shear and field. E = area - (3/R^2) V4, G = 1.
  E[S0]      : S0 = where the two cones cross; second-order part by finite differences in e
  edge move  : first-order push g at S0 (read off the exact cones, from either cone), then dE = -sum_l g_l^2/((l-1)(l+2))
  -4K        : -(1/4) sum int (R^2-r^2)/(2R) [phidot^2 + phi'^2 + l(l+1) phi^2/r^2]/2 dr, phi = sqrt(8/(lam mu)) r^3 (E_rr or B_rr)
g(k)+g(l) = 0 says the edge isn't pushed in time, so one spatial shift makes it stationary in both null directions."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lpmv, factorial
R=1.; h0=np.sqrt(2)*R; Up,Uq=-h0/2,h0/2; c3=3/R**2
w,ww=np.polynomial.legendre.leggauss(60); Us=w*h0/2          # U on the edge; cos(theta) = -w
def sol(H,sg,start,sgn_start=1.):
    f=lambda U,y:[y[1],sg*H(U)*y[0]]
    end=Uq if start<0 else Up
    s=solve_ivp(f,(start,end),[0.,sgn_start],method='DOP853',rtol=3e-14,atol=1e-16,dense_output=True); return s.sol
def geometry(e,prof):
    H=lambda U:e*prof(U)
    Ax,Ay,Bx,By=sol(H,1,Up),sol(H,-1,Up),sol(H,1,Uq,-1.),sol(H,-1,Uq,-1.)   # B>0 inside
    P=lambda S,U:S(U)[1]/S(U)[0]
    Px,Py,Qx,Qy=P(Ax,Us),P(Ay,Us),P(Bx,Us),P(By,Us); al,be=Px-Qx,Py-Qy
    V4=np.sum(ww*h0/2*np.pi*h0**2/np.sqrt(al*be))
    psi=np.arange(48)*2*np.pi/48; C,S=np.cos(psi)[:,None],np.sin(psi)[:,None]
    x,y=np.sqrt(2*h0/al)*C,np.sqrt(2*h0/be)*S; xu=-.5*x*(-Px**2+Qx**2)/al; yu=-.5*y*(-Py**2+Qy**2)/be
    xs,ys=-np.sqrt(2*h0/al)*S,np.sqrt(2*h0/be)*C; h=H(Us)
    Vu=x*xu*Px+y*yu*Py+.5*x*x*(h-Px**2)+.5*y*y*(-h-Py**2); Vs=x*xs*Px+y*ys*Py
    guu=-2*Vu+h*(x*x-y*y)+xu**2+yu**2; gus=-Vs+xu*xs+yu*ys; gss=xs**2+ys**2
    A=np.sum(np.sqrt(guu*gss-gus**2)*ww)*h0/2*2*np.pi/48
    # push of the edge by a unit null step, per unit solid angle, from each cone
    kap=2/((Px-Qx)**2*x*x+(Py-Qy)**2*y*y)
    IA=np.array([gl(lambda t:Ax(t)[0]*Ay(t)[0],Up,U) for U in Us]); IB=np.array([gl(lambda t:Bx(t)[0]*By(t)[0],U,Uq) for U in Us])
    gk=(Ax(Us)[0]*Ay(Us)[0]*kap*(Qx+Qy)+c3*IA)/((Us-Up)/R)**3
    gl_=(Bx(Us)[0]*By(Us)[0]*kap*(Px+Py)-c3*IB)/((Uq-Us)/R)**3
    return A-c3*V4,A,V4,(gk*np.cos(2*psi)[:,None]).mean(0)*2,(gl_*np.cos(2*psi)[:,None]).mean(0)*2,gk.mean(0)
xg,wg=np.polynomial.legendre.leggauss(24)
def gl(f,a,b): return np.sum(wg*f((a+b)/2+(b-a)/2*xg))*(b-a)/2
ct=-w
def Th(l,z): return np.sqrt((2*l+1)/(2*np.pi)*factorial(l-2)/factorial(l+2))*lpmv(2,l,z)     # Th(l) cos(2phi) is normalised on the sphere
L=range(2,22)
def K4(prof,dprof):
    z,wz=np.polynomial.legendre.leggauss(80); r,wr=(xg+1)/2*R,wg/2*R; tot=0; parts={}
    for l in L:
        lam,mu=l*(l+1),(l-1)*(l+2); N=np.sqrt(8/(lam*mu)); ang=np.pi*wz*Th(l,z)*(1-z*z)*(-.5)
        U=-np.outer(r,z)/np.sqrt(2); f=prof(U)@ang; fr=(dprof(U)*(-z/np.sqrt(2)))@ang; ft=(dprof(U)/np.sqrt(2))@ang
        ph,phr,pht=N*r**3*f,N*(3*r**2*f+r**3*fr),N*r**3*ft
        parts[l]=2*(-.25)*np.sum(wr*(R*R-r*r)/(2*R)*.5*(pht**2+phr**2+lam*ph**2/r**2)); tot+=parts[l]        # factor 2: electric + magnetic
    return tot,parts
print('flat: A/(4 pi) =',geometry(0.,np.cos)[1]/4/np.pi,' V4/(2pi/3) =',geometry(0.,np.cos)[2]/(2*np.pi/3))
print(f"{'profile':>22} {'E2[S0]':>14} {'edge move':>14} {'E2 at edge*':>14} {'-4K':>14} {'ratio':>13} {'l=2 share':>9} {'g(k)+g(l)':>10} {'g, l=0':>8}")
for name,f,df in (('constant',lambda U:1+0*U,lambda U:0*U),('cos(2U+0.7)',lambda U:np.cos(2*U+.7),lambda U:-2*np.sin(2*U+.7)),('cos(5U+0.3)',lambda U:np.cos(5*U+.3),lambda U:-5*np.sin(5*U+.3)),('exp(-4(U-.2)^2)',lambda U:np.exp(-4*(U-.2)**2),lambda U:-8*(U-.2)*np.exp(-4*(U-.2)**2))):
    e0=geometry(0.,f); d2=[]; gs=[]
    for e in (.04,.02):
        a,b=geometry(e,f),geometry(-e,f); d2.append((a[0]+b[0]-2*e0[0])/(2*e*e)); gs.append([(a[i]-b[i])/(2*e) for i in (3,4,5)])
    E2=(4*d2[1]-d2[0])/3; g,g2,g0=[(4*gs[1][i]-gs[0][i])/3 for i in range(3)]
    mv=-sum((np.pi*np.sum(ww*Th(l,ct)*g))**2/((l-1)*(l+2)) for l in L)
    k,parts=K4(f,df)
    print(f"{name:>22} {E2:14.10f} {mv:14.10f} {E2+mv:14.10f} {k:14.10f} {(E2+mv)/k:13.9f} {parts[2]/k:9.4f} {abs(g+g2).max():10.1e} {abs(g0).max():8.0e}")
