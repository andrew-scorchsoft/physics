"""Pulsating source, exact retarded fields outside. Signature (-+++), G=c=1.
T00 = M g + d_i d_j(q_ij g), T0i = -d_j(q'_ij g), Tij = q''_ij g, (upper indices), exactly conserved for any q_ij(t).
Compare what a sphere of instruments reads at each instant: (1) linear GR curl-type surface term, (2) mean radial tide,
(3) monopole of a massless scalar sourced by -T. Fields differentiated symbolically, spheres integrated numerically."""
import sympy as sp, numpy as np
t,x,y,z=sp.symbols('t x y z',real=True); X=(t,x,y,z); r=sp.sqrt(x*x+y*y+z*z); M=1
rng=np.random.default_rng(3); A=rng.normal(size=(3,3)); A=np.round((A+A.T)/2,3)+np.diag([.6,.9,.7]); W=np.round(rng.uniform(.6,1.6,(3,3)),3); W=(W+W.T)/2
q=lambda i,j,s: A[i,j]*sp.sin(W[i,j]*s+i+j)*sp.Rational(3,10)
u=t-r; D=lambda f,i: sp.diff(f,X[i+1])
hb=sp.zeros(4)                                   # trace reversed, upper indices
hb[0,0]=4*M/r+4*sum(D(D(q(i,j,u)/r,i),j) for i in range(3) for j in range(3))
for i in range(3):
    v=-4*sum(D(sp.diff(q(i,j,u),t)/r,j) for j in range(3)); hb[0,i+1]=hb[i+1,0]=v
    for j in range(3): hb[i+1,j+1]=4*sp.diff(q(i,j,u),t,2)/r
eta=sp.diag(-1,1,1,1); trb=sum(eta[i,i]*hb[i,i] for i in range(4))
h=eta*(hb-eta*trb/2)*eta
# scalar: box phi = T(trace) -> with -T = T00 - Tii ; phi = (1/4pi) int(-T)/|..| ; report 4 pi r <phi>
phi=(hb[0,0]-sum(hb[i,i] for i in (1,2,3)))/4
P=sp.lambdify((t,x,y,z),phi,'numpy')
d=lambda f,*k: sp.diff(f,*[X[j] for j in k])
adm=[sum(d(h[i,j],j)-d(h[j,j],i) for j in (1,2,3)) for i in (1,2,3)]
F=sp.lambdify((t,x,y,z),adm,'numpy',cse=True)
Rm=[[-(d(h[0,0],i,j)+d(h[i,j],0,0)-d(h[0,i],0,j)-d(h[0,j],0,i))/2 for j in (1,2,3)] for i in (1,2,3)]
Rf=sp.lambdify((t,x,y,z),Rm,'numpy',cse=True)
c,wc=np.polynomial.legendre.leggauss(14); ph=np.arange(28)*2*np.pi/28
C,Ph=np.meshgrid(c,ph,indexing='ij'); w=np.repeat(wc[:,None],28,1)*2*np.pi/28
n=np.array([np.sqrt(1-C**2)*np.cos(Ph),np.sqrt(1-C**2)*np.sin(Ph),C]); r0=2.0
print(" t     surface term/M   mean tide reading/M   scalar monopole/M   M-(2/3)q''_kk")
qdd=sp.lambdify(t,sum(sp.diff(q(i,i,t),t,2) for i in range(3)))
for tt in np.linspace(0,9,10):
    T=np.full_like(C,tt); p=r0*n
    a=np.array([np.broadcast_to(f,C.shape) for f in F(T,*p)]); s1=(w*(a*n).sum(0)).sum()*r0**2/(16*np.pi)
    Q=np.array([[np.broadcast_to(f,C.shape) for f in row] for row in Rf(T,*p)])
    s2=-(w*np.einsum('iab,jab,ijab->ab',n,n,Q)).sum()/(4*np.pi)*r0**3/2
    s3=(w*P(T,*p)).sum()/(4*np.pi)*r0
    print(f"{tt:4.1f}  {s1:14.10f}  {s2:16.10f}  {s3:17.10f}  {M-2/3*qdd(tt-r0):15.10f}")

# Scalar-tensor: rods and clocks see only H = h + c phi eta (c=1 here). Compare mean radial tide and mean radial WEYL tide.
H=h+phi*eta; up=lambda i:eta[i,i]
def Riem(a,b,e,g_): return (d(H[a,g_],b,e)+d(H[b,e],a,g_)-d(H[a,e],b,g_)-d(H[b,g_],a,e))/2
Ric=lambda b,g_: sum(up(a)*Riem(a,b,a,g_) for a in range(4))
R=[[Ric(i,j) if j>=i else None for j in range(4)] for i in range(4)]; S=sum(up(i)*R[i][i] for i in range(4))
e_=[[Riem(0,i,0,j) for j in (1,2,3)] for i in (1,2,3)]
C_=[[e_[i-1][j-1]-(eta[0,0]*R[min(i,j)][max(i,j)]+eta[i,j]*R[0][0])/2+S/6*eta[0,0]*eta[i,j] for j in (1,2,3)] for i in (1,2,3)]
fe=sp.lambdify((t,x,y,z),e_,'numpy',cse=True); fc=sp.lambdify((t,x,y,z),C_,'numpy',cse=True)
print("scalar-tensor: t, tide of the physical metric /M, Weyl part /M")
for tt in (0,1,2,3,5,8):
    T=np.full_like(C,tt); o=[]
    for f in (fe,fc):
        Q=np.array([[np.broadcast_to(g,C.shape) for g in row] for row in f(T,*(r0*n))]); o.append(-(w*np.einsum('iab,jab,ijab->ab',n,n,Q)).sum()/(4*np.pi)*r0**3/2)
    print(f"{tt:4.1f} {o[0]:14.10f} {o[1]:14.10f}")
