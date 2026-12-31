"""Ordered disk wb(oo) V_mu(1) V_nu(x) w(0) with D5/D9 momenta, a'=1. s=-(k_1+k_x)^2 (gluon channel), t=-(k_x+k_0)^2.
<i dX i dX>_tw*(2/a') = (1+x)/(2 sqrt x (1-x)^2); <psi^mu psi^nu>_S = d(1+x)/(2 sqrt x(1-x)) + (1/2)G/sqrt x, G=2(psi0^mu psi0^nu)_antisym
Integrand (1-x)^-s x^-t { (1+eta s) d (1+x)/(2sqrtx(1-x)^2) + eta s (1/2) G/(sqrtx (1-x)) }, eta=+1 forced by tachyon decoupling at s=-1."""
from mpmath import *
import numpy as np
mp.dps=20
s,t=mpf('-1.4'),mpf('-.3');u=-s-t
Id=quad(lambda x:(1-x)**(-s-2)*x**(-t-.5)*(1+x)/2*(1+s),[0,.5,1]); Ig=quad(lambda x:s/2*(1-x)**(-s-1)*x**(-t-.5),[0,.5,1])
R=lambda s,t:gamma(.5-t)*gamma(1-s)/gamma(.5-s-t)
print("delta part:",nstr(Id,12)," -(t-u)/(2s) R:",nstr(-(t-u)/(2*s)*R(s,t),12)); print("G part:",nstr(Ig,12)," -(1/2) R:",nstr(-R(s,t)/2,12), " R(0,0)=",R(0,0))
print("eta=-1 would leave a pole at s=-1 (residue of (1-s)/(1+s) = 2): GSO tachyon exchange, excluded. eta=+1 is the only choice.")
Ic=quad(lambda x:(1+s)*(1-x)**(-s-2)*x**(-t),[0,.5,1]); Rc=gamma(1-t)*gamma(1-s)/gamma(1+u)
print("chi chi (polarisations transverse to all momenta): I=",nstr(Ic,12)," u/s Rc = -[(t-u)/(2s)+1/2]Rc:",nstr(u/s*Rc,12))
print("=> M(order wb chi_a chi_b w) = -g^2 delta_ab[(t-u)/s + 1] : contact V=+g^2 wb chi^can_a chi^can_a w = wb chi_a chi_a w ; no antisymmetric part (psi^a psi^b is NS on Delta S)")
print("=> M(order wb a_mu a_nu w) = -g^2 [ (t-u)/s d + G ] : no delta contact (a=const is a modulus), G contact")
# covariant sign: V = g^2 tr Tr (M_tl)^2 , M_a^b = w_a wb^b + lam a_{al a} abar^{b al}
s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
sg=[np.eye(2)]+[1j*m for m in s_]; sb=[np.eye(2)]+[-1j*m for m in s_]
rng=np.random.default_rng(3);k=3
w=rng.normal(size=(k,2))+1j*rng.normal(size=(k,2)); A=[]
for m in range(4):
    h=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k));A.append((h+h.conj().T)/2)
# colour matrix order; spin [lower dotted a][upper dotted b]
WW=np.einsum('ia,jb->abij',w,w.conj())
AA=sum(np.einsum('ab,ij->abij',(sb[n]@sg[m]).T,A[m]@A[n]) for m in range(4) for n in range(4))
tl=lambda X:X-np.einsum('ab,ccij->abij',np.eye(2),X)/2
tr=lambda X,Y:np.einsum('abij,baji->',X,Y)
cross=2*tr(tl(WW),tl(AA))                       # lam=1
G=[[(sb[n]@sg[m]-sb[m]@sg[n])/2 for n in range(4)] for m in range(4)]   # psi0^mu psi0^nu on w_a S^a -> (1/2) sb^nu sg^mu
disk=sum(np.einsum('ia,ab,jb,ji->',w,G[m][n],w.conj(),A[m]@A[n]) for m in range(4) for n in range(4))
print("cross term 2 tr(ww.aa)=",np.round(cross,10)," disk chain w G wb a a =",np.round(disk,10)," ratio",np.round(cross/disk,10))
print("=> V=g^2 disk with canonical a_can (Tr(1/2)(Da)^2) = g^2 * (1/2)*cross => lam=1/2 for a_can = lam=1 for a=a_can/sqrt2 (SWY's a)")
# translate to W^c, 't Hooft: tau_a^b numeric with [t1,t2]=2i t3 as left-to-right matrix product
e=np.array([[0,1],[-1,0]],complex); tau=[e@m@np.linalg.inv(e) for m in s_]
assert np.allclose(tau[0]@tau[1]-tau[1]@tau[0],2j*tau[2])
# W^c = wb^b tau_b^a w_a ; a part: a_mu a_nu (sb^nu sg^mu)^b_a tau_b^a = i H^c_{mu nu} a_mu a_nu -> (i/2)H [a,a]*...
H=np.array([[[(np.einsum('ba,ba->',tau[c],G[m][n])/1j).real for n in range(4)] for m in range(4)] for c in range(3)])/2
print("H^1_{23}, H^1_{01}, H^2_{31}, H^3_{12} (x a_mu a_nu*2 = [a_mu,a_nu]) :",H[0,2,3],H[0,0,1],H[1,3,1],H[2,1,2])
W=[np.einsum('jb,ba,ia->ij',w.conj(),tau[c],w) for c in range(3)]
B=[sum(1j*H[c,m,n]*(A[m]@A[n]-A[n]@A[m]) for m in range(4) for n in range(4)) for c in range(3)]
lhs=tr(tl(WW+AA),tl(WW+AA)); rhs=.5*sum(np.trace((W[c]+B[c])@(W[c]+B[c])) for c in range(3))
print("tr Tr M_tl^2 =",np.round(lhs,9)," (1/2)Tr(W^c+i H^c[a,a])^2 =",np.round(rhs,9))
print("sum_c (iH[a,a])^2 vs -2 Tr[a,a]^2 :",np.round(sum(np.trace(b@b) for b in B),9),np.round(-2*sum(np.trace((A[m]@A[n]-A[n]@A[m])@(A[m]@A[n]-A[n]@A[m])) for m in range(4) for n in range(4)),9))
