"""Exact (fraction) witnesses, the RG check, and hunts for counterexamples."""
from fractions import Fraction as F
from ref_potential import *
from scipy.integrate import solve_ivp
def Vdiag(a,b,vR2,k):
    """exact: Phi=diag(a, b), b real or purely imaginary (pass bi=True via tuple),
    Delta_R nilpotent with |Delta0|^2=vR2, Delta_L=0."""
    im=isinstance(b,tuple); bb=b[0] if im else b
    N=a*a+bb*bb; p=2*a*bb                       # |T|=2ab
    ReT=0 if im else p; T2=-p*p if im else p*p  # Re T^2
    return (k['l1']*N*N+2*k['l2']*T2+k['l3']*p*p+2*k['l4']*N*ReT+k['r1']*vR2**2
            +(k['a1']*N+2*k['a2']*ReT+k['a3']*bb*bb)*vR2)
q=lambda s:F(s)
# --- 2612.12540
B=mk(l1=q('0.124'),l2=q('0.75'),l3=q('0.4'),l4=q('1'),r1=q('0.000017'),a1=q('0.00041'),a2=q('-0.0075'),a3=q('4'))
print('2612.12540 bench, Phi=diag(4,-1):',Vdiag(F(4),F(-1),F(0),B))
# scan box: upper bound of lam1+(2l2+l3)xi^2-2|l4|xi at xi=1/2
print('2612.12540 whole Table box, f(1/2) <=',q('0.13')+(2*q('0.8')+q('0.5'))/4-q('0.9'))
v,vR=246.,17000.
M=np.array([[2*.124*v*v,4.1e-4*v*vR],[4.1e-4*v*vR,2*1.7e-5*vR**2]]);print(' light masses',np.sqrt(np.linalg.eigvalsh(M)))
# --- 1401.3345
A=mk(l1=q('0.118'),l2=q('0.2'),l3=q('-0.234'),r1=q('0.003'),r2=q('0.001'),r3=q('1.25'),r4=q('0.125'),a1=q('0.5'),a2=q('0.5'),a3=q('0.5'))
print('1401.3345 Phi=diag(1,i):',Vdiag(F(1),(F(1),),F(0),A),'  Phi=diag(1,-1),|D|^2=40:',Vdiag(F(1),F(-1),F(40),A))
# --- 2501.14669
l1,l2,l3=q('0.0078'),q('0.3'),q('-0.3')
print('2501.14669 |h|^2=2,|H|^2=1 orthogonal doublets:',l1*4+l2+l3*2,' need l3>',-2*float(l1*l2)**.5)
print('   with h parallel to H, xi=+-1 adds 2(l4*2+l5)*sqrt2 ~1e-6')
def beta(t,y):
    a,b,c,g1,g2,g3,yt=y; k=1/(16*np.pi**2)
    gg=27/200*g1**4+9/20*g1**2*g2**2+9/8*g2**4
    return [k*(24*a*a+2*c*c-9/5*a*g1**2-9*a*g2**2+gg+12*a*yt**2-6*yt**4),
     k*(24*b*b+2*c*c-9/5*b*g1**2-9*b*g2**2+gg),
     k*(12*a*c+12*b*c+4*c*c-9/5*c*g1**2-9*c*g2**2+27/100*g1**4-.9*g1**2*g2**2+9/4*g2**4+6*c*yt**2),
     k*g1**3*4.2,k*g2**3*(-3),k*g3**3*(-7),k*yt*(4.5*yt**2-8*g3**2-9/4*g2**2-17/20*g1**2)]
s=solve_ivp(beta,(np.log(1e10),np.log(1e18)),[.0078,.3,-.3,.50,.555,.68,.52],dense_output=True,rtol=1e-8)
for e in (10,11,12,14,16,18):
    a,b,c=s.sol(np.log(10.**e))[:3]; print(f'   mu=1e{e}: l1={a:.4f} l2={b:.3f} l3={c:.3f}  l3+2sqrt(l1l2)={c+2*np.sqrt(max(a,0)*b):+.3f}')
# --- 2506.09319 all printed limits satisfied, kappa_2<0
E_=mk(l1=q('0.129'),l2=q('0.01'),l3=q('0.01'),l4=q('0.5'),r1=q('0.1'),r2=q('0.1'),r3=q('0.3'),r4=q('0.1'),a1=q('0.1'),a2=q('0.1'),a3=q('0.1'))
print('2506.09319 kappa=(1,-1), vR=0:',Vdiag(F(1),F(-1),F(0),E_)/4)
E2=mk(l1=q('0.129'),r1=q('0.1'),l3=q('-1')); print('  with kappa_i>=0 but l3=-1:',Vdiag(F(1),F(1),F(0),E2)/4)
