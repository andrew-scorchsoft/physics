"""D263 route R-BREAK. An explicit local medium with fast or gapped extra modes. Units 4 pi G=c=1.
H = scalar S + 9 gapped fields B_ji + vector V_i + traceless tensor q_ij, all with positive quadratic energy.
H_int = - S sigma - (b/m) B_ji d_j g_i + (b^2/2m^2) g^2 - V.g - sqrt(2) q_ij T_ij,  sigma=T00+T_ii,  b^2=5.
Stiffness: S: k^2;  B: k^2+m^2;  V: transverse k^2+m^2, longitudinal k^2/2+m^2;  q: k^2 x (1, 1+beta/2, 1+2beta/3)."""
import numpy as np
rng=np.random.default_rng(1); b2=5.; beta=2*(1e6-1)
idx=[(0,0),(0,1),(0,2),(1,1),(1,2)]
def basis():
    r=2**-.5; a=6**-.5
    B=[np.diag([r,-r,0]),np.diag([-a,-a,2*a])]
    for i,j in ((0,1),(0,2),(1,2)):
        m=np.zeros((3,3)); m[i,j]=m[j,i]=r; B.append(m)
    return B
Q=basis()
def matrices(k,m):
    k2=k@k; K=np.zeros((18,18)); K[0,0]=k2
    K[1:10,1:10]=(k2+m*m)*np.eye(9)
    K[10:13,10:13]=(k2+m*m)*np.eye(3)-.5*np.outer(k,k)
    for a in range(5):
        for c in range(5):
            K[13+a,13+c]=k2*(a==c)+beta*(Q[a]@k)@(Q[c]@k)
    # sources: sigma, g(3), T(5 traceless parts); phases (i) of derivative couplings removed by a field rephasing
    C=np.zeros((18,9)); C[0,0]=1
    for j in range(3):
        for i in range(3): C[1+3*j+i,1+i]=np.sqrt(b2)/m*k[j]
    C[10:13,1:4]=np.eye(3); C[13:,4:]=np.sqrt(2)*np.eye(5)
    c0=np.zeros((9,9)); c0[1:4,1:4]=b2/m**2*np.eye(3)
    return K,C,c0
lo=9; mg=9; tot=9; dev=0; m=1e-4
for _ in range(2000):
    k=rng.normal(size=3); k*=10**rng.uniform(-6,6)/np.linalg.norm(k)
    K,C,c0=matrices(k,m); k2=k@k; lo=min(lo,np.linalg.eigvalsh(K/k2)[0])
    E=c0-C.T@np.linalg.solve(K,C)                      # static energy matrix of the sources
    full=np.block([[K[1:10,1:10],-C[1:10,1:4]],[-C[1:10,1:4].T,c0[1:4,1:4]]])
    d=np.sqrt(np.diag(full)); mg=min(mg,np.linalg.eigvalsh(full/np.outer(d,d))[0])
    mom=b2/(k2+m*m)*np.eye(3)-np.linalg.inv(K[10:13,10:13]); tot=min(tot,np.linalg.eigvalsh(mom)[0]*(k2+m*m))
    if k2>1e4*m*m*100:
        tgt=(4*np.eye(3)-np.outer(k,k)/k2)/k2          # GR: +4 g.g'/k^2 - (k.g)(k.g')/k^4
        num=b2/(k2+m*m)*np.eye(3)-np.linalg.inv(K[10:13,10:13])   # contact cancelled by hand
        dev=max(dev,abs(num-tgt).max()*k2, abs(E[0,0]*k2+1))
print('smallest stiffness/k^2 over all k:',lo,'; momentum block incl. contact, smallest eigenvalue:',mg)
print('settled momentum energy x (k^2+m^2)/g^2, smallest over all k:',tot)
print('largest deviation from the GR 1PN kernel for k>1000m:',dev)
print('real space: 1/k^2->1/(4 pi r), k_ik_j/k^4->(d_ij-n_i n_j)/(8 pi r): v1.v2 coefficient',-4+.5,', (n.v1)(n.v2) coefficient',-.5)
print('alpha_2 from -(1+a2)/2=-1/2:',0,'; alpha_1 from -(7+a1-a2)/2=-7/2:',0)

# radiated power relative to GR, circular orbit, in the quadrupole limit
G,c=6.674e-11,2.998e8; Ms=1.989e30
def extra(N):       # massless version: three photons of strength 5 (4 gives 10/3), helicity 1,0 of q, V, S
    # V: source k_l Tdot_li/omega; sphere averages 1/5 (transverse), 2/15 (longitudinal, stiffness 1/2, so 2^(5/2)); GR 4/5
    ph=10/3*b2/4; q=1.5; V=(1/5+2**2.5*2/15)/(4/5)
    return (ph+q+V)/N**3+(1/6)/N**5
from scipy.optimize import brentq
Nmin=brentq(lambda N:extra(N)-1.3e-4,2,1e3); print('ungapped photons: power excess',extra(1),'at N=1; need N>',round(Nmin,1))
def Bpower(x,N):    # nine B fields: source (b/m)k_j g_i, dipole order; x=omega/omega_gap, omega_gap=N c m
    if x<=1: return 0.
    # charge-only photon-like coupling: 4 pi G b^2 (1/m^2) |n_j n_l Tdot_li|^2 k^.. ; k=(omega/Nc) sqrt(1-1/x^2)
    s=np.sqrt(1-1/x**2)      # |n.T|^2 sphere average 1/3 of |T|^2; GR weight 2*2/5
    return b2/3/(4/5)*x**2*s**5/N**3
print('B-mode power/GR at omega/gap=0.5,2,10,100 (N=1):',[Bpower(x,1) for x in (.5,2,10,100)])
Pb=8834.5; M=2.587*Ms; Om=2*np.pi/Pb; a=(G*M/Om**2)**(1/3)
print(f'double pulsar a={a:.3g} m; range allowed for a gapped mode with c_v=c: c/2Om={c/2/Om:.3g} m')
P=8.518*3600; O2=2*np.pi/P; r=(G*1.64*Ms/O2**2)**(1/3); lam=c/2/Om
print(f'J1738 separation {r:.3g} m; leftover alpha_1 ~ 4(r/lam)^2 = {4*(r/lam)**2:.1e} (limit 3.4e-5)')
print(f'gap above 250 Hz waves with range over the LARES orbit (1.2e7 m) needs c_v > {2*np.pi*250*1.2e7/c:.0f} c; with range 1e13 m, {2*np.pi*250*1e13/c:.1e} c')
m1=1.338*Ms; R=1.2e4; v=3e5; Gam=2*Om/c**2
drag=2/(3*np.pi)*G*m1**2*Gam*v**2/R; mu=1.338*1.249/2.587*Ms
PGR=32/5*G**4/c**5*(1.338*1.249*Ms**2)**2*M/a**5
print(f'overdamped scalar: drag power {drag:.1e} W on one star against GR waves {PGR:.1e} W')
print('part-settled mass, share s: P/P_GR=1+2.5 s, so s <',1.3e-4/2.5)
