import sympy as sp, random, itertools
import numpy as np
# 1. flat-ambient holomorphic surface in C^n : BBG combination vs Chern forms of T and N
def dens(hs):
    # hs: list of complex symmetric 2x2 second fundamental forms (orthonormal unitary frames)
    # curvature of T: Theta^i_j = - sum_a conj(h_a_{jk}) h_a_{il}... as (1,1)-forms; N by the dual formula
    hs=[np.array(h,complex) for h in hs]; r=len(hs)
    # forms basis dz1,dz2 ; F[i][j][k][l] coefficient of dz_k ^ dzbar_l
    FT=np.zeros((2,2,2,2),complex)
    for h in hs: FT+= -np.einsum('ik,jl->ijkl',h,h.conj())  # Theta_T = -A^dagger wedge A type
    FN=np.zeros((r,r,2,2),complex)
    for a in range(r):
        for b in range(r):
            FN[a,b]= np.einsum('mk,ml->kl',hs[a],hs[b].conj())
    def w(a,b): # (1,1)^(1,1) -> coefficient of dz1 dzb1 dz2 dzb2
        return a[0,0]*b[1,1]+a[1,1]*b[0,0]-a[0,1]*b[1,0]-a[1,0]*b[0,1]
    def tr(F): return sum(F[i,i] for i in range(len(F)))
    def c1sq(F): return w(tr(F),tr(F))
    def trF2(F): return sum(w(F[i,j],F[j,i]) for i in range(len(F)) for j in range(len(F)))
    c2=lambda F:(c1sq(F)-trF2(F))/2
    p1=lambda F: c1sq(F)-2*c2(F)
    return dict(c2T=c2(FT),c2N=c2(FN),p1T=p1(FT),p1N=p1(FN),c1T2=c1sq(FT),c1N2=c1sq(FN))
def bbg(hs):
    # real shape matrices
    As=[]
    for h in hs:
        h=np.array(h,complex)
        # h(z,z)=sum h_ij z_i z_j ; real part & imag part as real quadratic forms on (x1,y1,x2,y2)
        P=np.zeros((2,4),complex); P[0,0]=1;P[0,1]=1j;P[1,2]=1;P[1,3]=1j
        Q=P.T@h@P
        As+= [Q.real,Q.imag]
    G=sum(np.trace(a@b)**2 for a in As for b in As); S=sum(a@a for a in As); T=np.trace(S@S)
    return 4*(G-T)
for n in (1,2,3):
    for _ in range(3):
        hs=[]
        for a in range(n):
            m=np.random.randn(2,2)+1j*np.random.randn(2,2); hs.append(m+m.T)
        d=dens(hs); print(n,{k:round(v.real,6) for k,v in d.items()},'BBG/(c2T-c2N)=',bbg(hs)/(d['c2T']-d['c2N']).real, 'BBG/((p1N-p1T)/2)',bbg(hs)/((d['p1N']-d['p1T'])/2).real)
d=dens([[[1,0],[0,0]],[[0,0],[0,1.7]]]); print('product',d,bbg([[[1,0],[0,0]],[[0,0],[0,1.7]]]))
# 2. eta^-6, T^6 index
N=12
def etainv(c):
    s=[1]+[0]*N
    for n in range(1,N+1):
        for _ in range(c):
            for i in range(n,N+1): s[i]+=s[i-n]
    return s
print('eta^-6',etainv(6)[:6],'eta^-24',etainv(24)[:5])
# theta1^2/eta^6 Fourier coefficients -> c(4n-l^2)
