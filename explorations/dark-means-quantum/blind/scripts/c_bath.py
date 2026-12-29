"""Reading (C). Rebuild the whole first-order law, joint kicks included, from the retarded
average response F_ij alone, using only 'kicks never add energy to matter', and compare with an exact
unitary calculation of two matter systems coupled to a many-mode quantum bath in its vacuum.
Second-order Dyson in the bath coupling = first order in G."""
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(3); dag=lambda a:a.conj().T
d=3; I=np.eye(d)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return (a+dag(a))/2
E1=np.array([0,1.,2.3]);E2=np.array([0,0.8,2.1]); X1,X2=herm(d),herm(d)
H0=np.kron(np.diag(E1),I)+np.kron(I,np.diag(E2)); e=np.diag(H0)
T0=[np.kron(X1,I),np.kron(I,X2)]
om=np.array([0.7,1.3,1.9]); g=rng.normal(size=(2,3))+1j*rng.normal(size=(2,3))  # complex couplings = retardation phases
Tmax=4.0; N=400; t=(np.arange(N)+.5)*Tmax/N; dt=Tmax/N
T=[[np.exp(1j*e*s)[:,None]*T0[i]*np.exp(-1j*e*s)[None,:] for s in t] for i in range(2)]
# --- 1. only the averages: retarded response F_ij(z)=2 theta(z) Im w_ij(z), sampled in z
z=np.arange(-8192,8192)*0.02
w_true=lambda i,j,z: sum(np.conj(g[i,l])*g[j,l]*np.exp(1j*om[l]*z) for l in range(3)) # coefficient of T_i(x) rho-order: see report
# --- 2. rebuild w from its imaginary part and one-sided spectrum
th=np.where(z>0,1.,0.)
F=[[2*th*np.imag(w_true(i,j,z)) for j in range(2)] for i in range(2)]              # the ONLY input from here on
rev=lambda f: np.interp(-z,z,f,left=0,right=0)
Imw=[[ (F[i][j]-rev(F[j][i]))/2 for j in range(2)] for i in range(2)]
for i in range(2):      # z=0 sample is measure zero for the kernel; fill it by interpolation
    for j in range(2): k=len(z)//2; Imw[i][j][k]=(9*(Imw[i][j][k-1]+Imw[i][j][k+1])-(Imw[i][j][k-3]+Imw[i][j][k+3]))/16
err=0
win=np.exp(-(z/40)**2)       # smooth window; keeps spectrum sharply away from 0
fr=np.fft.fftfreq(len(z),0.02)
rec=[[None]*2 for _ in range(2)]
for i in range(2):
    for j in range(2):
        S=np.fft.fft(np.fft.ifftshift(2j*Imw[i][j]*win)); S[fr<=0]=0       # darkness: one-sided
        r=np.fft.fftshift(np.fft.ifft(S)); rec[i][j]=r
        err=max(err,np.max(abs(r-w_true(i,j,z)*win)))
print("max error of w (noise AND joint kicks) rebuilt from F:",err)
# --- 3. law built from w: L(rho)=sum V rho V^+ - K rho - rho K^+, K time ordered
interp=lambda i,j,zz: (np.interp(zz,z,rec[i][j].real)+1j*np.interp(zz,z,rec[i][j].imag))/np.exp(-(zz/40)**2)
psi=rng.normal(size=d*d)+1j*rng.normal(size=d*d); psi/=np.linalg.norm(psi); rho=np.outer(psi,psi.conj())
TT=np.array(T)  # [i,time,n,n]
def L(rho,wfun):
    out=np.zeros_like(rho); K=np.zeros_like(rho)
    for i in range(2):
        for j in range(2):
            W=wfun(i,j,t[:,None]-t[None,:])           # <h_i(t) h_j(s)>-type kernel w_ij(t-s)
            A=np.einsum('ts,sab->tab',W,TT[j])*dt
            out+=np.einsum('tab,bc,tcd->ad',A,rho,TT[i])*dt     # V=sum over j: T_j rho T_i
            th=np.where(t[:,None]>t[None,:],1.,0.)+0.5*np.eye(N)
            K+=np.einsum('tab,tbc->ac',TT[i],np.einsum('ts,sab->tab',th*W,TT[j]))*dt*dt
    return out-K@rho-rho@dag(K)
# kernel convention: w_ij(t-s)=<h_i(t)h_j(s)>=sum conj... e^{-i om (t-s)}
conv=lambda f:(lambda i,j,zz: f(j,i,-zz))
a=L(rho,conv(w_true)); b=L(rho,conv(interp))
print("|L from F only - L from vacuum field| / |L| =",np.linalg.norm(a-b)/np.linalg.norm(a))
# --- 4. exact: unitary with 3 oscillators truncated at one quantum (second order only needs that)
nb=4; am=[np.zeros((nb,nb)) for _ in om]
for l in range(3): am[l][0,l+1]=1
G=lambda eps: np.kron(H0,np.eye(nb))+np.kron(np.eye(d*d),np.diag([0,*om]))+eps*sum(np.kron(T0[i],np.conj(g[i,l])*0+g[i,l]*am[l]+np.conj(g[i,l])*am[l].T) for i in range(2) for l in range(3))
def red(eps):
    U=expm(1j*Tmax*(np.kron(H0,np.eye(nb))+np.kron(np.eye(d*d),np.diag([0,*om]))))@expm(-1j*Tmax*G(eps))
    v=np.zeros(nb);v[0]=1; r=U@np.kron(rho,np.outer(v,v))@dag(U)
    return np.einsum('aibi->ab',r.reshape(d*d,nb,d*d,nb))
for eps in (1e-2,3e-3):
    ex=(red(eps)+red(-eps)-2*rho)/2/eps**2
    print("eps",eps,"|exact-L|/|L| with <h_i h_j> =", np.linalg.norm(ex-L(rho,lambda i,j,zz: sum(g[i,l]*np.conj(g[j,l])*np.exp(-1j*om[l]*zz) for l in range(3))))/np.linalg.norm(ex),
      " rebuilt from F:",np.linalg.norm(ex-L(rho,lambda i,j,zz: np.conj(interp(i,j,zz))))/np.linalg.norm(ex))
