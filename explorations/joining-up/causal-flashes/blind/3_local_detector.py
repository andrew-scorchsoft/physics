"""Strictly compact 'absorber' windows phi_2(F_L), 1+1, m=1. F_inf has positive-frequency compact momentum support;
F_L = F_inf * smooth cut-off of size L (compact in space-time). Dark count eps^2 = ||phi_2(F_L)|0>||^2.
A click kicks species 1 (random-sign displacement, mean number nbar=1)."""
import numpy as np
m=1.0; w0,ww,kw=1.5,0.45,0.8     # F_inf^(omega,k)=b((omega-w0)/ww) b(k/kw): zero for omega<=1.05
x,wt=np.polynomial.legendre.leggauss(400)
def b(s):
    s=np.asarray(s,float); r=np.zeros_like(s); i=abs(s)<1; r[i]=np.exp(1-1/(1-s[i]**2)); return r
def step(s):  # smooth 1->0 on [0,1]
    s=np.clip(s,1e-9,1-1e-9); A=np.exp(-1/(1-s)); B=np.exp(-1/s); return A/(A+B)
def ft_window(center,width,L,q):
    """momentum-space profile of  beta(t) e^{-i c t} * chi(t/L)  at frequencies q"""
    n=max(4000,int(40*L)); t=np.linspace(-L,L,n+1); dt=t[1]-t[0]
    s=center+width*x; beta=(wt*width*b(x))@np.exp(-1j*np.outer(s-center,t))/(2*np.pi)
    f=beta*step(2*abs(t)/L-1); f[0]=f[-1]=0          # chi=1 for |t|<L/2, 0 at |t|=L
    return np.array([np.sum(f*np.exp(1j*(qq-center)*t))*dt for qq in q])
k,wk=np.polynomial.legendre.leggauss(300); k=12*k; wk=12*wk; E=np.hypot(k,m)
meas=wk/(2*np.pi*2*E)
exact=b((E-w0)/ww)*b(k/kw)
norm=np.sum(meas*exact**2)
print(" L    dark count eps^2/one-particle norm   max one-particle amplitude error")
Ls=[10,20,40,80,160,320]; dark=[]
for L in Ls:
    pos=ft_window(w0,ww,L,E)*ft_window(0,kw,L,k); neg=ft_window(w0,ww,L,-E)*ft_window(0,kw,L,-k)
    d=np.sum(meas*abs(neg)**2)/norm; dark.append(d); print(f"{L:4d}  {d:12.3e}   {np.max(abs(pos-exact)):12.3e}",flush=True)
dark=np.maximum.accumulate(np.array(dark)[::-1])[::-1]
print("\nvacuum creation rate per flash density and nbar, summed over frames |eta|<cut")
print("cut   fixed L=20 (exactly covariant)    L doubles every 2 units of rapidity from 20")
for c in (2,4,6,8,10):
    e=np.linspace(-c,c,2001); fixed=dark[1]*2*c
    j=np.minimum(1+(abs(e)//2).astype(int),len(Ls)-1); print(f"{c:3d}   {fixed:12.4e}   {np.sum(dark[j])*(e[1]-e[0]):12.4e}")
