"""How fragile is 'exact + analytic'? Chain of sites, one hopping excitation. Advance at x runs bond (x,x+1) with an
analytic pulse g(T_x). Even and odd bonds pulse at alternate clock times. Allowed slices: |T_x-T_{x+1}|<=0.5 (period 2).
Compares the signal with the largest neighbour disagreement ||[h_x,h_{x+1}]|| on allowed slices. Von Mises-type pulses: entire in T."""
import numpy as np
from scipy.linalg import expm
from scipy.special import i0e
n=13
for kap in (0,5,20,80,320):
    # area pi/2 per period 2 -> full transfer; exp(kap(cos(pi(T-c))-1)) normalised
    amp=(np.pi/2)/(2*i0e(kap)); g=lambda T,c:amp*np.exp(kap*(np.cos(np.pi*(T-c))-1))
    P=[]
    for par in (0,1):
        M=np.zeros((n,n))
        for x in range(par,n-1,2): M[x,x+1]=M[x+1,x]=1
        P.append(M)
    N=6000; T=12.; d=T/N; psi=np.zeros(n,complex); psi[0]=1
    e=lambda M,a:np.eye(n)+(np.cos(a)-1)*(M@M)-1j*np.sin(a)*M     # M^2 is a projector
    for j in range(N):
        t=(j+.5)*d; psi=e(P[0],d*g(t,.5)/2)@(e(P[1],d*g(t,1.5))@(e(P[0],d*g(t,.5)/2)@psi))
    s=np.linspace(0,2,401); a,b=np.meshgrid(s,s); ok=abs(a-b)<=.5
    Phi=(g(a,.5)*g(b,1.5))[ok].max()                              # ||[P0 bond,P1 bond]||=1 for one excitation
    print(f"sharpness {kap:4d}: arrives 12 sites away with probability {abs(psi[-1])**2:.4f}; worst neighbour disagreement on allowed slices {Phi:.1e}")
