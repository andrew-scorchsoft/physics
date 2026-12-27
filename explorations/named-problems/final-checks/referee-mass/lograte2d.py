# ESTIMATE ONLY (not a proof). Kernel C(exp L -1), 2D. F has poles at s0=ln(1-1/(C m^2)). Keep only "stop" terms of the chaos
# sum: growth rate sigma solves 2 I K0-type log = 1, so ln(1/sigma) ~ 1/(2I), I = int |g|^2 dV, g = averaged (1-L/s0)^{-1}-1.
import numpy as np
C=np.exp(np.euler_gamma)/2; N=140; d=.1; U=(np.arange(N)+.5)*d; E=np.exp(-np.outer(U,U)); F=np.fft.fft2(E,(2*N,2*N))
for m2 in (.25,.5,1.,1.25):
    t0=1/np.log(complex(1-1/(C*m2))); g=E*t0; S=g.copy()
    for k in range(400):
        g=t0*d*d*np.fft.ifft2(F*np.fft.fft2(g,(2*N,2*N)))[:N,:N]; S+=g
        if abs(g).max()<1e-12: break
    I=np.sum(np.abs(np.diag(S))**2*2*U*d); print(f"m2={m2} |s0|={1/abs(t0):.3f} I={I:.4f} ln(1/sigma) ~ {1/(2*I):.1f}")
