"""Link 2, constants only. One oscillator (0+1 dimensions), web of times with density rho(1+psi).
Law on each web: omega^2(t) = m^2 * (smoothed count)/rho, unitary on each web, so probabilities are exact.
Bound tested: P(not vacuum) >= (1/rho) * integral |d c/d psi|^2 dt, c = <2|final state|0>, first order in 1/rho.
Theory: |dc/dpsi|^2 = |F(2m)|^2 m^2/8, with F the filter's transform."""
import numpy as np
rng=np.random.default_rng(1); m=1.0; T=20.0; dt=0.01; n=int(T/dt)
def run(rho,tau,webs):
    # causal exponential filter of time tau (tau=0: raw kicks). Bogoliubov map by symplectic steps
    c,s=np.cos(m*dt),np.sin(m*dt)
    X=np.ones(webs)+0j; P=-1j*m*np.ones(webs)      # mode function e^{-imt}
    f=np.zeros(webs)
    for k in range(n):
        N=rng.poisson(rho*dt,webs)/(rho*dt)-1       # chance bunching
        if tau>0: f+= (N-f)*dt/tau; w=f
        else: w=N
        P=P-m*m*w*dt*X
        X,P=c*X+s/m*P,-m*s*X+c*P
    beta=(X-1j*P/m*(-1))/2 if False else (m*X-1j*P)/(2*m)  # coefficient of e^{+imt}
    b2=abs(beta)**2
    return np.mean(1-1/np.sqrt(1+b2)), np.std(1-1/np.sqrt(1+b2))/np.sqrt(webs)
for rho in (200,1000):
  for tau in (0,0.5,2):
    F2=1/(1+(2*m*tau)**2)
    p,e=run(rho,tau,4000)
    print(f"rho={rho} filter={tau}: P(leaves vacuum)={p:.3e}+-{e:.1e}  bound={F2*m*m/8*T/rho:.3e}  ratio={p/(F2*m*m/8*T/rho):.3f}")
