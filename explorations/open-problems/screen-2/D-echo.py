"""Scout D, Q0278: does a textbook echo, or a symmetric pair of shields, remove the position-repeatability demand of 2604.22593?
Two-branch ('cat') model, silica numbers of its Table I, Casimir energy of its eq 1 (proximity force, as there).
Each run: random static shield offset; phases accumulate; states are averaged over runs; log-negativity printed."""
import numpy as np
hb,c,G=1.054571817e-34,299792458.,6.674e-11
R,L,ds,dx,M,eps=10e-6,20e-6,2e-6,50e-9,1.11e-11,3.9
K=hb*c*np.pi**3*R/720*(eps-1)/(eps+1)*.5; g=L-R-ds/2
one=lambda x:-K/(g+x)**2                      # one plate at distance g
two=lambda x:-K/(g+x)**2-K/(g-x)**2           # a plate on each side of the particle
lam=G*M*M/(4*L**3)
rng=np.random.default_rng(0)
def run(V,theta,dL,dth,echo=0,T=None,drift=0.,tdrift=0.,n=4000):
    "theta: 0 parallel, pi/2 linear. drift: change of offset between the two halves of the run"
    cpl=lam*dx*dx*(2*np.sin(theta)**2-np.cos(theta)**2)/2/hb; T=T or np.pi/4/(lam*dx*dx/hb)
    S=np.array([1,1,-1,-1]),np.array([1,-1,1,-1]); rho=np.zeros((4,4),complex)
    for _ in range(n):
        x0,th=rng.normal(size=2)*dL,rng.normal(size=2)*dth; x1=x0+rng.normal(size=2)*drift; t1=th+rng.normal(size=2)*tdrift
        ph=cpl*T*S[0]*S[1]*(1.)
        for i in(0,1):
            f=lambda x,s,t=th[i]:V(x+s*dx*np.sin(theta+t))
            if echo: ph=ph-(f(x0[i],S[i])+f(x1[i],-S[i],t1[i]))*T/2/hb
            else:    ph=ph-(f(x0[i],S[i])+f(x1[i],S[i],t1[i]))*T/2/hb
        if not echo: # remove the known mean phase, as the source does by assuming it is calibrated
            for i in(0,1): ph=ph+(V(S[i]*dx*np.sin(theta)))*T/hb
        p=np.exp(1j*ph)/2; rho+=np.outer(p,p.conj())/n
    pt=rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    return np.log2(np.abs(np.linalg.eigvalsh(pt)).sum())
T=np.pi/4/(lam*dx*dx/hb); print(f'evolution time {T*1e3:.0f} ms (paper about 129 ms)')
for nm,th in(('linear',np.pi/2),('parallel',0.)):
    print(nm)
    for a,b in((0,0),(1e-15,0),(4e-15,0),(1e-14,0),(1e-10,0),(1e-9,0),(0,1e-10),(0,1e-9),(0,1e-8),(1e-8,1e-7),(1e-9,1e-6)):
        print(f'  offset {a:.0e} m, tilt {b:.0e} rad: one shield {run(one,th,a,b):.2f} | shield each side {run(two,th,a,b):.2f} | one shield+echo {run(one,th,a,b,1):.2f}')
print('echo with static errors 1e-9 m and 1e-8 rad, plus a change between the two halves of each run:')
for d,t in((1e-16,0),(1e-15,0),(1e-14,0),(1e-13,0),(1e-9,0),(1e-8,0),(0,1e-10),(0,1e-9),(0,1e-8),(0,1e-7)): print(f'  {d:.0e} m, {t:.0e} rad: linear one shield {run(one,np.pi/2,1e-9,1e-8,1,drift=d,tdrift=t):.2f} | parallel one shield {run(one,0.,1e-9,1e-8,1,drift=d,tdrift=t):.2f} | parallel, shield each side {run(two,0.,1e-9,1e-8,1,drift=d,tdrift=t):.2f}')
ph=lambda a:2*dx*M*a*T/hb
print('for scale: a run-to-run uniform acceleration (particle against apparatus) that gives one radian:',f'{1/ph(1):.1e} m/s^2')
