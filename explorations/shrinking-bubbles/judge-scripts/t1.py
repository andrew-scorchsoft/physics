from bub import *
# Brill-Horowitz: r'^2=U(r)=1-m/r+b/r^2, r+=1 => b=m-1; f=2 sqrt(U)/U'(1); r''=U'/2
import sys
def bh(m,x):
    b=m-1;y0=[1.,0.];
    so=solve_ivp(lambda l,y:[y[1],.5*(m/y[0]**2-2*b/y[0]**3)],[0,x[-1]],y0,method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True)
    z=so.sol(x);return z[0],z[1]*2/(m-2*b)
for m,tm in((0.,1.2),(-.6,1.),(1.,3.),(1.5,3.),(1.9,3)):
  for N in(400,800):
    L=6.;h=L/N;x=(np.arange(N)+.5)*h;R,F=bh(m,x);o,y=run(R,F,x,tm)
    q=[v for v in o if v[0]!='blowup'];w=q[-1]
    print(m,N,"t=%.2f tau=%.3f r_b=%.5f rmin=%.4f trapped=%s con=%.1e ham=%.1e a-b=%.1e"%w, o[-1] if o[-1][0]=='blowup' else '', 'first trapped t:',next((v[0] for v in q if v[4]),None), 'Witten exact cosh(tau)=%.5f'%np.cosh(w[1]) if m==0 else '')
