"""Second referee: three small independent checks. Imports nothing from the authors."""
import numpy as np
rng=np.random.default_rng(3)
# 1. Does internal motion of a nucleus lower the loss of centre-of-mass contrast?
#    1D: centre-of-mass branches X=0 and X=s, internal offset r with spread sig >> nuclear size a.
#    Local white noise multiplies element (path1,path2) by exp(-g*int(m1-m2)^2). Trace over r keeps r=r'.
a,sig,s,g=.05,.6,6.,1.
x=np.linspace(-8,14,8801);dx=x[1]-x[0]
nuc=lambda c:np.exp(-(x-c)**2/(4*a*a)/1.)/np.sqrt(4*np.pi)/a
rate=lambda p,q:((p-q)**2).sum()*dx
r=rng.normal(0,sig,300)
exact=-np.log(np.mean([np.exp(-g*.01*rate(nuc(t),nuc(s+t))) for t in r]))/.01
b=np.sqrt(2*a*a+sig**2);gs=lambda c:np.exp(-(x-c)**2/(2*b*b))/np.sqrt(2*np.pi)/b
print("rate, exact trace over vibration %.3f; unvibrated nucleus %.3f; averaged density (table row 2) %.3f"%
      (exact,g*rate(nuc(0),nuc(s)),g*rate(gs(0),gs(s))))
# 2. Smooth ball is the least possible: random densities in a fixed volume never give int m^2 < M^2/V
v=[(lambda m:(m**2).mean()/(m.mean())**2)(rng.exponential(1,5000)*(rng.random(5000)<p)) for p in rng.uniform(.05,1,300)]
print("min over random densities of int m^2/(M^2/V) = %.2f (Cauchy-Schwarz floor 1)"%min(v))
# 3. Constraint shift from uniform momentum noise, conserved kernel: E[xi:xi - (tr xi)^2/2]
def shift(beta,n=400000):
    z=rng.standard_normal((n,3,3));S=(z+z.transpose(0,2,1))/2      # unit noise on symmetric matrices
    t=np.trace(S,axis1=1,axis2=2);TL=S-t[:,None,None]*np.eye(3)/3
    q=TL+(t/3/np.sqrt(1-3*beta))[:,None,None]*np.eye(3)            # alpha=1
    tr=np.trace(q,axis1=1,axis2=2);y=(q**2).sum((1,2))-tr**2/2
    return y.mean(),y.std()/n**.5,5-1/(2*(1-3*beta))
for be in(-1,0,.25,.3,.32):print("beta=%.2f: shift %.3f +- %.3f, formula %.3f (positive = negative dust)"%((be,)+shift(be)))
# 4. Nucleus-sized longitudinal localisation of the 172 kDa cluster: least speed spread
hb=1.0546e-34;M=172e3*1.6605e-27
for w in(1e-15,160e-15,8e-9):print("localised to %.0e m: speed spread >= %.3g m/s (beam 160)"%(w,hb/(2*M*w)))
