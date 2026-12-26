import numpy as np, sys
from c1 import *
rng=np.random.default_rng(3)
# --- A: forward sims: truth linear, or sqrt; inject D,i,M/L,V errors; recover
G=build(); 
def simulate(p,ml=.11,sc=0.0):
    out=[]
    for _ in range(60):
        H={}
        for g,d in G.items():
            t=T[g]; e=10**(sc*rng.normal())
            # true: gx = c(r) * M^p , c(r)=1/r normalised at median
            M=d['M']; gxT=e*3000/d['r']*(M/20)**p
            go=gxT+d['gn']
            i0=np.radians(t['inc']); i=np.radians(np.clip(t['inc']+rng.normal()*t['einc'],15,90)); fi=np.sin(i0)/np.sin(i)
            fd=max(.3,1+rng.normal()*t['eD']/t['D']); y=10**(rng.normal()*ml)
            r1=d['r']*fd; go1=go*fi**2/fd*(1+d['eg']/d['go']*rng.normal(size=len(go))*.5)
            Ms=d['Ms']*y; M1=(Ms+d['Mg'])*fd**2
            gn1=d['gn']*(Ms+d['Mg'])/(d['Ms']+d['Mg'])
            H[g]=dict(r=r1,gx=go1-gn1,far=d['far'],M=M1,Rd=d['Rd']*fd)
        out.append(fixedR(H))
    return np.mean(out,0),np.std(out,0)
for p in (.5,.75,1.): print('truth exponent',p,'recovered OLS/RMA/inv',*simulate(p), ' with .15dex scatter',simulate(p,sc=.15)[0])
# --- B: M/L drift needed: Upsilon_disk ∝ L^-b
for b in (0,.1,.2,.3,.4,.5):
    H={}
    for g in G:
        pass
    import c1
    # emulate by per-galaxy build
    res={}
    for g,t in T.items():
        if g not in G: continue
        y=.5*(max(t['L'],1e-2)/50)**(-b); y=min(y,20)
        a=np.array(R[g]); r=a[:,0]; vn2=np.sign(a[:,3])*a[:,3]**2+y*a[:,4]**2+1.4*y*a[:,5]**2
        res[g]=dict(r=r,gx=(a[:,1]**2-vn2)/r,far=r>3*t['Rd'],M=y*t['L']+1.33*t['MHI'],Rd=t['Rd'])
    f=fixedR(res); n=sum((d['gx'][d['far']]<=0).any() for d in res.values()); print('Ups~L^-%.1f'%b,'OLS/RMA/inv %.2f %.2f %.2f'%f,'gal with gx<0:',n)
# --- C: affine: gx = A(r)+B(r) M
print('affine fits')
for R0 in (5,8,12,18,25):
    x=[];y=[]
    for g,d in G.items():
        rr=d['r'][d['far']]
        if len(rr) and rr.min()<=R0*1.1 and rr.max()>=R0*.9: x.append(d['M']);y.append(np.interp(R0,rr,d['gx'][d['far']]))
    x=np.array(x);y=np.array(y)
    from scipy.optimize import minimize
    def f(p,m):
        q={'aff':lambda:np.exp(p[0])+np.exp(p[1])*x,'pow':lambda:np.exp(p[0])*x**p[1],'lin':lambda:np.exp(p[0])*x}[m](); return np.mean((np.log10(np.maximum(y,1))-np.log10(q))**2)**.5
    s=[minimize(f,p0,args=(m,),method='Nelder-Mead') for m,p0 in (('aff',[6,3]),('pow',[6,.5]),('lin',[5]))]
    c=1.0227e-3*0+3.24078e-14 # (km/s)^2/kpc -> m/s^2
    print(R0,len(x),'M range %.2g-%.2g'%(x.min(),x.max()),'rms aff %.3f pow %.3f lin %.3f'%tuple(k.fun for k in s),'A=%.2e m/s2'%(np.exp(s[0].x[0])*c),'pow exp %.2f'%s[1].x[1])
