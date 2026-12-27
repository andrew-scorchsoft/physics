"""Tables and fits from bundle.cpp output. Usage: python fit.py <folder with d*-T*.seeds and .shape>. Errors: delete-one-block jackknife, up to 40 blocks of seeds."""
import sys, glob, re, math
import numpy as np
from scipy.optimize import least_squares
XI={1:2/3,2:0.620,3:0.590}; BE={1:1/3,2:0.2414,3:0.1845}
VOL={1:1/2,2:math.pi/12,3:math.pi/24}
data={}
for f in glob.glob(sys.argv[1]+'/d*-T*.seeds'):
    d,T=map(int,re.search(r'd(\d)-T(\d+)\.seeds',f).groups())
    rows=[l.split() for l in open(f) if l[0]!='#']; a=np.array([r for r in rows if len(r)==12],float)  # skips a half-written last line
    if len(a)>=10: data[d,T]=a
def jack(a,fun):
    g=min(40,len(a)); idx=np.arange(len(a))*g//len(a); full=np.atleast_1d(fun(a))
    r=np.array([np.atleast_1d(fun(a[idx!=k])) for k in range(g)])
    return full, np.sqrt((g-1)/g*((r-r.mean(0))**2).sum(0))
def stats(a):
    L=a[:,2]; v=L.var(ddof=1); z=(L-L.mean())/L.std()
    return np.array([L.mean(),v,(z**3).mean(),(z**4).mean()-3,a[:,4].mean(),a[:,5].mean(),math.sqrt(a[:,6].mean()),math.sqrt(a[:,8].mean()),math.sqrt(a[:,9].mean()),a[:,3].mean()/L.mean(),math.sqrt(a[:,10].mean())])
names=['L','var','skew','kurt','d_all','d_mid','rms_all','rms_mid','inner_mid','n/layer','rms_centre']
def powfit(T,y,e,const,p0,fixed=None):
    """y = A T^p (+C). Returns p, its error, C, chi2, degrees of freedom"""
    T,y,e=map(np.array,(T,y,e)); T0=T[len(T)//2]
    def mod(q):
        i=0
        if fixed is None: p=q[1]; i=1
        else: p=fixed
        return q[0]*(T/T0)**p+(q[1+i] if const else 0)
    q0=[y[len(T)//2]]+([p0] if fixed is None else [])+([0.0] if const else [])
    r=least_squares(lambda q:(mod(q)-y)/e,q0,x_scale=np.maximum(np.abs(q0),.1)); dof=len(T)-len(q0)
    if dof<0: return None
    cov=np.linalg.pinv(r.jac.T@r.jac); c2=(r.fun**2).sum()
    return (r.x[1] if fixed is None else fixed, math.sqrt(cov[1,1]) if fixed is None else 0, r.x[-1] if const else 0, c2, dof)
for d in (1,2,3):
    Ts=sorted(T for dd,T in data if dd==d)
    if not Ts: continue
    R={T:jack(data[d,T],stats) for T in Ts}
    print(f"\n=== {d}+1 dimensions   KPZ: beta {BE[d]:.4f}, xi {XI[d]:.3f}")
    print("T N seeds | "+" | ".join(names)+" | largest loss seen")
    for T in Ts:
        m,e=R[T]; print(f"{T} {VOL[d]*T**(d+1):.3g} {len(data[d,T])} | "+" | ".join(f"{m[i]:.4f} ({e[i]:.4f})" for i in range(len(names)))+f" | {data[d,T][:,11].max():.1f}")
    print("Local exponents between neighbouring T")
    print("T1-T2 | beta from var L | beta from var L - 1/12 | xi d_all | xi d_mid | xi rms_all | xi rms_mid | xi inner_mid | xi rms_centre")
    for a,b in zip(Ts,Ts[1:]):
        lr=math.log(b/a); (m,e),(n,g)=R[a],R[b]; o=[]
        for i,k,s in [(1,.5,0),(1,.5,1/12),(4,1,0),(5,1,0),(6,1,0),(7,1,0),(8,1,0),(10,1,0)]:
            o.append(f"{k*math.log((n[i]-s)/(m[i]-s))/lr:.3f}({k*math.hypot(e[i]/(m[i]-s),g[i]/(n[i]-s))/lr:.3f})")
        print(f"{a}-{b} | "+" | ".join(o))
    print("Fits, T >= Tmin")
    for i,lab,k,ref in [(1,'var L -> beta',.5,BE[d]),(5,'source thickness, middle third -> xi',1,XI[d]),(4,'source thickness, all -> xi',1,XI[d]),(7,'rms^2 middle -> xi',.5,XI[d]),(6,'rms^2 all -> xi',.5,XI[d]),(8,'inner spread^2 -> exponent',.5,.5)]:
        for tm in Ts[:-3]:
            U=[T for T in Ts if T>=tm]; sq=i in(6,7,8); y=[R[T][0][i]**(2 if sq else 1) for T in U]; e=[R[T][1][i]*(2*R[T][0][i] if sq else 1) for T in U]
            o=[]
            for const,fx,nm in [(0,None,'power'),(1,None,'power+const'),(1,ref/k,'KPZ power+const')]:
                r=powfit(U,y,e,const,ref/k,fx); o.append(f"{nm}: {k*r[0]:.4f}({k*r[1]:.4f}) C={r[2]:.3f} chi2 {r[3]:.1f}/{r[4]}")
            print(f"{lab} Tmin={tm}: "+" ; ".join(o))
    print("Mean length L = v T + a T^beta + c (beta fixed at KPZ), and m = v/(volume factor)^(1/D)")
    for tm in Ts[:-3]:
        U=np.array([T for T in Ts if T>=tm],float); e=np.array([R[int(T)][1][0] for T in U]); X=np.stack([U,U**BE[d],np.ones_like(U)],1)/e[:,None]; y=np.array([R[int(T)][0][0] for T in U])/e
        C=np.linalg.inv(X.T@X); q=C@X.T@y; z=VOL[d]**(-1/(d+1)); print(f"Tmin={tm}: v={q[0]:.5f}({C[0,0]**.5:.5f}) a={q[1]:.3f} c={q[2]:.3f} chi2 {((X@q-y)**2).sum():.1f}/{len(U)-3}  m={q[0]*z:.4f}({C[0,0]**.5*z:.4f})")
    if d==1: print("1+1 exact limits, T: (L - [2 sqrt N - 1.77109 N^(1/6)]), var L/N^(1/3) (limit 0.8132): "+" ; ".join(f"{T}: {R[T][0][0]-2*(T*T/2)**.5+1.77109*(T*T/2)**(1/6):.3f}({R[T][1][0]:.3f}), {R[T][0][1]/(T*T/2)**(1/3):.3f}({R[T][1][1]/(T*T/2)**(1/3):.3f})" for T in Ts))
    lo=16 if d==3 else 32; q=[(np.concatenate([(data[d,T][:,2]-R[T][0][0])/data[d,T][:,2].std() for T in Ts if T>=lo]))][0]; q=np.random.default_rng(1).permutation(q)
    m,e=jack(q[:,None],lambda a:[(a[:,0]**3).mean(),(a[:,0]**4).mean()-3]); print(f"Pooled over T >= {lo}, each size standardised first: skewness {m[0]:.3f}({e[0]:.3f}), excess kurtosis {m[1]:.3f}({e[1]:.3f})")
    print("inner^2 / rms^2, middle third: "+" ; ".join(f"{T}: {(R[T][0][8]/R[T][0][7])**2:.3f}" for T in Ts))
    U=[T for T in Ts if VOL[d]*T**(d+1)<1.1e6]
    if len(U)>2:
        print("Pure power fits over the source's sizes only, N < 1.1e6: "+" ; ".join("%s %.3f(%.3f) chi2 %.0f/%d"%((nm,)+tuple(np.array(powfit(U,[R[T][0][i] for T in U],[R[T][1][i] for T in U],0,XI[d]))[[0,1,3,4]])) for nm,i in (("middle third",5),("all",4))))
# shape
NS,NJ=16,26
print("\n=== Shape. Layer k of L, s = (k-1/2)/L, folded about the middle. rms(s) fitted by A [s(1-s)]^p over s > smin")
def binmean(p,k):
    s=(k+(np.arange(20)+.5)/20)/(2*NS); return ((s*(1-s))**(2*p)).mean()
P=np.arange(.30,.90,.005); GR=np.array([[binmean(p,k) for k in range(NS)] for p in P])
def fitp(m,e,z0,x0=.5):
    """best p on a grid, then a parabola through the three lowest chi2 values. Returns p, chi2, chi2 of p=1/2 (the ellipsoid), chi2 of p=x0"""
    f=GR[:,z0:]; w=1/e[z0:]**2; A0=(w*f*m[z0:]).sum(1)/(w*f*f).sum(1); c=(w*(A0[:,None]*f-m[z0:])**2).sum(1); i=min(max(c.argmin(),1),len(P)-2)
    a,b,d=c[i-1:i+2]; x=.5*(a-d)/(a-2*b+d); return P[i]+.005*x, b-.25*(a-d)*x, c[np.abs(P-.5).argmin()], c[np.abs(P-x0).argmin()]
err=lambda q: np.sqrt((len(q)-1)/len(q)*((q-q.mean(0))**2).sum(0))
for d in (1,2,3):
    prof={}
    for T in sorted(T for dd,T in data if dd==d):
        a=np.array([l.split() for l in open(f"{sys.argv[1]}/d{d}-T{T}.shape") if len(l.split())==2+6*NS+4*NJ],float)
        if len(a)<10: continue
        g=len(a); A=a[:,2:2+6*NS].reshape(g,NS,6); J=a[:,2+6*NS:].reshape(g,NJ,4); A=A.sum(0)-A; J=J.sum(0)-J; L=data[d,T][:,2].mean()   # delete-one sums
        full=lambda X:X.sum(0)/(g-1)
        with np.errstate(all='ignore'): m=full(A)[:,1]/full(A)[:,0]; jk=A[:,:,1]/A[:,:,0]; e=err(jk); q=full(A)[:,4]/full(A)[:,3]; q/=q[-1]
        if not np.isfinite(e).all() or L<30: continue
        prof[T]=(m,e); o=[]
        for z0 in (0,1,4):
            if z0==0 and L/(4*NS)<3: continue
            r=fitp(m,e,z0,XI[d]); pj=np.array([fitp(x,e,z0)[0] for x in jk]); o.append(f"smin={z0/(2*NS):.3f}: p={r[0]:.3f}({err(pj):.3f}), chi2 {r[1]:.0f}, ellipsoid (p=1/2) chi2 {r[2]:.0f}, p=xi chi2 {r[3]:.0f} on {NS-z0-1}")
        print(f"{d}+1 T={T} "+" ; ".join(o)); print("     rms relative to middle bin: "+" ".join(f"{math.sqrt(x/m[-1]):.3f}" for x in m)); print("     mean radius by time (source's picture): "+" ".join(f"{x:.3f}" for x in q))
        o=[]; F=full(J)
        for k in range(0,NJ-4,4):
            if F[k,0]<=0 or F[k+4,0]<=0 or 2**(k/2+2.5)>L/2: continue
            def sl(s): t1,t2=s[k,3]/s[k,0],s[k+4,3]/s[k+4,0]; return .5*math.log(s[k+4,1]/s[k+4,0]/(s[k,1]/s[k,0]))/math.log(t2*(T-t2)/(t1*(T-t1)))
            o.append(f"t={F[k,3]/F[k,0]:.1f}-{F[k+4,3]/F[k+4,0]:.0f}: {sl(F):.3f}({err(np.array([sl(x) for x in J])):.3f})")
        print("     tip slope d ln rms / d ln[t(T-t)/T]: "+" ; ".join(o))
    # every s bin extrapolated by r^2 = A T^(2 xi) + C with the KPZ xi, then the shape of A
    for tm in sorted(prof)[:-2]:
        U=np.array([T for T in prof if T>=tm],float); Y=np.array([prof[int(T)][0] for T in U]); E=np.array([prof[int(T)][1] for T in U]); a0=[];ae=[];c2=0
        for k in range(NS):
            X=np.stack([U**(2*XI[d]),np.ones_like(U)],1)/E[:,k,None]; C=np.linalg.inv(X.T@X); q=C@X.T@(Y[:,k]/E[:,k]); a0.append(q[0]); ae.append(math.sqrt(C[0,0])); c2+=((X@q-Y[:,k]/E[:,k])**2).sum()
        a0=np.array(a0);ae=np.array(ae); print(f"{d}+1 extrapolated shape, T>={tm} (KPZ xi assumed, chi2 {c2:.0f} on {NS*(len(U)-2)}, bins correlated): "+" ; ".join(f"smin={z0/(2*NS):.3f} p={fitp(a0,ae,z0)[0]:.3f}" for z0 in (0,1,4))+" | "+" ".join(f"{math.sqrt(max(x,0)/a0[-1]):.3f}" for x in a0))
