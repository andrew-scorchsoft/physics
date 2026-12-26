"""Critical sound cap against the density to which nuclear matter is trusted, for fast and slow phase changes and several nuclear models.
Critical cap: the least s for which matter with 0<=dp/deps<=s beyond the anchor supports 2 suns and also a stable 1.4-sun star on the far side of
a density jump at the 2-sun star. One family: slope s from the anchor to 2 suns, one jump, slope s again. So every cap is an upper limit.
Fast: at threshold the new branch is a single point, so we solve two equations (largest dlnM/dlnp_c is zero, and the mass there is 1.4)
instead of scanning for a branch of finite width. Slow: masses fall steadily after the jump until the star loses stability; we need that end
to be at or below 1.4. 400 nuclear pieces: 40 put MS1 at 2x saturation 0.016 too low. usage: caps.py model [fast|slow]   Writes results/caps_MODEL_RULE.csv"""
import sys,csv,os,numpy as np
from love import *
MU=24.8447; RHOS=.265686 # 0.16 baryons per fm^3, as the referee uses. anchored.py uses 0.27, which is 1.6% more
C2=8.98755e20; KMU=36.696
# log10 p1, Gamma1, Gamma2, Gamma3 from Read et al. 0812.2163, Table III; crust from Table II
MODELS=dict(SLy=(34.384,3.005,2.988,2.851),WFF1=(34.031,2.519,3.791,3.660),AP4=(34.269,2.830,3.445,3.348),MPA1=(34.495,3.446,3.572,2.887),MS1=(34.858,3.224,3.033,1.325))
def nuclear(model,rho_m,n=400):
    l1,g1,g2,g3=MODELS[model]; K=[6.80110e-9,1.06186e-6,5.32697e1,3.99874e-8];G=[1.58425,1.28733,.62223,1.35692];b=[2.44034e7,3.78358e11,2.62780e12]
    r1,r2=10**14.7,10**15.; K1=10**l1/C2/r1**g1; b=b+[(K[3]/K1)**(1/(g1-G[3])),r1,r2]; K+=[K1]; G+=[g1,g2,g3]; K.append(K1*r1**(g1-g2)); K.append(K[-1]*r2**(g2-g3))
    a=[0.]
    for i in range(6): r=b[i]; a.append(a[-1]+K[i]*r**(G[i]-1)/(G[i]-1)-K[i+1]*r**(G[i+1]-1)/(G[i+1]-1))
    r=np.geomspace(1e10,rho_m*1e15,n); i=np.searchsorted(b,r); K,G,a=map(np.array,(K,G,a)); p=K[i]*r**G[i]; e=(1+a[i])*r+p/(G[i]-1); p/=1e15; e/=1e15; p[0]=0.
    return p,e
class Mat:
    """Nuclear matter to rho_m (units of saturation), then slope s; first branch reaches M0 at pressure pt."""
    def __init__(S,model,rm,s,M0=2.,de1=0.,f1=1.,f2=1.,n=400):
        S.p,S.e=nuclear(model,rm*RHOS,n); S.s=s; S.k=np.diff(S.e)/np.diff(S.p); S.pm=S.p[-1]; S.e1=S.e[-1]+de1; S.f1=f1; S.f2=f2; S.pt=None
        P,E,K=S.first(); g=S.pm*np.geomspace(1.0001,3000,70); M=[star(P,E,K,x,1e-8)['M']*MU for x in g]; j=next((i for i,m in enumerate(M) if m>=M0),None); S.top=max(M)
        if j is None: return
        a,b=g[j-1] if j else S.pm,g[j]
        for _ in range(45): c=.5*(a+b); a,b=(a,c) if star(P,E,K,c,1e-10)['M']*MU>M0 else (c,b)
        S.pt=b if star(P,E,K,b,1e-9)['ok'] else None
    def first(S): return np.append(S.p[:-1],S.pm),np.append(S.e[:-1],S.e1),np.append(S.k,S.f1/S.s)
    def full(S,e2):
        P,E,K=S.first(); return np.append(P,S.pt),np.append(E,S.e1+S.f1/S.s*(S.pt-S.pm)+e2),np.append(K,S.f2/S.s)
def slope(L,x,h=2e-3): return (np.log(star(*L,x*np.exp(h),1e-11)['M'])-np.log(star(*L,x*np.exp(-h),1e-11)['M']))/(2*h)
def crest(L,pt,s,n=70):
    """First local maximum of dlnM/dlnp_c beyond the jump: (slope, mass, p_c). Positive slope there = a second branch, however narrow."""
    g=np.geomspace(pt*1.003,6*s*L[1][-1]+3*pt,n); M=np.log([star(*L,x,1e-10)['M'] for x in g]); D=np.diff(M)/np.diff(np.log(g))
    j=next((i for i in range(1,n-2) if D[i]>=D[i-1] and D[i]>D[i+1]),None)
    if j is None: return None
    a,b=np.log(g[j-1]),np.log(g[min(j+2,n-1)])
    for _ in range(26):
        c,d=a+.382*(b-a),a+.618*(b-a); a,b=(a,d) if slope(L,np.exp(c))>slope(L,np.exp(d)) else (c,b)
    x=np.exp(.5*(a+b)); return slope(L,x),star(*L,x,1e-10)['M']*MU,x
def fast_gap(S,m,lohi=(.05,60.)):
    """Largest slope at the crest whose mass is m, and the jump that puts it there. Positive = a stable m-sun star exists on a second branch."""
    a,b=map(np.log,lohi); fb=None
    for _ in range(34):
        c=.5*(a+b); r=crest(S.full(np.exp(c)),S.pt,S.s)
        if r is None or r[1]>m: a=c
        else: b=c; fb=(r[0],np.exp(c),r)
    return fb
def fast_cap(model,rm,m=1.4,**kw):
    def F(s):
        S=Mat(model,rm,s,**kw)
        if S.pt is None: return None
        r=fast_gap(S,m); return None if r is None else r[0]
    a,b=.2,1.; v=F(b)
    if v is None or v<0: return None
    for _ in range(13):
        c=.5*(a+b); v=F(c); a,b=(a,c) if (v is not None and v>0) else (c,b)
    return .5*(a+b)
def slow_end(S,e2,n=60):
    """Last slow-stable star reached continuously from the jump: (mass, p_c)."""
    L=S.full(e2); g=np.geomspace(S.pt*1.0005,8*S.s*L[1][-1]+3*S.pt,n); a=None
    for x in g:
        if not star(*L,x,1e-8)['ok']: break
        a=x
    if a is None: return None
    b=x
    for _ in range(30): c=.5*(a+b); a,b=(c,b) if star(*L,c,1e-9)['ok'] else (a,c)
    return star(*L,a,1e-9)['M']*MU,a
def slow_least(S,m,n=40):
    """Least Lambda of a slow-stable m-sun star beyond the jump, over jump sizes. Call set_slow(1) first."""
    def f(le):
        L=S.full(np.exp(le)); r=slow_end(S,np.exp(le))
        if r is None or r[0]>m: return np.inf,None
        a,b=S.pt,r[1]
        for _ in range(40): c=.5*(a+b); a,b=(c,b) if star(*L,c,1e-9)['M']*MU>m else (a,c)
        t=star(*L,b,1e-9); return t['L'],t
    G=np.linspace(np.log(.05),np.log(300),n); v=[f(x)[0] for x in G]; i=int(np.argmin(v))
    if not np.isfinite(v[i]): return None
    a,b=G[max(i-1,0)],G[min(i+1,n-1)]
    for _ in range(24): c,d=a+.382*(b-a),a+.618*(b-a); a,b=(a,d) if f(c)[0]<f(d)[0] else (c,b)
    x=min((a,b,G[i]),key=lambda y:f(y)[0]); return dict(f(x)[1],e2=np.exp(x))
def slow_cap(model,rm,m=1.4,**kw):
    def ok(s):
        S=Mat(model,rm,s,**kw)
        if S.pt is None: return False
        return any((r:=slow_end(S,e)) and r[0]<=m for e in np.geomspace(.05,3000,36))
    a,b=.02,1.
    if not ok(b): return None
    for _ in range(12): c=.5*(a+b); a,b=(a,c) if ok(c) else (c,b)
    return .5*(a+b)
def least_cap(model,rm,M0=2.):
    a,b=.02,1.
    if Mat(model,rm,b,M0).pt is None: return None
    for _ in range(13): c=.5*(a+b); a,b=(a,c) if Mat(model,rm,c,M0).pt else (c,b)
    return .5*(a+b)
if __name__=='__main__':
    model,rule=sys.argv[1:3]; set_slow(rule=='slow'); out=[]
    for rm in (.75,.85,1.,1.25,1.5,2.):
        p,e=nuclear(model,rm*RHOS); c=(slow_cap if rule=='slow' else fast_cap)(model,rm); r=[model,rule,rm,p[-1]*C2*1e15/1.60218e33,least_cap(model,rm),c]
        S=Mat(model,rm,1/3) if rule=='slow' else None; t=slow_least(S,1.4) if S and S.pt else None; r.append(t['L'] if t else None); out.append(r); print(*[x if isinstance(x,str) else None if x is None else round(float(x),4) for x in r],flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f'../results/caps_{model}_{rule}.csv'),'w') as f:
        w=csv.writer(f); w.writerow('nuclear_model conversion trusted_density_over_saturation pressure_there_MeV_fm3 least_cap_for_2_suns critical_cap_1p4 slow_least_Lambda_1p4_at_one_third'.split()); w.writerows([['' if v is None else v if isinstance(v,str) else '%.5g'%v for v in r] for r in out])
