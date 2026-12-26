import numpy as np
from scipy import stats
rng=np.random.default_rng(1)
import os; S=os.environ['SPARC_DIR']+'/'  # folder holding the two .mrt files
T={}
st=False
for l in open(S+'SPARC_Lelli2016c.mrt'):
    if l.startswith('-----'): n=l; continue
    p=l.split()
    if len(p)>=18 and p[1].isdigit():
        try: v=[float(x) for x in p[1:18]]
        except: continue
        T[p[0]]=dict(D=v[1],eD=v[2],fD=v[3],inc=v[4],einc=v[5],L=v[6],Reff=v[8],Rd=v[10],MHI=v[12],RHI=v[13],Vf=v[14],Q=v[16])
R={}
for l in open(S+'MassModels_Lelli2016c.mrt'):
    p=l.split()
    if len(p)==10 and p[0] in T:
        try: R.setdefault(p[0],[]).append([float(x) for x in p[2:]])
        except: pass
print(len(T),len(R))
def build(Yd=.5,Yb=.7,rng=None,Q=(1,2),imin=30,kmin=3,ml=0.):
    G={}
    for g,t in T.items():
        if g not in R or t['Q'] not in Q or t['inc']<imin: continue
        a=np.array(R[g]); r,V,eV,Vg,Vd,Vb=a[:,0],a[:,1],a[:,2],a[:,3],a[:,4],a[:,5]
        fd=1.;fi=1.;y=1.
        if rng is not None:
            fd=max(.3,1+rng.normal()*t['eD']/t['D'])
            i=np.radians(np.clip(t['inc']+rng.normal()*t['einc'],15,90)); fi=np.sin(np.radians(t['inc']))/np.sin(i)
            y=10**(rng.normal()*ml)
        vn2=(np.sign(Vg)*Vg**2+Yd*y*Vd**2+Yb*y*Vb**2)*fd   # V^2 ∝ D
        R1=r*fd; gx=((V*fi)**2-vn2)/R1; gn=vn2/R1
        Lb=0 # bulge lum approx from table: use total
        Mst=Yd*y*t['L']*fd**2; 
        # bulge correction
        if Vb.max()>0:
            Lbul=np.trapezoid(a[:,7]*2*np.pi*r*1e6,r)/1e9; Mst+=(Yb-Yd)*y*min(Lbul,t['L'])*fd**2
        Mg=1.33*t['MHI']*fd**2
        G[g]=dict(r=R1,gx=gx,gn=gn,go=(V*fi)**2/R1,eg=2*V*eV/R1,Ms=Mst,Mg=Mg,M=Mst+Mg,Rd=t['Rd']*fd,far=r>kmin*t['Rd'],L=t['L']*fd**2)
    return G
def fixedR(G,key='M',radii=(3,5,8,12,18,25),need=10,ret=False):
    out=[];pts=[]
    for R0 in radii:
        x=[];y=[];s=[]
        for g,d in G.items():
            f=d['far']
            if f.sum()<1: continue
            rr=d['r'][f]
            if rr.min()<=R0*1.1 and rr.max()>=R0*.9:
                gx=np.interp(R0,rr,d['gx'][f])
                x.append(np.log10(d[key])); y.append(np.log10(gx) if gx>0 else np.nan); s.append(np.log10(d['Rd']))
        x=np.array(x);y=np.array(y);s=np.array(s);ok=np.isfinite(y)
        if ok.sum()<need: continue
        ts=stats.theilslopes(y[ok],x[ok])
        out.append((R0,ok.sum(),(~ok).sum(),ts[0],ts[2],ts[3]))
        pts.append((x[ok]-x[ok].mean(),y[ok]-y[ok].mean(),s[ok]-s[ok].mean()))
    X=np.concatenate([p[0] for p in pts]);Y=np.concatenate([p[1] for p in pts])
    ols=(X@Y)/(X@X); odr_=np.std(Y)/np.std(X); inv=(Y@Y)/(X@Y)
    return (out,ols,odr_,inv,pts) if ret else (ols,odr_,inv)
if __name__=='__main__':
    G=build(); o,a,b,c,p=fixedR(G,ret=True)
    print('N gal',len(G)); 
    for l in o: print('R=%g n=%d neg=%d theil=%.2f [%.2f,%.2f]'%l)
    print('pooled OLS %.3f  RMA %.3f inverse %.3f'%(a,b,c))
    X=np.concatenate([q[0] for q in p]);Y=np.concatenate([q[1] for q in p]);Sx=np.concatenate([q[2] for q in p])
    A=np.c_[X,Sx]; cf=np.linalg.lstsq(A,Y,rcond=None)[0]; print('with size: M exp %.2f, Rd exp %.2f'%tuple(cf), 'corr',np.corrcoef(X,Sx)[0,1], 'rms',np.std(Y-X*a),np.std(Y-A@cf))
    print('stars only',fixedR(G,'Ms')); print('L',fixedR(G,'L')); print('gas only',fixedR(G,'Mg'))
    for Yd in (0.,.2,.35,.5,.7,.9): print('Yd',Yd,fixedR(build(Yd,Yd*1.4)))
    print('Q1',fixedR(build(Q=(1,)))); print('Q123 noinc',fixedR(build(Q=(1,2,3),imin=0)))
    for k in (0,2,4,5): print('kmin',k,fixedR(build(kmin=k)))
    # good distances only
    G2={g:d for g,d in G.items() if T[g]['fD'] in(2,3,5)}; print('good D',len(G2),fixedR(G2,need=6))
    # bootstrap over galaxies
    ks=list(G); B=[]
    for _ in range(300):
        s=rng.choice(len(ks),len(ks)); B.append(fixedR({i:G[ks[j]] for i,j in enumerate(s)}))
    print('boot',np.mean(B,0),np.std(B,0))
    # error injection: extra scatter
    E=[fixedR(build(rng=rng,ml=.11)) for _ in range(100)]; print('inject',np.mean(E,0),np.std(E,0))
