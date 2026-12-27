"""What does the chi-squared gap mean? Fake data sets drawn from the best matter with sound^2 <= 1/3, with the papers' own lopsided errors, refitted both ways.
Refits scan a library of matter kept from random walks, so each gap is a little uncertain; the real data are scanned the same way.
usage: mocks.py lik.npz fits.jsonl set n_walk n_mock seed"""
import sys,json,numpy as np
import fit
from fit import *
SN={'A':[(2.073,.069,.069,12.49,.88,1.28),(1.377,.034,.038,11.35,.39,.40),(1.44,.07,.06,10.29,.86,1.01),(1.43,.17,.20,12.68,1.04,1.31)],
    'M':[(2.073,.069,.069,12.49,.88,1.28),(1.429,.044,.044,14.12,2.22,1.36),(1.436,.07,.072,11.157,1.274,1.608),(1.43,.17,.20,12.68,1.04,1.31)]}
SN['A+R']=SN['A']+[(1.937,.013,.012,10.06,.87,1.25)]
T=fit.T; st=sys.argv[3]; nw,nm,seed=map(int,sys.argv[4:7]); rng=np.random.default_rng(seed); D=SN[st]; G=T['gw_low']; Lg=T['Lg']
def grid(o):   # one row per EOS: R on a mass grid (first stable stretch that covers it), binary tide at the GW170817 masses
    mg=np.arange(1.0,2.4,.0125); R=np.full(len(mg),np.nan); t1=np.full(7,np.nan);t2=np.full(7,np.nan)
    for s in o:
        for a,b,m,c in((R,1,mg,0),(t1,2,m1,0),(t2,2,m2,0)): x=np.interp(m,s[:,0],s[:,b],left=np.nan,right=np.nan); k=np.isnan(a); a[k]=x[k]
    return R,np.nanmin(w1*t1+w2*t2) if np.isfinite(w1*t1+w2*t2).any() else 5e3,max(s[:,0].max() for s in o)
mg=np.arange(1.0,2.4,.0125)
def scan(LB,D,shift):
    R,L,Mx=LB; c=np.interp(L-shift,Lg,G,left=G[0])+(0 if len(D)==5 else np.minimum((Mx-1.937)/.014,0)**2)
    for m,ml,mh,r,rl,rh in D:
        k=np.abs(mg-m)<4*max(ml,mh); a=mg[k]-m; b=R[:,k]-r; q=np.where(a<0,a/ml,a/mh)**2+np.where(b<0,b/rl,b/rh)**2; c=c+np.where(np.isnan(q),50,q).min(1)
    return c
fits=[json.loads(l) for l in open(sys.argv[2])]; lib={}
for cap in('1/3','1'):
    f=[z for z in fits if z['job'].startswith(st+';'+cap+';-')][0]; P=Prob(st,eval(cap)); R=[];L=[];X=[]
    others=[np.array(z['v']) for z in fits if z['job'].split(';')[1]==cap and z['job'].split(';')[2]=='-' and z['job'].split(';')[3]=='1.1' and len(z['v'])==12]
    for w in range(nw//500):
        v=np.array(f['v']) if w%2==0 else others[rng.integers(len(others))]; o=dense(stable(*P.mat(v))); g=grid(o); e=1e9
        for i in range(500):
            y=v+rng.normal(size=12)*rng.choice([.02,.08,.25])*(rng.random(12)<.4); y=np.abs(y); y=np.where(y>1,2-y,y).clip(0,1); o=dense(stable(*P.mat(y)))
            if not o: continue
            g=grid(o); 
            if g[2]<1.85: continue
            c=scan((g[0][None],np.array([g[1]]),np.array([g[2]])),D,0.)[0]; R.append(g[0]);L.append(g[1]);X.append(g[2])
            if c<e or rng.random()<np.exp(-(c-e)/2/2.5): v,e=y,c
    lib[cap]=(np.array(R),np.array(L),np.array(X)); print(cap,'library',len(L),flush=True)
c3,c1=scan(lib['1/3'],D,0.),scan(lib['1'],D,0.); lib['1']=tuple(np.concatenate([a,b]) for a,b in zip(lib['1'],lib['1/3'])); real=c3.min()-min(c1.min(),c3.min()); print('real data (split normals): 1/3 %.2f free %.2f gap %.2f'%(c3.min(),c1.min(),real))
i=c3.argmin(); Rt,Lt,Mt=(lib['1/3'][j][i] for j in range(3)); w=np.exp(-G/2); w/=w.sum(); gaps=[];tot=[]
for n in range(nm):
    Dm=[]
    for m,ml,mh,r,rl,rh in D:
        k=np.abs(mg-m)<4*max(ml,mh); a=mg[k]-m; b=Rt[k]-r; q=np.where(a<0,a/ml,a/mh)**2+np.where(b<0,b/rl,b/rh)**2; j=np.nanargmin(q); mt,rt=mg[k][j],Rt[k][j]
        e=lambda lo,hi:(lambda z:-z*lo if rng.random()<lo/(lo+hi) else z*hi)(abs(rng.normal()))
        Dm.append((mt-e(ml,mh),ml,mh,rt-e(rl,rh),rl,rh))
    sh=Lt-rng.choice(Lg,p=w); a,b=scan(lib['1/3'],Dm,sh).min(),scan(lib['1'],Dm,sh).min(); gaps.append(a-b); tot.append(a)
g=np.array(gaps); print(st,'mocks',nm,'gap 50/90/95/99%%: %s'%np.round(np.percentile(g,[50,90,95,99]),2),'share with gap >= real: %.4f'%np.mean(g>=real),'| share with 1/3 fit as bad as real: %.3f'%np.mean(np.array(tot)>=c3.min()),'| share >=7.1: %.4f  >=2.7: %.3f'%(np.mean(g>=7.1),np.mean(g>=2.7)))
