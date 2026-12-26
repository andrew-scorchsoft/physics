import sys; sys.path.insert(0,'/tmp/claude-0/s/069628448717/scratchpad/blind')
from common import *
import time
for nm,cut in(('all',False),('cut',True)):
    gs=prep(load(cut=cut)); print(nm,len(gs),sum(len(g['R']) for g in gs),'S>0',sum((g['S']>0).sum() for g in gs))
# leave-one-galaxy-out nearest-neighbour medians
def loo(gs,xs,k=0.06):
    G=np.concatenate([[i]*len(g['R']) for i,g in enumerate(gs)]); y=np.concatenate([g['y'] for g in gs])/LN10
    x=np.concatenate(xs); w=np.concatenate([[1/len(g['R'])]*len(g['R']) for g in gs]); res=np.zeros(len(y))
    o=np.argsort(y)
    for i in range(len(gs)):
        m=o[G[o]!=i]
        for j in np.where(G==i)[0]:
            d=abs(x[m]-x[j]); q=np.argsort(d); h=d[q[min(len(q)-1,np.searchsorted(np.cumsum(w[m][q]),k*len(gs)))]]
            s=d<=h; c=np.cumsum(w[m][s]); res[j]=y[j]-y[m][s][np.searchsorted(c,c[-1]/2)]
    return [res[G==i] for i in range(len(gs))]
def summ(R,B=None):
    a=np.array([np.mean(abs(r)) for r in R]); return a
gs=prep(load())
gc=[]
for g in gs:   # common sample with measured starlight surface brightness
    k=g['S']>0
    if k.sum()<3: continue
    h=dict(g)
    for q in('R','V','eV','B','g2','d2','b2','S'): h[q]=g[q][k]
    gc.append(h)
gc=prep(gc)
rng=np.random.default_rng(1)
for nm,s in(('full',gs),('S>0',gc)):
    X={'none':[0*g['lr']+1e-6*g['lr'] for g in s],'acc':[g['lg'] for g in s],'rho':[g['lg']-g['lr'] for g in s],'radius':[g['lr'] for g in s],'R/Rd':[g['lr']-np.log(g['Rd']) for g in s],'pot':[g['lg']+g['lr'] for g in s]}
    if nm!='full': X['SB']=[g['ls'] for g in s]
    A={}
    print(nm,len(s),sum(len(g['R']) for g in s))
    for q,x in X.items():
        A[q]=summ(loo(s,x,1. if q=='none' else .06))
    idx=rng.integers(0,len(s),(4000,len(s)))
    for q in X:
        b=A[q][idx].mean(1); d=(A[q]-A['acc'])[idx].mean(1)
        # within-galaxy rank correlation too
        from scipy.stats import spearmanr
        rs=[spearmanr(g['y'],x)[0] for g,x in zip(s,X[q]) if len(x)>=5]
        al=spearmanr(np.concatenate([g['y'] for g in s]),np.concatenate(X[q]))[0]
        print(f"{q:7s} meanabs dex {A[q].mean():.4f}+-{b.std():.4f}  minus acc {d.mean():+.4f}+-{d.std():.4f}  P(<=acc)={np.mean(d<=0):.4f} rank all {al:+.2f} median within {np.nanmedian(rs):+.2f}")
# outermost
print('OUTERMOST')
for Yd,Yb in((.5,.7),(.3,.5),(.7,.9),(.0,.0)):
  o=[]
  for cut in(False,True):
    # last point of all galaxies, no error cut
    G=gtab();s=load(Yd,Yb,False); s=[g for g in s if not cut or(g['Q']<3 and g['inc']>=30)]
    q=np.array([g['V'][-1]**2/g['B'][-1] for g in s]); o.append((len(q),(q<1).sum(),round((q<1).mean()*100,1)))
    if Yd==.5:
      n=0;Nb=4000;c=np.zeros(Nb);p=[]
      for g in s:
        D=np.maximum(1+rng.normal(0,g['eD']/g['D'],Nb),.2); i=np.radians(np.clip(rng.normal(g['inc'],g['ei'],Nb),8,90))
        Vq=(g['V'][-1]+rng.normal(0,g['eV'][-1],Nb))*np.sin(np.radians(g['inc']))/np.sin(i)
        B=(g['g2'][-1]*(1+rng.normal(0,.1,Nb))+(g['d2'][-1]+g['b2'][-1])*10**rng.normal(0,.11,Nb))*D
        w=Vq**2<B; c+=w; p.append(w.mean())
      print('MC noise-added %',np.percentile(c/len(s)*100,[2.5,50,97.5]),'gal with P>.95',[ (g['name'],round(P_,2)) for g,P_ in zip(s,p) if P_>.9])
      print([ (g['name'],round(x,2),g['Q'],g['inc'],round(P_,2)) for g,x,P_ in zip(s,q,p) if x<1])
  print(Yd,Yb,o)
