import json,numpy as np
from scipy.interpolate import CubicSpline
P=json.load(open('../work/paper_curves.json'))
def load(fn):
    R=[]
    for ln in open(fn):
        t=ln.split()
        if t[0]!='pt' or t[8]!='0': continue
        d={t[i]:float(t[i+1]) for i in range(1,len(t)-1,2)}; R.append(d)
    return R
for e,fn in (('0.25','t25.ld'),('0.4','t40.fam'),('0.45','../work/t45.ld'),('0.5','t50.ld'),('1','t100.ld')):
    R=load(fn)
    if e=='0.4': R=[r for r in R if r['s0']<5]
    R=[r for r in R if r['Om']<(3 if e in('0.5','1') else 9)]
    s=np.array([r['s0'] for r in R]);Om=np.array([r['Om'] for r in R]);Q=np.array([r['QN'] for r in R]);ps=np.array([r['psip'] for r in R])
    A=np.array([r['A0'] for r in R]);sg=np.array([r['sig0'] for r in R]);mPhi=(Om-A*sg)/float(e)
    c=np.concatenate([[0],np.cumsum(np.hypot(np.diff(s),np.diff(Om)))])
    n=len(c); 
    t=np.linspace(0,c[-1],40000); f=lambda y:CubicSpline(c,y)(t)
    S,O,q,pp,ph=f(s),f(Om),f(Q),f(ps),f(mPhi)
    def dist(px,py,X,Y,sx,sy):
        d=[];
        for x,y in zip(px,py):
            i=np.argmin(((X-x)/sx)**2+((Y-y)/sy)**2); d.append((x,y,X[i],Y[i],np.hypot((X[i]-x)/sx,(Y[i]-y)/sy)))
        return np.array(d)
    print('=== e',e)
    for name,X,Y,sx,sy in (('psi0',O,S,1.4,5.),('qn',O,q,1.4,16.),('cond',ph,pp,2.5,8000.)):
        pts=np.array([p for seg in P[name][e] for p in seg]); 
        if e=='0.25' and name=='psi0': pass
        d=dist(pts[:,0],pts[:,1],X,Y,sx,sy)
        d=d[d[:,0]>0.02]
        if name=='qn':
            for r in d[::max(len(d)//14,1)]: print('    Om %.4f QN paper %.4f ours at nearest pt: Om %.4f QN %.4f'%tuple(r[:4]))
        print(name,'n',len(d),'median dist (fraction of axis) %.5f max %.5f'%(np.median(d[:,4]),d[:,4].max()),' at',np.round(d[np.argmax(d[:,4])],4),' last',np.round(d[-1],4))
