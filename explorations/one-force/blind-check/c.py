import sys; sys.path.insert(0,'/tmp/claude-0/s/069628448717/scratchpad/blind')
from common import *
import pickle,time
which,seed=sys.argv[1],int(sys.argv[2]); T=float(sys.argv[3])
gs=prep(load()); out=pickle.load(open('/tmp/claude-0/s/069628448717/scratchpad/blind/b.pkl','rb')); rng=np.random.default_rng(seed)
if which=='boot':
    r=[];t=time.time();p0=out['free'][0]
    while time.time()-t<T:
        W=np.bincount(rng.integers(0,len(gs),len(gs)),minlength=len(gs)).astype(float)
        r.append(fit(gs,'g',None,p0,W,25)[0][7])
    b=np.tan(r); print('boot n',len(r),'beta',np.mean(b).round(3),b.std().round(3),np.percentile(b,[2.5,16,50,84,97.5]).round(3),'theta',np.degrees(r).round(1)); sys.exit()
if which=='prof':
    p=out['free'][0]
    for be in(-.4,-.3,-.2,-.1,0,.1,.2,.3,.5,1.): print(be,round(fit(gs,'g',np.arctan(be),p[:7])[1]-out['free'][1],2),flush=True)
    sys.exit()
# fakes: true galaxy differs from catalogue by exact (nonlinear) nuisances; law in true quantities
th={'rho':np.pi/4,'acc':0.,'radius':np.pi/2}[which]; p=out[which][0]
def fake():
    F=[]
    for g in gs:
        n=len(g['R']); sD=g['eD']/g['D']
        d=max(1+rng.normal(0,sD),.3); it=np.radians(np.clip(rng.normal(g['inc'],g['ei']),15,90))
        Bt=d*(g['g2']*max(.5,1+rng.normal(0,.1))+g['d2']*10**rng.normal(0,.11)+g['b2']*10**rng.normal(0,.11))
        if (Bt<=0).any(): Bt=g['B']*d
        Rt=g['R']*d; lg=np.log(Bt*1e6/(Rt*KPC)/1e-10); x=np.cos(th)*lg-np.sin(th)*np.log(Rt)
        C=np.exp(2*p[4])*np.exp(-g['dl']/np.exp(p[5]))+np.eye(n)*np.exp(2*p[6])
        y=law(x,p)[0]+np.linalg.cholesky(C)@rng.normal(size=n)
        V=np.sqrt(Bt*np.exp(y))*np.sin(np.radians(g['inc']))/np.sin(it)
        h=dict(g); h['V']=np.maximum(V+rng.normal(0,g['eV']),.3*V); F.append(h)
    return prep(F)
t=time.time();n=0
while time.time()-t<T:
    F=fake(); fr=fit(F,'g',None,np.r_[p,th*.5]) ; o=[fit(F,'g',a,out[k][0])[1] for k,a in(('acc',0.),('rho',np.pi/4))]
    exec(open('/tmp/claude-0/s/069628448717/scratchpad/blind/loo.py').read())
    print(which,'theta',np.degrees(fr[0][7]).round(1),'beta',np.tan(fr[0][7]).round(2),'lnL(acc)-lnL(rho)',round(o[1]-o[0],1),'NN acc,rho,radius',*[round(np.mean(summ(loo(F,x))),4) for x in([g['lg'] for g in F],[g['lg']-g['lr'] for g in F],[g['lr'] for g in F])],flush=True)
