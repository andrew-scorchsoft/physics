"""Hill-climb: look for E<0 bubbles that shrink furthest or fail to bounce, in four classes.
Usage: wide_search.py CLASS SEED SECONDS ; classes: still (m=0), mass (m!=0), moving (inward start), thin (dents beyond the judge's range)."""
from wide import *
import time,json,tempfile
OUT=os.environ.get('BUBBLE_RUNS',tempfile.gettempdir()) # full output goes here; a short version is kept in runs/
def draw(rng,cls):
    k=rng.integers(2,4);w0=10**rng.uniform(-1.3 if cls=='thin' else -1,.6);p=dict(q0=rng.uniform(-1.,.49),w0=w0,bumps=[])
    pos=w0*rng.uniform(.1,1.);dr=rng.uniform(.6,4.)
    for j in range(k):
        w=10**rng.uniform(-1.3,.3) if j==0 else 10**rng.uniform(-.5,.6);c=pos+w;p['bumps'].append((c,w,dr if j==0 else rng.uniform(-1.5,1.)));pos=c+w*rng.uniform(.3,2)
    if cls in('mass',) or (cls=='moving' and rng.random()<.5): p['m']=rng.uniform(-4,1.)
    if cls=='moving': p.update(v=-10**rng.uniform(-1,1.2),wv=10**rng.uniform(-1,.6),u=rng.uniform(-3,3)*(rng.random()<.6),wu=10**rng.uniform(-.7,.5),cu=rng.uniform(0,2))
    return p
def nudge(p,rng,s,cls):
    q=json.loads(json.dumps(p));G=lambda:1+s*rng.normal()
    q['q0']=min(.499,q['q0']+s*rng.normal()*.6);q['w0']*=abs(G());q['bumps']=[(c*abs(G()),max(.04,w*abs(G())),d*G()+.1*s*rng.normal()) for c,w,d in q['bumps']]
    if 'm' in q:q['m']+=s*rng.normal()
    if cls=='moving':
        q['v']=-abs(q['v']*G());q['wv']=max(.08,q['wv']*abs(G()));q['u']+=s*rng.normal();q['wu']=max(.15,q['wu']*abs(G()));q['cu']=abs(q['cu']+s*rng.normal()*.3)
    return q
def coarse_E(p):
    d=Data(p,np.array([.5]),Lfar=60.);return d if d.ok else None
def run_one(p,N=700,tmax=3.):
    d=Data(p,grid(N))
    if not d.ok: return None
    o=evolve(d,tmax);o['E']=d.E;o['mono']=bool(d.mono);o['m']=d.m;return o
def score(o): # smaller is worse for the "always bounces" claim
    return o['rmin'] if o['bounced'] else (o['rmin']-1)
if __name__=='__main__':
    cls,seed,T=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]);rng=np.random.default_rng(seed);t0=time.time()
    n=dict(drawn=0,neg=0,pos=0,neg_trapped=0,neg_nobounce=0,neg_blow=0,pos_trapped=0,neg_shrink=0,unfinished=0,neg_mnonzero=0);log=[];lowtrap=[];worstM=-9;maxhz=0
    def rec(p,o):
        global worstM,maxhz
        s='neg' if o['E']<0 else 'pos';n[s]+=1
        if o['trapped']: n[s+'_trapped']+=1;maxhz=max(maxhz,o['hz']) if o['con']<.05 else maxhz;lowtrap.append((o['E'],o['hz'],p))
        if s=='neg':
            n['neg_shrink']+=o['rmin']<.9999;n['neg_mnonzero']+=p.get('m',0)!=0
            if o['blow']: n['neg_blow']+=1
            if not o['bounced']:
                n['neg_nobounce']+=1;log.append(('NOBOUNCE',o,p))
    best=[]
    while time.time()-t0<T:
        # stage A: find a valid negative-energy seed
        p=draw(rng,cls);n['drawn']+=1;d=coarse_E(p)
        if d is None or abs(d.E)>25: continue
        if d.E>0 and rng.random()>.1: continue
        o=run_one(p)
        if o is None: continue
        rec(p,o)
        if o['E']>0 or time.time()-t0>T: continue
        # stage B: climb
        cur,co=p,o;s=.25;fail=0
        while fail<18 and time.time()-t0<T:
            q=nudge(cur,rng,s,cls);d=coarse_E(q)
            if d is None or abs(d.E)>25: fail+=.2;continue
            if d.E>=0 and rng.random()>.1: fail+=.1;continue
            oq=run_one(q)
            if oq is None: fail+=1;continue
            rec(q,oq)
            if oq['E']<0 and score(oq)<score(co)-1e-5: cur,co=q,oq;fail=0
            else: fail+=1;s=max(.03,s*.93)
        best.append((score(co),co,cur))
    best.sort(key=lambda b:b[0]);lowtrap.sort(key=lambda b:b[0])
    out=dict(cls=cls,seed=seed,counts={k:int(v) for k,v in n.items()},max_horizon_ratio=maxhz,best=best[:8],lowest_E_trapped=lowtrap[:6],nobounce=log[:40])
    json.dump(out,open(OUT+f'/{cls}_{seed}.json','w'),default=float)
    print(cls,seed,out['counts'],'max S_h/2E=%.3f'%maxhz,'climbs',len(best))
    for b in best[:4]: print('  best score %.4f E=%.4f rmin=%.4f taumin=%.3f m=%.2f con=%.1e'%(b[0],b[1]['E'],b[1]['rmin'],b[1]['taumin'],b[1]['m'],b[1]['con']))
    for b in lowtrap[:3]: print('  trapped at E=%.4f, S_h/2E=%.3f'%b[:2])
