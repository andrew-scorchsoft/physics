"""Take the deepest negative-energy bubbles found, recheck at finer grids and longer times, then climb on from them at N=1000."""
from wide_search import *
import glob
R=OUT+'/';T=float(sys.argv[1]);rng=np.random.default_rng(7)
allb=[(b[0],j['cls'],b[2]) for f in glob.glob(R+'*_[12].json') for j in [json.load(open(f))] for b in j['best'] if b[1]['E']<0]
allb.sort(key=lambda b:b[0])
def chk(p,cls,Ns=(700,1400,2800)):
    for N in Ns:
        d=Data(p,grid(N))
        if not d.ok: print('  bad');return
        o=evolve(d,5.,stop=False);print('  %s N=%d E=%.5f rmin=%.4f taumin=%.3f end r_b=%.2f at t=%.2f trapped=%s blow=%s bounced=%s con=%.1e M-E max=%.1e'%(cls,N,d.E,o['rmin'],o['taumin'],o['rend'],o['t'],o['trapped'],o['blow'],o['bounced'],o['con'],o['Mmax']),flush=True)
seen=set()
for s,cls,p in allb[:7]: print('%.4f'%s,cls);chk(p,cls)
for cls in('still','moving'):
    s0,_,cur=[b for b in allb if b[1]==cls][0];co=run_one(cur,1000);s=.12;fail=0;t0=time.time();n=0;hist=[]
    while time.time()-t0<T:
        q=nudge(cur,rng,s,cls);d=coarse_E(q)
        if d is None or d.E>=0 or d.E<-25: continue
        if cls=='moving' and abs(q['v'])>1.5*abs(cur['v']): continue
        o=run_one(q,1000);n+=1
        if o and o['E']<0 and not o['bounced']: print('NOBOUNCE',o,q)
        if o and o['E']<0 and score(o)<score(co)-1e-5: cur,co=q,o;s=min(.2,s*1.3);hist.append(round(o['rmin'],3))
        else: s=max(.005,s*.97)
    print(cls,'climbed on:',n,'runs, rmin path',hist[::max(1,len(hist)//12)],'E=%.5f'%co['E']);chk(cur,cls);print(json.dumps(cur))
