"""The edge between bouncing and black strings. (1) climb DOWN in energy among bubbles that form a trapped surface: how low can E go?
(2) along straight lines from the lowest trapped datum to negative-energy ones, bisect for the edge; print E and the smallest radius there.
Usage: edge.py SEED SECONDS"""
from wide_search import *
def mix(p,q,s):
    return dict(q0=(1-s)*p['q0']+s*q['q0'],w0=(1-s)*p['w0']+s*q['w0'],m=(1-s)*p.get('m',0)+s*q.get('m',0),bumps=[tuple((1-s)*a+s*b for a,b in zip(u,v)) for u,v in zip(p['bumps'],q['bumps'])])
def climb(rng,T):
    t0=time.time();res=[]
    while time.time()-t0<T:
        p=draw(rng,'still' if rng.random()<.6 else 'mass');d=coarse_E(p)
        if d is None or not 0<d.E<3: continue
        o=run_one(p,500,4.)
        if o is None or not o['trapped']: continue
        cur,co=p,o;s=.25;fail=0
        while fail<25 and time.time()-t0<T:
            q=nudge(cur,rng,s,'mass');d=coarse_E(q)
            if d is None or d.E>=co['E']-1e-5: fail+=.1;continue
            oq=run_one(q,500,4.)
            if oq and oq['trapped'] and oq['con']<.1: cur,co=q,oq;fail=0
            else: fail+=1;s=max(.02,s*.93)
        res.append((co['E'],co,cur));print('climb end: E=%.4f, S_h/2E=%.3f, r_b when trapped=%.3f, tau=%.2f, con=%.1e'%(co['E'],co['hz'],co['rend'],co['tau'],co['con']),flush=True)
    return sorted(res,key=lambda b:b[0])
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1]));T=float(sys.argv[2]);res=climb(rng,T)
    for E,o,p in res[:3]:
        for N in(700,1400,2800):
            q=run_one(p,N,4.);print('  recheck N=%d: E=%.4f trapped=%s S_h/2E=%.3f rmin=%.3f con=%.1e'%(N,q['E'],q['trapped'],q['hz'],q['rmin'],q['con']))
    neg=[]
    for f in('still_1','still_2','mass_1','mass_2'):
        try: neg+=[b[2] for b in json.load(open(OUT+f'/{f}.json'))['best'][:2]]
        except Exception: pass
    n=0
    for E,o,p in res[:3]:
        for q in neg:
            if len(q['bumps'])!=len(p['bumps']): continue
            lo,hi=0.,1.;rec=[]   # lo: trapped, hi: bounces
            for _ in range(16):
                s=(lo+hi)/2;ob=run_one(mix(p,q,s),1000,5.)
                if ob is None: break
                rec.append((s,ob))
                if ob['trapped']: lo=s
                else: hi=s
            else:
                b=[x for x in rec if x[1]['bounced']];t=[x for x in rec if x[1]['trapped']];n+=1
                if b and t: print('edge: bounce side E=%.5f rmin=%.3f taumin=%.2f | trapped side E=%.5f S_h/2E=%.3f (gap in parameter %.1e)'%(b[-1][1]['E'],b[-1][1]['rmin'],b[-1][1]['taumin'],t[-1][1]['E'],t[-1][1]['hz'],hi-lo),flush=True)
