"""Independent numerical reduction of the frozen .03 and .05 experiments.
Run with Python 3.10+ and NumPy, from anywhere:
  OPENBLAS_NUM_THREADS=1 python -I blind.py /tmp/hold /path/to/theory.csv
Append --json for unrounded machine-readable results on stdout.
Reads only the specified data and predictions. Never generates clouds or writes files.

Definitions from FREEZE.md, FORECAST.md, Kaneko's retard_analyze2.py, and the
predecessor comparison.py. All calculations use unrounded float64 data.
"""
from pathlib import Path
from math import comb, fsum, log, pi, sqrt
from argparse import ArgumentParser
import csv
import json
import zipfile
import numpy as np

CHANNEL = ('count6','count8','grid6','grid8','smooth6','smooth8')
EFFECT = ('time','log_time','last')
# eps, nk, first, number of runs
DESIGNS = ((.03,4200,1329000,18), (.05,6000,1329300,6))
NA = 'INCONCLUSIVE'

def require(condition, msg):
    if not condition:
        raise ValueError(msg)

def geom(nk):
    T = (24 * nk / pi)**0.25
    edges = np.arange(0., T + 1.e-9, .2)
    windows = np.arange(2.5, T - .5 - 1.2, 1.25)
    mid = (edges[1:]+edges[:-1])/2
    splits = np.searchsorted(mid, np.append(windows, windows[-1]+1.25))
    return T, edges, windows+.625, splits

def expected(t0, T, eps):
    """Mean number in one *exact* tube window in one Poisson cloud.
    The radius is piecewise affine. The integral of its cube is exact on each piece.
    """
    def radius(t):
        a = min(t, T-t)
        return min(a, .4*a+.3)
    knots = [t0] + [x for x in (.5, T/2, T-.5) if t0 < x < t0+1.25] + [t0+1.25]
    cubes = []
    for a,b in zip(knots, knots[1:]):
        x,y = radius(a), radius(b)
        v = (b-a)*(x+y)*(x*x+y*y)/4
        # Simpson's rule is exact too, but uses an interior evaluation.
        check = (b-a)*(x**3 + 4*radius((a+b)/2)**3 + y**3)/6
        require(abs(v-check) < 1.e-12*max(1.,v), "occupancy check")
        cubes.append(v)
    return 4*pi*fsum(cubes)/(3*eps)

def verify_layout(eps, t, radius, arr):
    """First point after an inserted origin has one direct contribution.
    This checks the variant, layer and kernel axes independently of file metadata.
    """
    coeffs = ((1,-11.162625,34.121125,-54.2645,47.01,-16.704),
              (1,-9.4855703125,23.463140625,-27.0155703125,
               13.553,-7.028,15.844,-10.331))
    from math import factorial, exp, floor
    vol = pi/24*(t*t-radius*radius)**2
    for i, a in enumerate(coeffs):
        norm = 3*fsum(x*fsum(1/j for j in range(1,k+1)) for k,x in enumerate(a))
        def w(v):
            return eps*exp(-v)*fsum(b*v**k/factorial(k) for k,b in enumerate(a))/norm
        ref = [eps/norm, w((floor(100*vol)+.5)/100) if vol<60 else 0., w(vol)]
        require(np.allclose(arr[:,i,2],ref,rtol=2e-9,atol=2e-11), "axis or direct-edge mismatch")

def load(base, eps, nk, seed):
    with np.load(base / f"{seed}.npz",allow_pickle=False) as z:
        require(z['eps'].item()==eps and z['nk'].item()==nk,'parameters')
        t,r,arr = z['t'], z['r'], z['field']
    n = np.random.Generator(np.random.PCG64(seed)).poisson(nk/eps)
    require(t.shape == r.shape == (n,) and arr.shape == (n,3,2,3),'shape or Poisson draw')
    require(all(x.dtype == np.float64 and np.isfinite(x).all() for x in (t,r,arr)),'dtype or nonfinite')
    T = geom(nk)[0]
    require((np.diff(t)>=0).all() and (r>=0).all() and (r<np.minimum(t,T-t)).all(), 'order or geometry')
    require((arr[t<1,:,:,0]==1).all() and (arr[t<.7,:,:,1]==1).all(), 'layer')
    verify_layout(eps,t[0],r[0],arr[0])
    return t,r,arr[:,:,:,0].reshape(n,6)

def order_median(a):
    lo,hi = (len(a)-1)//2, len(a)//2
    q = np.partition(a,[lo,hi],axis=0)
    return .5*(q[lo]+q[hi])

def observe(data,nk):
    t,r,fields=data
    T,edges,centres,splits=geom(nk)
    extent=np.minimum(t,T-t)
    ok=(r<extent)&(r<.3+.4*extent)
    t,fields=t[ok],fields[ok]
    # Distinct grids. A bin is attributed by its centre, raw points by their own times.
    b=np.searchsorted(t,edges)
    M=np.full((len(b)-1,3,6),np.nan)
    for i,(l,h) in enumerate(zip(b,b[1:])):
        if h-l>=2:
            x=fields[l:h]
            m=order_median(x)
            M[i]=m,abs(m),order_median(abs(x))
    u=np.searchsorted(t,np.r_[centres-.625,centres[-1]+.625])
    counts=np.diff(u)
    squares=np.zeros((len(centres),6))
    zeros=np.zeros_like(squares,dtype=int)
    for i,(l,h) in enumerate(zip(u,u[1:])):
        x=fields[l:h]
        squares[i]=np.einsum('ij,ij->j',x,x)
        zeros[i]=np.count_nonzero(x==0,axis=0)
    return dict(bin=M,count=counts,sq=squares,zero=zeros)

def trio_curves(rows,nk):
    _,_,centres,splits=geom(nk)
    m=np.stack([x['bin'] for x in rows])
    n=np.isfinite(m[:,:,0,0]).sum(axis=0)
    means=np.nansum(m,axis=0)/np.maximum(n[:,None,None],1)
    result=np.full((len(centres),3,6),np.nan)
    for i,(l,h) in enumerate(zip(splits,splits[1:])):
        live=means[l:h][n[l:h]>0]
        if len(live):
            result[i]=np.sqrt(np.mean(live**2,axis=0))
    require(not np.any(np.diff(result,axis=1)<-1e-12),'K <= H <= A failed')
    return result

def logR(x):
    with np.errstate(divide='ignore',invalid='ignore'):
        return .5*(np.log(x['sq'])-np.log(x['count'][:,None]))

def regression(x,y,test):
    """Intercept and slope by least squares, with one row per time."""
    d=x-x.mean()
    m=np.tensordot(d,y,axes=(0,0))/np.dot(d,d)
    return y.mean(axis=0)+np.multiply.outer(test-x.mean(),m)

def rate(log_y,l,h,nk=4200):
    t=geom(nk)[2][l-1:h]
    y=log_y[l-1:h]
    return np.dot(t-t.mean(),y)/np.sum((t-t.mean())**2) if np.isfinite(y).all() else np.nan

def mae_trio(rows,nk,curves):
    # R is geometric across the three clouds. K is computed together for the trio.
    t=geom(nk)[2]
    z=np.mean([logR(row) for row in rows],axis=0)
    with np.errstate(invalid='ignore',divide='ignore'):
        Y=np.stack([z,np.log(curves[:,0])],axis=1) # [window,R/K,channel]
    target=Y[6:]
    train=Y[3:6]
    yhat=[regression(x[3:6],train,x[6:]) for x in (t,np.log(t))]
    yhat.append(np.broadcast_to(train[-1],target.shape))
    error=abs(np.stack(yhat,axis=-1)-target[...,None])
    return np.stack((np.mean(error,axis=0),np.mean(error[:-1],axis=0))) # with/without,R/K,channel,model

def status(x):
    return "PASS" if x else "FAIL"

def primary(rows,groups,nested):
    seeds=list(range(1329000,1329018))
    a={}
    for s in seeds:
        if s not in rows: continue
        y=logR(rows[s])[:,0]
        m1,m2=rate(y,1,3),rate(y,5,7)
        a[s]=dict(R13=m1,R57=m2,ok=bool(m1 < -1e-8 and m2>.05) if np.isfinite([m1,m2]).all() else None,
                  zeros=rows[s]['zero'][:,0].sum(),occupancy=rows[s]['count'])
    b={}
    for s,f in groups.items():
        k,h,amp=f[:,:,0].T
        nested_curve=trio_curves([nested[i] for i in range(s,s+3)],3000)
        k0,h0,a0=nested_curve[:,:,0].T
        with np.errstate(invalid='ignore',divide='ignore'):
            logk=np.log(k)
            m1,m2,m3,m4=(rate(logk,*span) for span in [(1,3),(5,8),(5,7),(1,7)])
            m5=rate(np.log(amp),1,7)
            delta=np.log(k[6]/amp[6])-np.log(k0[6]/a0[6])
        b[s]=dict(K13=m1,K58=m2,K57=m3,K17=m4,A17=m5,gap=m5-m4,
            ok=bool(m1 < -1e-8 and m2>1e-8 and m3>1e-8) if np.isfinite([m1,m2,m3]).all() else None,
            W7_KHA=[k[6],h[6],amp[6]],W7_nested_KHA=[k0[6],h0[6],a0[6]],change=delta,
            W7_count=[sum(v[i]['count'][6] for i in range(s,s+3)) for v in (rows,nested)])
    def tests(x,n,threshold):
        outcomes=[v['ok'] for v in x.values() if v['ok'] is not None]
        k=sum(outcomes)
        return dict(successes=k,valid=len(outcomes),expected=n,
                    upper_binomial_tail=sum(comb(n,i) for i in range(k,n+1))/2**n if len(outcomes)==n else None,
                    decision=status(k>=threshold) if len(outcomes)==n else NA)
    def mean_test(key,fn):
        x=[v[key] for v in b.values()]
        valid=len(x)==6 and np.isfinite(x).all()
        return dict(mean=fsum(x)/6 if valid else None,decision=status(fn(fsum(x)/6)) if valid else NA)
    return dict(R_forecast=tests(a,18,14),K_forecast=tests(b,6,4),gap=mean_test('gap',lambda x:x>=.06),
                nested=mean_test('change',lambda x:x<-.20),runs=a,trios=b)

def predictions(path,eps,nk):
    T,_,c,_=geom(nk)
    tab=np.full((2,len(c),2,2),np.nan)
    with path.open(newline='') as f:
        for x in csv.DictReader(f):
            if float(x['eps'])!=eps or int(x['nk'])!=nk or int(x['grid']) not in (40,60):
                continue
            i=(40,60).index(int(x['grid'])); j=c.tolist().index(float(x['centre'])); k=(6,8).index(int(x['layers']))
            require(np.isnan(tab[i,j,k]).all(),'repeated theory row')
            tab[i,j,k]=float(x['approx_element_rms']),float(x['mean_field_rms'])
    require(np.isfinite(tab).all() and (tab>0).all(),'missing or invalid theory value')
    rel=abs(tab[0]/tab[1]-1)
    return dict(palm=tab[1,:,:,0],zero_noise=tab[1,:,:,1],grid_rel=rel[:,:,0],mean_grid_rel=rel[:,:,1],
                max_grid_error=rel[:,:,0].max(),max_mean_grid_error=rel[:,:,1].max(),
                check=status(rel[:,:,0].max()<=.01),
                expected=np.array([expected(a-.625,T,eps) for a in c]))

def volume(rows,seeds,pred):
    miss=[s for s in seeds if s not in rows]
    if miss or pred['check']!='PASS':
        return dict(decision=NA,missing=miss)
    clouds=[rows[s] for s in seeds]
    totals=sum(r['sq'][:,4:6] for r in clouds)
    obs=np.sqrt(totals/(len(seeds)*pred['expected'][:,None]))
    if not np.isfinite(obs).all():
        return dict(decision=NA,missing=[])
    error=obs/pred['palm']-1
    control=obs/pred['zero_noise']-1
    mins=[np.flatnonzero(col==np.min(col))+1 for col in obs.T]
    inside=all(np.isin(indices,allowed).all() for indices,allowed in zip(mins,([2,3],[2,3,4])))
    valid=(obs[2]>0).all()
    ratio=obs[7]/obs[2] if valid else None
    return dict(n=len(clouds),n_per_window=sum(x['count'] for x in clouds),zeros=sum(x['zero'][:,4:6] for x in clouds),
           observed=obs,signed_relative_error=error,relative_to_zero_noise=control,
           zero_noise_log_MAE=np.mean(abs(np.log(obs/pred['zero_noise'])),axis=0) if (obs>0).all() else None,
           predicted_log_MAE=np.mean(abs(np.log(obs/pred['palm'])),axis=0) if (obs>0).all() else None,
           max_nonterminal_error=abs(error[:-1]).max(),max_terminal_error=abs(error[-1]).max(),
           nonterminal=status((abs(error[:-1])<=.2).all()),terminal=status((abs(error[-1])<=.2).all()),
           all_W1_8=status((abs(error[:8])<=.2).all()),minima=mins,ratio83=ratio,
           shape=status(inside and (ratio>[2.,1.6]).all()) if valid else NA)

def process(base,table,eps,nk,first,N):
    T,edges,c,splits=geom(nk)
    runs={}; nested={}; errors={}; groups={}; maes={}
    allseeds=list(range(first,first+N))
    for s in allseeds:
        try:
            raw=load(base,eps,nk,s)
            short=observe(raw,3000) if nk==4200 else None
            runs[s]=observe(raw,nk)
            if short is not None: nested[s]=short
            del raw
        except (OSError,ValueError,IndexError,KeyError,EOFError,zipfile.BadZipFile) as exc:
            errors[s]=str(exc)
    for s in allseeds[::3]:
        if all(i in runs for i in range(s,s+3)):
            g=[runs[i] for i in range(s,s+3)]
            groups[s]=trio_curves(g,nk)
            maes[s]=mae_trio(g,nk,groups[s])
    result=dict(eps=eps,nk=nk,centres=c,issues=errors,
                mae_axes=['all W7 onward,omit terminal','R,K',','.join(CHANNEL),','.join(EFFECT)],
                trio_log_MAE=maes,mean_log_MAE=np.mean(list(maes.values()),axis=0) if len(maes)==N//3 else None)
    if nk==4200: result['P52']=primary(runs,groups,nested)
    try:
        p=predictions(table,eps,nk)
        result['theory']=p
        result['pooled']=volume(runs,allseeds,p)
        if nk==4200:
            result['blocks_of_six']={s:volume(runs,list(range(s,s+6)),p) for s in allseeds[::6]}
    except (OSError,KeyError,ValueError) as exc:
        result['theory']=dict(check=NA,issue=str(exc))
    return result

def clean(x):
    if isinstance(x,np.ndarray): return clean(x.tolist())
    if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean(v) for v in x]
    if isinstance(x,(float,np.floating)): return float(x) if np.isfinite(x) else None
    if isinstance(x,np.integer): return int(x)
    return x

def report(d):
    print('eps',d['eps'],'nk',d['nk'],'centres',d['centres'],'missing/invalid',sorted(d['issues']))
    for s,reason in d['issues'].items():
        if 'No such file' not in reason: print('invalid',s,reason)
    if 'P52' in d:
        x=d['P52']
        for k in ('R_forecast','K_forecast','gap','nested'):
            print('P52',k,x[k])
        for k in ('runs','trios'):
            for s,v in x[k].items(): print(k,s,clean(v))
    p=d['theory']
    if p['check']==NA: print(p)
    else:
        print('40 vs 60 check',p['check'],'max rel RMS',p['max_grid_error'],'max control',p['max_mean_grid_error'])
        print('expected occupancy per cloud',p['expected'])
        for name,v in [('pooled',d['pooled']), *d.get('blocks_of_six',{}).items()]:
            if v.get('decision')==NA: print(name, v);continue
            print(name,{k:clean(v[k]) for k in ('n','nonterminal','terminal','all_W1_8','shape','max_nonterminal_error',
                                               'max_terminal_error','minima','ratio83','predicted_log_MAE','zero_noise_log_MAE')})
            print('W N_expected N_actual obs6 obs8 pred6 pred8 mean6 mean8 rel6 rel8 zero6 zero8')
            for j in range(len(d['centres'])):
                print(j+1,p['expected'][j]*v['n'],v['n_per_window'][j],*v['observed'][j],*p['palm'][j],
                      *p['zero_noise'][j],*v['signed_relative_error'][j],*v['zeros'][j])
    print('log MAE, time, log_time, last. Each row is W7 onwards, then W7 until penultimate.')
    for s,M in [*d['trio_log_MAE'].items(),('mean',d['mean_log_MAE'])]:
        if M is None: print('all-trio MAEs',NA); continue
        for j,label in enumerate(CHANNEL if s=='mean' else CHANNEL[:1]):
            for k,name in enumerate(['R','K']):
                print(s,label,name,*M[0,k,j],*M[1,k,j])

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path)
    parser.add_argument('theory',type=Path)
    parser.add_argument('--json',action='store_true')
    args=parser.parse_args()
    results=[process(args.base,args.theory,*d) for d in DESIGNS]
    if args.json: print(json.dumps(clean(results),allow_nan=False,indent=2))
    else:
        for result in results: report(result)
