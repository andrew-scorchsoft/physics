"""All frozen fits and forecasts, on sufficient statistics. python analyse.py stats"""
import csv
import itertools
import math
from pathlib import Path
import sys
import numpy as np
from reduce import masks, windows
from simulate import DESIGN, height

channels = list(itertools.product(('count','grid','smooth'),(6,8),('layer','compact','point')))
labels = ['K','H','A','G','R']
tag = ['eps','nk','aperture_nk','mask']
cols = tag+['weight','layers','source']


def emit(name, header, rows):
    with open(name+'.csv','w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(header)
        for row in rows:
            assert len(row)==len(header)
            w.writerow([format(v,'.10g') if isinstance(v,(np.floating,float)) else v for v in row])


def load(folder,nk,eps,base,total,cut,mask):
    arrays = {}
    for seed in range(base,base+total,3):
        with np.load(folder/f'{seed}.npz') as f:
            for k in ['med','occ','raw','n','zeros']:
                arrays.setdefault(k,[]).append(f[f'{cut}_{mask}_{k}'])
            for s in range(seed,seed+3):
                n,layer,compact = f[f'layer{s}']
                assert n==np.random.default_rng(s).poisson(nk/eps) and n>=layer>=compact
    return {k:np.concatenate(v) for k,v in arrays.items()}


def group(arr,mid,start):
    # Evaluate jointly over all channels. No borrowing between ensembles.
    med = arr['med']
    assert np.array_equal(np.isfinite(med[:,:,0,0]),arr['occ']>=2)
    abc = np.stack([med[:,:,0],abs(med[:,:,0]),med[:,:,1]],axis=2)
    good = (arr['occ']>=2).sum(0)
    b = np.nansum(abc,axis=0)/np.maximum(1,good)[:,None,None]
    k = []
    for t in start:
        use = (mid>=t)&(mid<t+1.25)&(good>0)
        k.append(np.sqrt(np.mean(b[use]**2,axis=0)) if use.any() else np.full((3,18),np.nan))
    k = np.array(k)
    assert not (np.diff(k,axis=1)<-1e-12).any()
    with np.errstate(divide='ignore'):
        z = np.exp(np.log(arr['raw']).mean(0))
    return np.concatenate([k,z],axis=1)


def beta(t,y):
    x = t-t.mean()
    with np.errstate(invalid='ignore',divide='ignore'):
        return np.tensordot(x/(x@x),np.log(y),axes=(0,0))


def ranges(n):
    return sorted({(i,j) for i,j in [(1,n),(n-3,n),(n-3,n-1),(1,3),(4,6),(4,7),
                                       (5,7),(1,7),(1,n-1)] if 1<=i<j<=n})


def expected_count(T,eps,x):
    # Exact integral of a piecewise cubic. Two-point Gauss rule per piece.
    edges = [x]+[z for z in [.5,T/2,T-.5] if x<z<x+1.25]+[x+1.25]
    s = 0.
    for a,b in zip(edges,edges[1:]):
        for t in [(a+b)/2+(b-a)*sign/math.sqrt(12) for sign in [-1,1]]:
            u = min(t,T-t)
            s += (b-a)/2*min(u,.4*u+.3)**3
    return 4*math.pi/3*s/eps


def forecasting(rows,theory,nk,eps,start,arr):
    for channel in (12,15):
        layers = channels[channel][1]
        q = theory[(theory['nk']==nk)&(theory['layers']==layers)]
        u,v = [q[q['grid']==g] for g in (40,60)]
        assert np.array_equal(v['centre'],start+.625) and (v['eps']==eps).all()
        model = v['approx_element_rms']
        control = v['mean_field_rms']
        error = np.abs(u['approx_element_rms']/model-1)
        count = np.array([expected_count(height(nk),eps,x) for x in start])
        fields = arr['raw'][:,:,1,channel]**2 * arr['n']/count
        fields = np.where(arr['n']==0,0.,fields)
        values = np.sqrt(fields.mean(0))
        if not (np.isfinite(values).all() and np.isfinite(error).all() and max(error)<=.01):
            print(eps,layers,'INCONCLUSIVE')
            continue
        loo = np.sqrt((fields.sum(0)-fields)/(len(fields)-1))
        for i in range(len(start)):
            rows.append([eps,nk,layers,i+1,count[i],arr['n'][:,i].sum(),control[i],model[i],
                         error[i],values[i],values[i]/model[i]-1,loo[:,i].min(),loo[:,i].max()])
        print('smooth',eps,layers,'maxgrid',max(error),'max_nonterminal',max(abs(values[:-1]/model[:-1]-1)),
              'terminal',values[-1]/model[-1]-1,'minima',np.where(values==values.min())[0]+1,
              'W8/W3',values[7]/values[2], 'zero-noise W8/W3',control[7]/control[2])


def forecasts(y,t):
    # W4..6 train, W7 onward test. Raw metrics already log-averaged by trio.
    train = slice(3,6)
    with np.errstate(divide='ignore',invalid='ignore'):
        z = np.log(y)
        for x in (t,np.log(t),None):
            if x is None:
                fit = z[5]
            else:
                avg = x[train].mean()
                shift = (x[6:]-avg)[:,None,None]
                fit = z[train].mean(0)+shift*beta(x[train],y[train])
            err = abs(z[6:]-fit)
            yield np.stack([err.mean(0),err[:-1].mean(0)])


def main(folder):
    slopes,plots,detail,coverage,future,palm = [],[],[],[],[],[]
    theory = np.genfromtxt('theory.csv',names=True,delimiter=',')
    for eps,nk,base,total in DESIGN:
        for cut,mask in masks(nk):
            key = [eps,nk,cut,mask]
            arr = load(folder,nk,eps,base,total,cut,mask)
            _,mid,start = windows(cut)
            t = start+.625
            def portion(idx):
                return group({k:v[idx] for k,v in arr.items()},mid,start)
            pool = portion(slice(None))
            trios = [portion(slice(i,i+3)) for i in range(0,total,3)]
            minus = [portion(np.arange(total)!=i) for i in range(total)]
            for i,x in enumerate(start):
                w = (mid>=x)&(mid<x+1.25)
                n = arr['n'][:,i]
                occ = arr['occ'][:,w]
                coverage.append(key+[i+1,total,n.sum(),n.min(),np.median(n),n.max(),w.sum(),
                                     (occ<2).sum(),occ.min(),np.median(occ),occ.max()])
                for c,ch in enumerate(channels):
                    unit = arr['raw'][:,i,:,c]
                    row = pool[i,:,c]
                    with np.errstate(invalid='ignore',divide='ignore'):
                        plots.append(key+list(ch)+[i+1,t[i],*row,row[0]/row[1],row[1]/row[2],
                            unit[:,1].min(),unit[:,1].max(),arr['zeros'][:,i,c].sum()])
            for a,b in ranges(len(t)):
                s = slice(a-1,b)
                fit = lambda y: beta(t[s],y[s])
                allfit = fit(pool)
                kloo = np.array([fit(y)[0] for y in minus])
                triofit = np.array([fit(y) for y in trios])
                single = np.array([fit(y) for y in arr['raw']])
                mean = triofit.mean(0)
                sd = np.full_like(mean,np.nan)
                if len(trios)>1:
                    sd[:3] = triofit[:,:3].std(0,ddof=1)
                sd[3:] = single.std(0,ddof=1)
                for c,ch in enumerate(channels):
                    m = mean[:,c]
                    slopes.append(key+list(ch)+[a,b,*m,*sd[:,c],allfit[0,c],kloo[:,c].min(),
                        kloo[:,c].max(),m[0]-m[1],m[1]-m[2]])
                    if cut==nk and mask=='tube':
                        for i,z in enumerate(triofit):
                            detail.append([eps,nk,*ch,base+3*i,a,b,*z[:,c]])
            if eps in (.03,.05) and cut==nk and mask=='tube':
                forecasting(palm,theory,nk,eps,start,arr)
                for j,y in enumerate(trios):
                    errs = np.stack(list(forecasts(y,t)))
                    for c,ch in enumerate(channels):
                        if ch[2]=='layer':
                            for metric in (0,4):
                                for trim in (0,1):
                                    future.append([eps,nk,*ch,base+3*j,labels[metric],len(t)-trim,
                                                   *errs[:,trim,metric,c]])
            if eps==.03 and cut==nk and mask=='tube':
                big = np.array(trios)
                if not (np.isfinite(big[:,:,:,0]).all() and (big[:,:,:,0]>0).all()):
                    print('P52 invalid data, see score.py for individual criteria')
                    continue
                print('P52.1',sum(beta(t[:3],y[:3,1,0])<-1e-8 and beta(t[4:7],y[4:7,1,0])>.05
                                  for y in arr['raw']))
                print('P52.2',sum(beta(t[:3],y[:3,0,0])<-1e-8 and min(
                        beta(t[4:j],y[4:j,0,0]) for j in [7,8])>1e-8 for y in big),
                        np.mean([beta(t[:7],y[:7,2,0]/y[:7,0,0]) for y in big]))
            if eps==.03 and cut==3000:
                sub = np.array(trios)
                if not (np.isfinite(sub[:,6,[0,2],0]).all() and (sub[:,6,[0,2],0]>0).all()):
                    print('P52.3 INCONCLUSIVE')
                    continue
                print('P52.3',np.log(big[:,6,0,0]/big[:,6,2,0]*sub[:,6,2,0]/sub[:,6,0,0]).mean())
    emit('coverage',tag+['window','runs','elements','min_n','median_n','max_n','bins',
                         'unavailable','min_bin','median_bin','max_bin'],coverage)
    emit('plots',cols+['window','centre']+labels+['K_H','H_A','min_R','max_R','zeros'],plots)
    emit('slopes',cols+['first','last']+labels+['sd_'+k for k in labels]+[
         'pooled_K','loo_min','loo_max','K_H_slope','H_A_slope'],slopes)
    emit('trios',['eps','nk','weight','layers','source','seed','first','last']+labels,detail)
    emit('errors',['eps','nk','weight','layers','source','seed','metric','last','exp','power','flat'],future)
    emit('palm',['eps','nk','layers','window','expected_n_per_run','observed_n_total','mean_control',
                 'forecast','grid_change','observed','relative_error','loo_min','loo_max'],palm)


if __name__=='__main__':
    main(Path(sys.argv[1]))
