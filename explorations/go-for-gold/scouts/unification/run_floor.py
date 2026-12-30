"""Floor now, value of a x10 better limit in each channel, hidden pattern for single missing channel."""
import copy
from multiprocessing import Pool
from su5_floor import solve,LIM
def job(a):
    name,L=a; m,r,x=solve(L,n=24,seed=hash(name)%1000); return name,1e14*m**.25,{k:float(round(v/m,2)) for k,v in r.items()}
if __name__=='__main__':
    J=[('now',LIM['now']),('all x10',{k:10*v for k,v in LIM['now'].items()}),('all x30',{k:30*v for k,v in LIM['now'].items()})]
    J=J[:1]
    grp={'e pi':('pe','npe'),'mu pi':('pm','npm'),'e K':('ke',),'mu K':('km',),'nu pi':('pinu','npi'),'nu K':('kpnu','nk')}
    for g,ks in grp.items():
        J.append((g+' x10',{k:v*(10 if k in ks else 1) for k,v in LIM['now'].items()}))
    with Pool(4) as p:
        for n,M,r in p.imap_unordered(job,J): print('%-16s MX>%.2e'%(n,M),r,flush=True)
