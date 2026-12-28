# solve at given R list and N, starting from the nearest saved solution at that R
from hv import *; import glob
saved=lambda:{float(f.split('_R')[1].split('_N')[0]):f for pat in ('c_R*_N16.pkl','f_R*_N16.pkl') for f in sorted(glob.glob(pat))}
if __name__=='__main__':
  N=int(sys.argv[1]); fo=open(f'final_N{N}.txt','a')
  for R in map(float,sys.argv[2:]):
    t=time.time(); S=saved(); r0=min(S,key=lambda r:abs(np.log(r/R))); G0,q0,a0,z0=load(S[r0]); ex=G0.R==R
    if not ex:
        ks=sorted(S,key=lambda r:abs(np.log(r/R)))[:3]; A=[(load(S[k])[2:]) for k in ks]
        a0=np.polyval(np.polyfit(ks,[x[0] for x in A],2),R); z0=np.polyval(np.polyfit(ks,[x[1] for x in A],2),R)
    G=build(**auto(R,N)); q,a,zh,ok=newton(G,transfer(G0,q0,G),a0,z0,verbose=0,maxit=16,cap=.5)
    if not ok: print(R,'FAILED',flush=True); continue
    X=G.xi(q); m=max(X,key=X.get); L=f'{R:.6g} {a:.9f} {zh:.7f} {X[m]:.1e} {m} hole:{max(v for k,v in X.items() if k[0] in "TAN"):.1e} t{time.time()-t:.0f}'
    print(L,flush=True); fo.write(L+'\n'); fo.flush(); save(G,q,a,zh,f'f_R{R:.6g}_N{N}.pkl')
