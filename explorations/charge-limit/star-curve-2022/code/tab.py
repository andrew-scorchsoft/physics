import sys
def load(fn):
    R=[]
    for ln in open(fn):
        t=ln.split()
        if not t or t[0]!='pt' or t[8]!='0': continue
        R.append({t[i]:float(t[i+1]) for i in range(1,len(t)-1,2)})
    return R
def show(name,R,e,idx):
    print(name); print('| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |')
    print('|---|---|---|---|---|---|---|---|---|')
    for i in idx:
        r=R[i]; w=r['A0']*r['sig0']; nm=r['Nmin']; 
        if nm>1e50 or nm==100.: nm=float('nan') if r['Om']>100 else 1.;x=0.
        else: x=r['rmin']
        g=lambda v:'%.6g'%v
        print('| %.5f | %.6f | %s | %s | %s | %s | %s | %s | %s |'%(r['s0'],r['Om'],g(w),g((r['Om']-w)/e),g(r['M']),g(r['QN']),'%.4g'%nm,'%.6g'%x,'%.4g'%r['sig0']))
def pick(R,n):
    m=len(R); return sorted(set(int(round(i*(m-1)/(n-1))) for i in range(n)))
if __name__=="__main__":
  a=load('t40.fam'); show('e=0.4 main family',a,.4,pick(a,16))
  b=load('t40II.ld'); show('e=0.4 second family',b,.4,pick(b,14))
  c=load('../work/t45.ld'); c=[r for r in c if r['Nmin']>1e-4]; show('e=0.45',c,.45,pick(c,18))
  q=[r for r in load('../work/t45.q') if r['Nmin']<1e-4]; show('e=0.45 deep (quad)',q,.45,pick(q,12))
  d=load('t50b.ld'); show('e=0.5',d,.5,pick(d,22))
  f=load('t100.ld'); show('e=1',f,1.,pick(f,14))
