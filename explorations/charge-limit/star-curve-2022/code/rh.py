import re
from mpmath import mp, mpf, sqrt, findroot, log
mp.dps=30
rows=[]
for ln in open('../work/t45.q'):
    if not ln.startswith('pt'): continue
    t=ln.split(); d={t[i]:t[i+1] for i in range(1,len(t)-1,2)}
    rows.append({k:mpf(v) for k,v in d.items()})
al=mpf(1)/10
f=[r for r in rows if r['st']==0 and r['Nmin']<mpf(10)**-9]
print(len(f))
rM=lambda M:findroot(lambda r:r*(1+r*r/9)-M,7.3)
rQ=lambda QN:findroot(lambda r:r*r*(1+r*r/6)-al*(mpf('.45')*QN)**2,7.3)
rk=lambda k:findroot(lambda r:(1+r*r/3)/r**2-k*k,7.3)
last=f[-1]
print('rmin last',last['rmin'],'Nmin',last['Nmin'],' rh(M)',rM(last['M']),' rh(Q)',rQ(last['QN']))
def nu(R,e=mpf('.45')):
    k2=(1+R*R/3)/R**2; return sqrt(mpf(1)/4+(1-e*e*(1+R*R/6)/(al*(1+R*R/3)))/k2)
R=mpf('7.3477534'); n=nu(R); p=2*n/(2*(1+2*n)/(2+2*n)) ; pN=2*(1+2*n)/(2+2*n)
print('nu',n,'predicted: Nmin~sig0^',pN,' sig0 exp',1/pN,'psi+ exp',(n+mpf(1)/2)/pN,'rh exp',2*n/pN)
p=2*n/pN
for q in ('rmin','QN','M','s0','A0','Om','kth'):
    print(q)
    v=lambda r:{'QN':lambda:rQ(r['QN']),'M':lambda:rM(r['M'])}.get(q,lambda:r[q])()
    for i in range(6,len(f),5):
        a,b=f[i-5],f[i]; x=(a['Nmin']/b['Nmin'])**p
        print('  %.1e'%b['Nmin'],mp.nstr((x*v(b)-v(a))/(x-1),14))
R=rQ(f[-1]['QN']);
