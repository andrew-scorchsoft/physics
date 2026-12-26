import sys,time,collections; from real import *
rng=np.random.default_rng(10+int(sys.argv[1]));c=collections.Counter();t0=time.time();out=[]
while time.time()-t0<50:
    par=(rng.uniform(2.4,3.6),rng.uniform(2.,3.6),rng.uniform(1.4,2.6),rng.uniform(60,350),rng.uniform(.5,1.6),1.);c['tried']+=1
    try:
        e=E(*par)
        if e.had(e.pt)[1]>1: c['acausal']+=1;continue
        if e.pt<=e.sg[2][0]: c['pt low']+=1;continue
        M1,R1=star(e,e.pt*.9999)
        M0,_=star(e,e.pt*.97)
        if M0>=M1: c['past max']+=1;continue
        if M1<2: c['M<2']+=1;continue
        # R1.4 by bisection in p
        a,b=5.,e.pt
        for _ in range(14):
            q=(a*b)**.5; a,b=(q,b) if star(e,q,tol=1e-5)[0]<1.4 else (a,q)
        R14=star(e,b)[1]
        if not 11<=R14<=13.6: c['R14 out']+=1;continue
        c['pass obs']+=1
        hi=e.pt*np.geomspace(1.0001,12,36);H=np.array([star(e,p) for p in hi]);m,rr=H.T
        up=np.where(np.diff(m)>0)[0]
        if not len(up): c['no 2nd family']+=1;continue
        if m[1]>=m[0]: c['connected']+=1
        t=up.max()+1;C1=MS*M1/R1;C2=MS*m[t]/rr[t];c['2nd family']+=1
        if m[t]<M1 and C2>C1: c['COUNTEREXAMPLE']+=1;out.append((par,R14,M1,R1,C1,m[t],rr[t],C2,hi[t]))
    except Exception as x: c['err '+type(x).__name__+str(x)[:40]]+=1
print(dict(c))
for o in out[:3]:
    s=star(E(*o[0],smooth=.004),o[8]*.95+E(*o[0]).j*.004,True)
    print(' par',np.round(o[0],3),'R1.4=%.2f heaviest M=%.3f R=%.2f C=%.4f | 2nd M=%.3f R=%.2f C=%.4f'%o[1:8],'| mode test: M=%.3f stable=%s'%(s[0],s[2]))
