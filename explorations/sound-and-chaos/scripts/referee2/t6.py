import sys,time;from t4 import run; import numpy as np
rng=np.random.default_rng(5);t0=time.time();c=dict(tot=0,st=0,vs=0,vu=0,skip=0);mg=9;mx=-9
while time.time()-t0<100:
    k=rng.uniform(-.1,.5);cc=rng.normal(0,.12,3);ph=rng.uniform(.2,2.2,2)
    try: r=run(k,cc,ph,13.)
    except Exception: c['skip']+=1;continue
    if max(abs(r[4]))>300: c['skip']+=1; continue
    st=len(r[3])==0 and r[2]>0;c['tot']+=1;c['st']+=st;v=r[0]>r[1]+1e-6
    if st: mg=min(mg,r[1]-r[0]);mx=max(mx,r[0]*2);c['vs']+=v
    else: c['vu']+=v
    if st and v: print('VIOL',k,cc,ph,r)
print(c,'min gap',mg,'max n cs2',mx)
