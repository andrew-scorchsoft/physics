# random leaves: do ordinary solutions at random points of the cell stay in the cell's enclosures at every step end?
import random,re,subprocess,sys,glob
from num import *
random.seed(3); L=[l.split() for f in glob.glob(sys.argv[1]+'/leaf_*.txt') for l in open(f) if l[0]=='C']
tot=0;bad=0;tight=0
for w in random.sample(L,int(sys.argv[2])):
    s0,s1,h0,h1=map(float,w[1:5]); out=subprocess.run(['./prove','-t']+w[1:5],capture_output=True,text=True).stdout.split('\n')
    rows=[]
    for l in out:
        m=re.match(r'^([\d.]+) [\d.]+ \{(.*)\}$',l)
        if m: rows.append((float(m[1]),[tuple(map(float,p.split(','))) for p in re.findall(r'\[([^\]]*)\]',m[2])]))
    if not rows: continue
    assert out[-2][0]=='1',out[-2]
    x0=.5*np.log(1/128)
    for k in range(4):
        s=random.uniform(s0,s1) if k<2 else random.choice([s0,s1]); th=random.uniform(h0,h1) if k<2 else random.choice([h0,h1])
        xs=[.5*np.log(E[5][0]) for _,E in rows]; r=solve_ivp(rhs,(-10,xs[-1]+1e-9),[1/3,th,np.pi/4,0,.5],args=(s,th),rtol=1e-11,atol=1e-13,method='LSODA',t_eval=xs)
        for j,(t,E) in enumerate(rows):
            for i in range(5):
                lo,hi=E[i]; val=r.y[i,j]; tot+=1; exc=max(lo-val,val-hi)
                if exc>1e-7*max(1,abs(val)): bad+=1; print('OUT',s,th,t,i,val,lo,hi)
print('values',tot,'outside',bad)
