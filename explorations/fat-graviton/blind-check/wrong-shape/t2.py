# per-run centring offsets implied by figure curve, for bins holding a single run
import sys;sys.path.insert(0,sys.argv[1])
from model import *
P=Pattern(); f=json.load(open(sys.argv[1]+'/fig5a.json')); runs=json.load(open(sys.argv[1]+'/runs.json'))
c=np.array(f['curve'][0]); s=np.array([r[1] for r in runs])
for a,b in c[:39]:
    # bins: runs whose s+4.05 near; list members within the bin (nearest curve abscissa)
    mem=[r for r in runs if abs(np.log((r[1]+4.05)/a))==min(abs(np.log((r[1]+4.05)/c[:,0])))]
    n=P.torque(120,(np.array([r[1] for r in mem])+4.05)*1e-3,newton(),.0004)
    w=np.array([r[3]**-2 for r in mem]); 
    if len(mem)<=3: print(round(a,1),[r[0][3:] for r in mem],'ratio at bin s %.4f'%(b/P.torque(120,[a*1e-3],newton(),.0004)[0][0]),' implied d um (rel .9855): %.1f'%(1e3*np.sign(1-b/P.torque(120,[a*1e-3],newton(),.0004)[0][0]/.9855)*abs((1-b/P.torque(120,[a*1e-3],newton(),.0004)[0][0]/.9855)*(n[0]/n[1])[0])**.5))
# centring sets
from scipy.optimize import least_squares
cs=json.load(open(sys.argv[1]+'/center.json')); c0,c1,c2,c3=.376,5.046,.824,-1.216
for k in (0,1,3,4):
    d=[r for r in cs if r[0]==k and not(k==1 and r[1]=='run6307')]
    x,y,N,e=np.array([r[2:] for r in d]).T
    sg={0:.169,1:.085,3:.085,4:.082}[k]
    F=c1+c2*np.exp(c3*sg)
    f2=lambda p:(p[2]*(c0+(1-c0)*np.cos(F*np.hypot(x-p[0],y-p[1])))-N)/e
    r=least_squares(f2,[-.13,-2.13,1.2],x_scale=[.01,.01,.1]);C=np.linalg.inv(r.jac.T@r.jac)
    print('set',k,r.x.round(4),np.sqrt(np.diag(C)).round(4),'chi2',round(2*r.cost,1),len(x)-3)
# compare J0 expansion with thesis empirical curve at d=.032
for sg in (.055,.1,.3): 
    n=P.torque(120,[sg],newton(),0); print(sg, 1-n[1]/n[0]*.032**2, c0+(1-c0)*np.cos((c1+c2*np.exp(c3*sg))*.032))
