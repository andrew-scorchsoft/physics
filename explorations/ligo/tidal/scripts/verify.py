"""Rerun the main numbers (about a minute, two with the data). Needs g++, NumPy and SciPy. Give a folder holding the two GW170817 files (README) to add that test."""
import sys,os,subprocess
from love import *; from independent import star2; from anchored import *; import two_branch,least,loophole
bad=0
def check(n,v,w,t):
    global bad; ok=abs(v-w)<=t; bad+=not ok; print('ok  ' if ok else 'FAIL',n,'%.6g'%v,'(expected %.6g)'%w,flush=True)
for s,w in ((1.,2.173904),(.5,8.542677),(1/3,22.919935)):
    q=qmax(s); check(f'least Lambda, s={s:.3f}, main code',linear(s,q)['L'],w,1e-4); check('   second code',star2([0.],[1.],[1/s],q)['L'],w,1e-4)
T=least.local(1/3,n=15); check('small jumps and soft slices all raise Lambda at s=1/3 (1=yes)',float(min(min(t[2] for t in T),min(t[4] for t in T if t[4]!=''))>0),1,0)
for s,w in ((1.,58.682),(1/3,459.227)):
    check(f'published kind of floor at 0.7 of the heaviest mass, s={s:.3f}',two_branch.one(s,.7)['L'],w,.01)
    r=two_branch.solve(s,.03*s,.7); check('   same mass, second branch',r[0]['L'],{1.:2.1741,1/3:22.92}[s],1e-3)
    P,E,K=[0.,.03*s],[1.,r[2]],[1/s,1/s]; lo,hi=.2*s*r[2],8*s*r[2]
    g=np.geomspace(lo,hi,60); i=int(np.argmax([star2(P,E,K,x,1e-9)['M'] for x in g])); z=star2(P,E,K,g[i],1e-9)
    check('   second code: peak mass over first-branch mass',z['M']/r[1],.7,2e-3)
for s,w,v in ((1.,59.0814,2.682),(.5,193.529,17.66)):
    check(f'nuclear matter to saturation, 2-sun heaviest star, 1.4 suns, s={s}: one jump',floor_one(1.4,2.,s,RHOS)['L'],w,.02); check('   second branch',floor_two(1.4,2.,s,RHOS)['L'],v,.03)
check('   one jump at s=1/3',floor_one(1.4,2.,1/3,RHOS)['L'],469.811,.05)
r=loophole.scan(1/3,1.,2.); check('   heaviest second-branch star at s=1/3 (suns)',r[1],.4715,.01); check('   least Lambda on it',r[2],28.36,.3)
r=floor_two(.9,2.,1.,1.1*RHOS); check('T15 idea: 0.9 suns, nuclear matter to 1.1 saturation, s=1 (claimed at least 150)',r['L'],2.532,.02)
import caps
for rm,w in ((1.,.3945),(1.5,.5818)): check(f'critical cap, fast, SLy to {rm} x saturation (referee 0.395, 0.58)',caps.fast_cap('SLy',rm),w,.002)
check('critical cap, fast, MS1 to 1 x saturation',caps.fast_cap('MS1',1.),.3719,.002)
set_slow(1); S=caps.Mat('SLy',1.,1/3); r=caps.slow_least(S,1.4); check('slow phase changes, s=1/3, SLy to saturation: Lambda at 1.4 suns',r['L'],37.94,.05); check('   radius in km',r['R']*caps.KMU,9.71,.02)
check('critical cap, slow',caps.slow_cap('SLy',1.),.2315,.001); set_slow(0); check('   least cap for 2 suns, the same',caps.least_cap('SLy',1.),.2315,.001)
if len(sys.argv)>1: subprocess.check_call([sys.executable,os.path.join(os.path.dirname(os.path.abspath(__file__)),'gw170817.py'),sys.argv[1]])
print('all checks passed' if not bad else f'{bad} FAILED'); sys.exit(bool(bad))
