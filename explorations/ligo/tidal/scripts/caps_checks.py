"""Checks on caps.py: (a) do small changes to the family lower the fast critical cap? (b) numerical settings, (c) the referee's solver and
finite-element frequency on the slow-stable star of least Lambda. Writes caps_checks.txt when redirected."""
import sys,warnings; warnings.filterwarnings('ignore')
from caps import *
print('fast critical cap, SLy to 1x saturation (60-point nuclear table in this block):',round(fast_cap('SLy',1.,n=60),4))
for t,kw in (('small early jump, 1.5e13 g/cm3',dict(de1=.015)),('first branch 5% softer slope',dict(f1=1.05)),('far side 5% softer slope',dict(f2=1.05)),('jump at 2.05 suns',dict(M0=2.05)),('jump at 1.95 suns',dict(M0=1.95))): print('  ',t,round(fast_cap('SLy',1.,n=60,**kw),4),flush=True)
for f in (.984,1.016): print('   trusted density times',f,round(fast_cap('SLy',f,n=60),4),flush=True)
for n in (40,160,400): print('MS1 to 2x saturation,',n,'nuclear points:',round(fast_cap('MS1',2.,n=n),4),flush=True)
p,e=nuclear('MS1',2*RHOS); k=np.diff(e)/np.diff(p); print('MS1 alone weighs',round(star(p[:-1],e[:-1],k,p[-1])['M']*MU,3),'suns at 2x saturation, so little more is needed beyond the anchor')
import referee_slow as R
set_slow(1); S=Mat('SLy',1.,1/3); t=slow_least(S,1.4); L=S.full(t['e2']); print('least slow star at s=1/3: Lambda %.2f radius %.2f km jump %.0f MeV/fm3 surface C %.3f'%(t['L'],t['R']*KMU,t['e2']*560.96,t['C']))
base=R.crust(nt=1.); p=R.pcrit(base,0.,1/3); a=R.build(base,[(0.,1/3,p),(t['e2']*560.96,1/3,1)]); h0=a[len(a)-1].h0; hc=h0+np.linspace(1e-3,.6,600); o=R.seq(a,hc,30); j=int(np.argmin(abs(o[:,0]-1.4)))
print('   referee solver: M %.4f R %.3f Lambda %.2f; unstable modes fast %d slow %d; finite-element omega^2 (slow) %.2e; at 10%% deeper centre %.2e, 40%% deeper %.2e'%(*o[j,:3],*o[j,4:6],R.omega2(a,hc[j])[0],R.omega2(a,h0+1.1*(hc[j]-h0))[0],R.omega2(a,h0+1.4*(hc[j]-h0))[0]))
