#!/usr/bin/env python3
"""Reproduces the main claims of REPORT.md in about a minute.  Row: two photons + eight lambda, S=1, unless stated.
Needs code/ (engine) and ampy.py, gform.py, levels.py, edge.py in this folder."""
import os,sys,time
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ.setdefault(v,'1')
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from ampy import *
from gform import g_form
from levels import LF
from edge import H as Hx,IB,OmA,OmA_lev,flux
from math import gamma
t0=time.time();bad=[]
def ok(name,c,msg=''):
    print(('PASS ' if c else 'FAIL ')+name,msg,'[%.0fs]'%(time.time()-t0),flush=True)
    if not c:bad.append(name)
C=(2*np.pi)**11/2;k0=1/(2*np.pi**4);V4=(np.arange(4)+.5)/4
GEN[(8,16001)]=13445;GEN[(12,1009)]=978;GEN[(9,4001)]=722
K=ph0(B1,k1of(1.),1);He=lambda X:-C*float(g_form(X))
mean=lambda f:np.mean([f(v) for v in V4],axis=0)
bare=lambda X,hs,lo,N,p=None:mean(lambda v:ampy(X,hs,ls(lo),N,1,K,k1of(1.),V2(),v,pics=p))*np.exp(X*hs)
# 1 exact bare density
for X,N in ((2.,4001),(3.,16001),(4.,16001)):
    r=bare(X,np.array([0.,.5]),ORB,N)/He(X)-1;ok('bare(B)=exact H, no h-dependence beyond e^{-hX}, X=%g'%X,abs(r).max()<2e-3*(X/4)**12,np.round(r.real,9))
s=sum(C*LF[n](6/2/np.pi)*np.exp(-3.*n) for n in range(7));ok('open-channel levels resum at X=6',abs(s/-He(6.)-1)<2e-4,'level 0 %.4g, level 1 %.4g, total %.4g'%(C*LF[0](6/2/np.pi),C*LF[1](6/2/np.pi)*np.exp(-3),s))
# 2 dressed minus bare is a total derivative, order dependent
X=2.;hs=np.array([0.,1/X,2/X]);L=2*np.pi**2/X**2*(1-196*np.exp(-4*np.pi**2/X))
pA=k0*(4*X**2-6*X**3*hs+X**4*hs**2+(X**3-X**4*hs)*L);b=bare(X,hs,ORB,4001)
fA=four_y(X,hs,ORA,1009,.25,S=1.)*np.exp(X*hs)
bA=bot_y(X,hs,ORA,4001,.25,S=1.)*np.exp(X*hs)
dA=((fA-bA)/He(X)).real
print('   four-bare, order A:',dA,' derivative form:',pA,'  (v=.25 only, N=1009)')
ok('order A: four - bare = d/dX[XH e^{-hX}(X^3-hX^4)]/(2pi^4)',abs(dA-pA).max()<5e-3)
o=mean(lambda v:one_y(X,hs,ORB,4001,v,S=1.))*np.exp(X*hs);ok('order B: one - bare = 0 at X=2',abs(o/b-1).max()<1e-5,np.round((o/b-1).real,8))
# 3 failure tests
q=bare(X,hs,ORB,4001,'++++----')/He(X)-1;P=-X**2/2/np.pi**2-1.5*k0*X**3;dP=-X/np.pi**2-4.5*k0*X**2;R=.5*k0*X**4
pq=dP+P*(L+1/X)-hs*P+hs*(2*k0*X**3+R*(L+1/X))-hs**2*R
ok('failure test 1: picture changers moved on one side only are noticed',abs(q).min()>1 and abs(q-pq).max()<1e-4,np.round(q.real,5))
Xs=2*np.log(10);tot=OmA(Xs,0)*Hx(Xs)[0];bb=IB(Xs,0.);no1=tot-OmA_lev(Xs,0,1)
ok('failure test 2: leaving out level 1 is noticed',abs(no1/bb)>10*abs(tot/bb),'with %.3f, without %.3f'%(tot/bb,no1/bb))
sh=(IB(Xs+.1,0.)-bb)/bb;ok('failure test 3: dressed cut moved by 0.1 is noticed',sh>.05,'R=%.3f'%sh)
# 4 cut lengths from the sewing maps
def mob(a,q=1.):
    k=-q/(4*a*a);M=np.array([[-4*k,2*k],[-2*k,1+k]]);t=np.trace(M)/np.sqrt(np.linalg.det(M));return 2*np.arccosh(t/2)
for a in (2.5,10.,100.):
    e=2*np.arccosh(a*(1+3/(4*a*a))/2);print('   alpha %g  X* %.6f  2ln(alpha)-1/(2alpha^2) %.6f'%(a,mob(a),2*np.log(a)-1/(2*a*a)));ok('tadpole cut formula',abs(mob(a)-e)<1e-6)
# 5 radial weight
aw=1/(16*np.pi**3);h1=3*np.sqrt(aw)*gamma(3)/gamma(3.5);print('   <h> = %.6f sqrt(g_B)'%h1)
for a in (2.5,10.,100.,1000.):
    Xs=2*np.log(a);R=lambda h:OmA(Xs,h)*Hx(Xs)[0]/IB(Xs,h);d=(R(1e-4)-R(0.))/1e-4
    print('   alpha %g: cylinder-only, order A: R(h=0)=%+.4f, sqrt(g_B) coefficient %+.4f ; photon-wall cell %+.3f'%(a,R(0.),d*h1,flux(Xs,0.,12)[1]/flux(Xs,0.,12)[0]))
print('ALL PASS' if not bad else bad,'%.0fs'%(time.time()-t0))
