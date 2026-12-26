"""Checks made after opening the folder."""
from ref_potential import *
from ref_run3 import paper_list, rule
from ref_run2 import Vdiag, F
from math import pi
# A. the two plotted squares of 1907.07153
for a3,l1 in ((-4,3.1),(-3.7,2.6),(-4,3.2),(-3.7,2.7)):
    k=mk(l1=l1,l2=.5,l3=3,l4=-.5,r1=1,r2=.5,r3=3,r4=-.5,a1=.5,a3=a3)
    print('plane point',a3,l1,'list slack %.4f'%paper_list(k),' exact rule %.5f'%rule(k),' 20-field min %.2e'%(4*minimise(k,20)[0]))
# B. 2506.09319: is the authors' point inside eq. (5.4), 0<=mu_i^2<=4 pi v_h^2, at v_R=10 TeV, r=1e-3?
p=dict(l1=637/3000,l2=.05,l3=.1,l4=.5,r1=.3,a1=.1,a2=.1,a3=.6); vh,vR,r=246.,1e4,1e-3
k1=vh/(1+r*r)**.5; k2=r*k1
# V = +mu1^2 N + mu2^2 2ReT + mu3^2 nR + quartic, N=(k1^2+k2^2)/2, ReT=k1k2, nR=vR^2/2 ; dV/dvR=0
mu3=-(p['r1']*vR**2+p['a1']*vh**2/2+2*p['a2']*k1*k2+p['a3']*k2**2/2)
print('2506.09319 point: mu3^2 = %.3g GeV^2 (printed sign convention); (5.4) allows 0 to %.3g'%(mu3,4*pi*vh**2))
print('  even with the opposite sign (5.4) needs rho1 <~ %.4f at vR=10 TeV'%(4*pi*vh**2/vR**2))
# C. with kappa1,kappa2>=0 and every quartic >=0 the paper's three-variable polynomial cannot be negative; the witness needs kappa2<0
rng=np.random.default_rng(0); m=9
for _ in range(20000):
    a,b,w=rng.uniform(0,1,3); m=min(m,float(Vdiag(a,b,w,mk(**p))))
print('  that point on kappa_i>=0: min sampled V4 = %.2e (>=0); at kappa=(1,-1): %.3f'%(m,Vdiag(1.,-1.,0.,mk(**p))))
# D. DEAD-ENDS: "the list can fail only if lambda3<2|lambda2| and alpha1<-alpha3/2"
r_=np.random.default_rng(3); found=None
while found is None:
    k=mk(l1=r_.uniform(.3,1),l2=r_.uniform(0,.3),l3=r_.uniform(.6,1.5),l4=r_.uniform(-.8,.8),r1=r_.uniform(.3,1),a1=r_.uniform(-1.5,0),a3=r_.uniform(0,3)); k['r3']=2*k['r1']+.5
    if k['l3']>2*abs(k['l2'])+.1 and paper_list(k)>.01 and rule(k,201,61)<-.05: found=k
print('counterexample to DEAD-ENDS line 3:',{a:round(b,3) for a,b in found.items() if b},'list slack %.3f rule %.3f sphere %.2e'%(paper_list(found),rule(found),4*minimise(found,20)[0]))
# E. 1401.3345: tree CP-even masses at the printed settings
MW,k1,vR=80.399,227.91,2543.2
kk2=(246.0**2-k1**2)**.5
l1,l2,l3,a1,a2,a3,r1=.118,.2,-.234,.5,.5,.5,.003
q=lambda x:l1*((x[0]**2+x[1]**2)/2)**2+(2*l2+l3)*(x[0]*x[1])**2+r1*x[2]**4/4+(a1*(x[0]**2+x[1]**2)/2+2*a2*x[0]*x[1]+a3*x[1]**2/2)*x[2]**2/2
x0=np.array([k1,kk2,vR])/1000
def grad(f,x,h=1e-4): return np.array([(f(x+h*e)-f(x-h*e))/(2*h) for e in np.eye(3)])
g=grad(q,x0); A=np.array([[x0[0],2*x0[1],0],[x0[1],2*x0[0],0],[0,0,x0[2]]]); mu=np.linalg.solve(A,g)
tot=lambda x:q(x)-mu[0]*(x[0]**2+x[1]**2)/2-2*mu[1]*x[0]*x[1]-mu[2]*x[2]**2/2
H=np.array([(grad(tot,x0+1e-4*e)-grad(tot,x0-1e-4*e))/2e-4 for e in np.eye(3)])
print('1401.3345 CP-even squared masses, TeV^2:',np.round(np.linalg.eigvalsh(H),3))
# F. 2012.13686: how large may the unprinted rho4 be before the floor is lost?
for n,(m2,m3,mpp) in enumerate([(8,.04,8),(8,.5,8),(8,1,8),(8,2,8),(10,2,10)],1):
    r1=m3**2/200;r2=mpp**2/200;r3=2*r1+m2**2/50
    print(f'  BP{n}: floor for |rho4| < {r2+r1+r3/2:.3f}; list asks {r2+(r3-2*r1)/2:.3f}')
