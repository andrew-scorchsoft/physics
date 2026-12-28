import numpy as np
from mpmath import mpf,mp,findroot,sqrt
mp.dps=25
al=.1
def rQ(e,QN): return float(findroot(lambda r:r*r*(1+r*r/6)-mpf(al)*(mpf(e)*mpf(QN))**2,5))
def rM(M): return float(findroot(lambda r:r*(1+r*r/9)-mpf(M),5))
def nu(e,R):
    k2=(1+R*R/3)/R**2; return np.sqrt(.25+(1-e*e*(1+R*R/6)/(al*(1+R*R/3)))/k2),np.sqrt(k2)
from tab import load
R=load('t40II.q'); r=R[-1]
for r in R[-3:]: print('e=.4 II: rmin',r['rmin'],'rh(Q)',rQ('0.4',repr(r['QN'])),'rh(M)',rM(repr(r['M'])),'Nmin',r['Nmin'])
rh=rQ('0.4',repr(R[-1]['QN'])); n,k=nu(.4,rh); pN=2*(1+2*n)/(2+2*n); print('nu',n,'pred sig0 exp',1/pN,'psi exp',(n+.5)/pN); a,b=R[-3],R[-1]
L=np.log(a['Nmin']/b['Nmin']); print('meas sig0',np.log(a['sig0']/b['sig0'])/L,'psi+',np.log(a['psip']/b['psip'])/L)
# exterior of the e=0.45 deep point against extremal RN-AdS of horizon radius rh fixed by the extrapolation
d=np.loadtxt('prof45.txt'); rr,h=d[:,1],d[:,2]; rh=7.34775343211; M=rh*(1+rh**2/9); aQ2=rh**2*(1+rh**2/6)
print('extremal RN-AdS at rh: M',M,'Q_N',np.sqrt(aQ2/al)/.45,'k0',np.sqrt(1+rh**2/3)/rh, 'Omega=eQe/rh',.45*np.sqrt(aQ2/al)/rh)
for x in (7.36,7.4,7.5,8,10,15,30,80):
    i=np.argmin(np.where(d[:,0]>30,abs(rr-x),9e9)); r=rr[i]; NR=1-2*M/r+aQ2/r**2+r*r/18; print('x %.5f N_star %.9g N_RN %.9g rel diff %.2e psi %.2e'%(r,h[i]**2,NR,h[i]**2/NR-1,d[i,4]))
print('--- interior: x, N_star vs same RN'); 
for x in (1,3,5,6.5,7,7.3,7.34):
    i=np.argmin(np.where(d[:,0]<20,abs(rr-x),9e9)); r=rr[i]; NR=1-2*M/r+aQ2/r**2+r*r/18; print('x %.4f N_star %.5g N_RN %.5g psi %.4g'%(r,h[i]**2,NR,d[i,4]))
i=(d[:,0]>14)&(d[:,0]<34); p=np.polyfit(d[i,0],np.log(d[i,4]),1); q=np.polyfit(d[i,8],np.log(d[i,4]),1); n,k=nu(.45,rh); print('throat fit dlnpsi/dl',p[0],'per ln(lapse)',q[0],'pred',-k*(.5+n),-(.5+n),'slow root',k*(n-.5),n-.5)
for e,rh in ((.42,4.5383),(.43,5.1262),(.44,5.9564),(.45,7.34775),(.455,8.5969),(.46,11.063)):
    from scipy.optimize import brentq
    f=lambda r:.25+(1-e*e*(1+r*r/6)/(al*(1+r*r/3)))/((1+r*r/3)/r**2)
    print(e,'rh',rh,'nu^2',f(rh),'radius where nu=0:',brentq(f,2,60) if f(2)<0 else None)
