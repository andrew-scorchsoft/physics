"""G26: explicit C-infinity completion with peak rate barely above F_* (y_b=3), checked as an
event horizon by launching neighbouring outgoing rays; and F slightly below F_* failing."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from g26_rates import record,Pb,RN,L
BL=2e-5
r,p,J,Fb=map(float,record(3)); Fs=brentq(lambda F:Pb(F,r)-J*p,.01,.04,xtol=1e-14)
st=lambda t:np.where(t<=0,0.,np.where(t>=1,1.,1/(1+np.exp(np.clip(1/np.clip(t,1e-9,1)-1/np.clip(1-t,1e-9,1),-700,700)))))
def run(F,C,w,tau,V=400,dense=False):
    P0=(J+C)*p; Rp2=None
    mv0=Fb*((J+C)/J)**2
    def rate(v): return (mv0+(F-mv0)*st(v/BL))*(1-st((v-tau)/w))
    f=lambda v,z:[z[1]/(2*z[0]),(1-L*z[0]**2)*z[1]/(2*z[0])-2*rate(v)]
    e=lambda v,z:z[0]-.72; e.terminal=True
    q=solve_ivp(f,(0,BL),[r,P0],rtol=1e-11,atol=1e-14,method='DOP853',max_step=BL/50)
    return solve_ivp(f,(BL,tau+w),q.y[:,-1],rtol=1e-11,atol=1e-14,method='DOP853',max_step=w/8,dense_output=dense,events=e),rate
print('F*=%.8f F_b=%.8f'%(Fs,Fb))
for fac in (1.01,1.001,.99):
    F=fac*Fs; C=1e-6*J; s,rate=run(F,C,.2,300.); z=s.y; j=np.where(z[1]<=0)[0]
    if len(j)==0: print('F/F*=%g: ray passes R_N before stopping: R=%.5f P=%.3e'%(fac,z[0,-1],z[1,-1])); continue
    if z[0,j[0]]>RN: print('F/F*=%g fails, P=0 only beyond R_N: R=%.6f'%(fac,z[0,j[0]])); continue
    vz=np.interp(0,-z[1,j[0]-1:j[0]+1],s.t[j[0]-1:j[0]+1]); w=.004
    g=lambda tau:run(F,C,w,tau)[0].y[1,-1]
    tau=brentq(g,vz-2*w,vz,xtol=1e-14); s,rate=run(F,C,w,tau,dense=True); Rf=s.y[0,-1]; mf=(Rf-L*Rf**3/3)/2; m0=(r-L*r**3/3-(J+C)*p)/2
    print('F/F*=%g: stops at R_f=%.8f < R_N=%.8f, 9 Lambda m_f^2=%.6f, m(b)=%.5f>0, max rate/F*=%.6f, min P on way %.1e'%(fac,Rf,RN,9*L*mf*mf,m0,max(rate(np.linspace(0,tau+w,5000)))/Fs,s.y[1,:-1].min()))
    vv=np.r_[np.linspace(0,BL,200),np.linspace(BL,tau+w,40001)[1:]]; rr=rate(vv); mm=m0+np.r_[0,np.cumsum((rr[1:]+rr[:-1])/2*np.diff(vv))]
    for dR in (1e-4,-1e-4):
        fr=lambda v,q:[(1-2*np.interp(v,vv,mm)/q[0]-L*q[0]**2/3)/2]
        ev=[lambda v,q:q[0]-1.5,lambda v,q:q[0]-.02]
        for e in ev:e.terminal=True
        # after freeze escape is slow near R_N: rate h(R_f)/(2R_f)
        q=solve_ivp(fr,(0,1e5),[r+dR],events=ev,rtol=1e-10,atol=1e-12); print('   neighbour',dR,'ends at r=%.3f'%q.y[0,-1],'v=%.1f'%q.t[-1])
