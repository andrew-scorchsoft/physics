# barrier for a general cap s (non-sharp, apex C*(s)+marg), parameter file + job list.  usage: gen.py s [marg]
import sys; from fail import *; from numpy.polynomial import polynomial as Po
s=float(sys.argv[1]); marg=float(sys.argv[2]) if len(sys.argv)>2 else 2e-4; k=1/s; th=(s-1/3)/(2/3); tag='g%s'%sys.argv[1]
hh=np.linspace(.3,.9,31); xt=[]; 
for h in hh:
    xt.append(linstar(h,k).y[3,-1])
    if xt[-1]<0: break
hs=brentq(lambda h:linstar(h,k).y[3,-1],hh[len(xt)-2],hh[len(xt)-1],xtol=1e-13); Cs=linstar(hs,k).y[0,-1]; C0=round(Cs+marg,6)
J0=round(.6+.4*th,4); MV=round(1.6+.65*th,4); M1=round(.5+.5*th,4); JV=J0*MV/(1-MV)
T=[]
for a in np.linspace(.02,1,160)*hs: u=linstar(a,k).y[:,-1]; T.append((u[3]*u[2]/(u[0]/(1-2*u[0])-u[3]),u[0]))
T=np.array(T)[::-1]; pos=T[T[:,0]>=-1e-6]; neg=T[(T[:,0]<0)&(T[:,1]<.97*Cs)]
Minv=lambda J:J0/(J+J0)  # monotone in -1/J-type coordinate: use q=J0/(J+J0)=1-M
T[0,0]=abs(T[0,0]); q=1-T[:,0]/(T[:,0]+J0); far=(T[:,0]>0)|(T[:,0]<JV*.9); lin=lambda M:np.interp(-M,-(1-q[far])[::-1],T[far,1][::-1]) 
c1=round(float(np.interp(M1,1-q[far],T[far,1]))+.0031-.0012*th,5); cV=round(float(np.interp(JV,neg[::-1,0] if neg[0,0]>neg[-1,0] else neg[:,0],neg[::-1,1] if neg[0,0]>neg[-1,0] else neg[:,1]))+.0084-.0007*th,5)
ga=lambda J:np.interp(-J,[.11,.28,.43,.58,.76,1.02,1.22,1.6],[.056,.044,.031,.0205,.0126,.008,.0072,.0084]); gb=lambda J:np.interp(-J,[.11,.26,.5,.69,.88,1.1,1.44,1.8],[.046,.039,.030,.0217,.0145,.0099,.008,.0077])
N=neg[(neg[:,0]>JV)]; w=N[:,0]-JV; y=N[:,1]+(1-th)*ga(N[:,0])+th*gb(N[:,0]); deg=5
A=np.vander(w,deg,increasing=True)*w[:,None]; c=np.linalg.lstsq(A,y-cV,rcond=None)[0]; c=np.r_[cV,np.round(c,4)]
W=np.linspace(0,-JV,200); dc=Po.polyval(W,Po.polyder(c)); d=Po.polyval(w,c)-N[:,1]
print(tag,'C*',Cs,'C0',C0,'J0',J0,'JV',JV,'M',M1,MV,'c',c1,cV,'poly',list(map(float,c)),'gap %.4f..%.4f'%(d.min(),d.max()),'max dc',dc.max())
open(tag+'.par','w').write(' '.join(map(lambda q:repr(float(q)) if not isinstance(q,int) else repr(q),[s,C0,J0,M1,MV,c1,cV,len(c)]))+' '+' '.join(repr(float(x)) for x in c)+'\n')
P={'k':c}; 
def side(w_,rho):
    C=Po.polyval(w_,c);J=w_+JV;g=C/(1-2*C);r=1-g/3/s;z=-J*rho*r;X=g/(1-rho*r)
    if X>=3*s: return 1
    e=lambda x,u:u[3]-3*s*1.0001; e2=lambda x,u:u[2]-3*u[0]*1.0001; e3=lambda x,u:.44-u[0]
    for f in(e,e2,e3):f.terminal=True
    S=solve_ivp(lambda t,u:-np.array(f_(*u,k)),(0,12),[C,0,z,X],rtol=1e-9,atol=1e-12,events=[e,e2,e3]); return 1 if len(S.t_events[0]) else -1
def sep(w_):
    a,b=.05,.99999
    for _ in range(20):
        m=.5*(a+b); a,b=(a,m) if side(w_,m)>0 else (m,b)
    return .5*(a+b)
sc='@'+tag+'.par'; e=1e-7; aJV=-JV; L=[]; add=lambda *a:L.append(sc+' '+' '.join('%.10g'%x if not isinstance(x,str) else x for x in a))
lims='40 500'.split()
add(1,0,C0-1e-8,.4445,.0999,1.334,20,30,*lims); add(2,0,-e,M1+e,.0999,3*C0+1e-3,10,24,*lims); add(2,1,M1-e,MV+e,.0999,3*c1+1e-3,10,24,*lims)
j=lambda M:(1-M)/(J0*M)
add(6,1,j(MV)-1e-4,j(M1)+1e-4,0,.1001,8,4,*lims)
if j(M1)<2: add(6,0,j(M1)-1e-4,2.0001,0,.1001,4,4,*lims)
add(7,0,0,.5001,0,.5001,4,4,*lims); add(8,0,0,aJV+1e-6,0,.0501,10,2,*lims); add(1,0,C0-1e-8,.4445,0,.1001,20,4,*lims)
M7=.2/(.2+J0); Clo=C0-(C0-c1)/M1*M7-1e-4; nq=round(4+(1-th)*2)
for m in(4,5):
    for t in range(nq): add(m,0,0,.6668,0,.1001,4,2,*lims,Clo+(C0+1e-6-Clo)*t/nq-1e-8,Clo+(C0+1e-6-Clo)*(t+1)/nq+1e-8)
n=18; W=np.linspace(0,aJV,n+1); S=[sep(min(x,aJV-1e-3)) for x in W]
for a,b,p,r in zip(W[:-1],W[1:],S[:-1],S[1:]):
    m=round(max(0,(r-p)/(b-a)),3); pad=m*(b-a); add(3,0,a-1e-9,b+1e-6,-pad-1e-9,1+pad+1e-6,2,14,*lims,0,0,m,.0499)
open('jobs%s.txt'%tag,'w').write('\n'.join(L)+'\n')
