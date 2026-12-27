# follow a branch in the amplitude a with the boundary-value solver
from bvp import *
import json,sys,time,warnings; warnings.filterwarnings('ignore')
def regrid(x,v,X):
    m=x<=X; x2,v2=x[m],v[:,m]
    if x2[-1]<X-.1:
        e=np.arange(x2[-1]+.05,X+.04,.05); d=(e-x2[-1]); l=v2[:,-1]
        ad=np.array([l[0]+l[4]*d,l[1]+l[5]*d,l[2]+l[6]*d,l[3]+l[7]*(1-np.exp(-d)),1+(l[4]-1)*np.exp(-2*d),1+(l[5]-1)*np.exp(-2*d),1+(l[6]-1)*np.exp(-2*d),l[7]*np.exp(-d)])
        x2=np.r_[x2,e]; v2=np.c_[v2,ad]
    return x2,v2
def thin(x,v,n=1500):
    if len(x)<n: return x,v
    k=np.unique(np.r_[0:60,np.linspace(60,len(x)-1,n).astype(int)]); return x[k],v[:,k]
def follow(B,h,r,amax,dl=.05,tmax=100,tol=1e-6,verb=1,sgn=1,amin=1e-3,tail=8):
    T=time.time(); x,v,p=from_shoot(r['y0'],r['b0'],B,h,max(r['xedge'],1)+tail)
    s=solve(B,h,x,v,p,'b0',r['b0'],tol); out=[]; prev=None
    if not s.success: print('start failed'); return out
    j=info(s,B,h); out.append(j); a=j['a']; st=dl
    while (a<amax and a>amin) and time.time()-T<tmax and st>1e-4:
        an=a*np.exp(sgn*st); q=s.x[(np.abs(s.y[4:7]-1).max(0)>.1)]; j['xth']=q.max(); X=max(j['xedge'],q.max())+tail
        x,v=thin(*regrid(s.x,s.y,X)); p=s.p
        s2=solve(B,h,x,v,p,'a',an,tol,nmax=12000)
        if s2.success: 
            j2=info(s2,B,h)
            if abs(np.log(j2['K0']/j['K0']))<.5: s,j,a=s2,j2,an; out.append(j); st=min(st*1.4,.3)
            else: st/=2; continue
            if verb: print('  a %.5f b0 %.6f y0 %.6f K0 %.5g Kmax %.5g xedge %.2f xfar %.2f n %d xx %.0e'%(j['a'],j['b0'],j['y0'],j['K0'],j['Kmax'],j['xedge'],s.x[(np.abs(s.y[4:7]-1).max(0)>.1)].max(),j['nodes'],j['xx']),flush=True)
        else: st/=2
    print('stop a %.5g st %.1e t %.0f'%(a,st,time.time()-T),flush=True); return out,s
if __name__=="__main__":
    h=float(sys.argv[1])
    for B in sys.argv[2].split(','):
        r=json.load(open('tr_h%g_B%s.json'%(h,B)))[-1]; print('## h %g B %s'%(h,B)); follow(float(B),h,r,float(sys.argv[3]),tmax=float(sys.argv[4]))
