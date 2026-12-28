# marginal family for other Delta by homotopy at fixed r, then scan r both ways. args Delta r0 rlo rhi step pmax
import sys;from marg import *
import warnings;warnings.filterwarnings('ignore')
def xBF(r,D): return np.sqrt((1+6*r*r)**2*(.25+D*(D-3)*r*r/(1+6*r*r))/(D*D*r*r*(1+3*r*r)))
def goto(S,De,d1,r0,st=.25,L=1e12):
    s=newgrid(De,r0,L=L);s.free=True;S=s.solve(S.interp(s),S.q,0.,'r',r0) if abs(np.log(r0/S.u[0][-1]))<.05 else S
    while abs(np.log(r0/S.u[0][-1]))>1e-9:
        r=S.u[0][-1]*np.exp(np.clip(np.log(r0/S.u[0][-1]),-.05,.05));s=newgrid(De,r,L=L);s.free=True;S=s.solve(S.interp(s),S.q,0.,'r',r)
    old=None;h=st;sg=np.sign(d1-De)
    while sg*(d1-De)>1e-9:
        d=De+sg*min(h,sg*(d1-De));s=newgrid(d,r0,L=L);s.free=True;u=S.interp(s);x=S.q/S.De
        if old is not None: f=(d-De)/(De-old.De);u+=f*(u-old.interp(s));x+=f*(x-old.q/old.De)
        k=s.solve(u,x*d,0.,'r',r0,maxit=14)
        if k is None or (k.u[3]<-1e-9).any():
            h/=2
            if h<1e-3: print('stuck',De,X(S));return S
            continue
        old,S,De=S,k,d;h=min(h*1.4,st)
    return S
if __name__=='__main__':
    De=float(sys.argv[1]);r0=float(sys.argv[2]);S=goto(start(8.),8.,De,r0);print(S.info(),S.De)
    up=[];dn=[];rl=(float(sys.argv[3]),float(sys.argv[4]));runm(S,1,float(sys.argv[5]),up,S.De,60,rlim=rl,L=1e14);print();runm(S,-1,float(sys.argv[5]),dn,S.De,60,rlim=rl,pmax=float(sys.argv[6]),L=1e14)
    out=dn[::-1]+up;print('max |x-xBF|',max(abs(i['x']-xBF(i['r'],S.De)) for i in out));pickle.dump(out,open('marg_%g.pkl'%S.De,'wb'))
