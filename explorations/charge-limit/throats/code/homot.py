# x_max(Delta): follow the nu=0 end of the family in Delta
import pickle;from cont import *
De=8.;S=seed(De,1.02,.25,.36,.75,.95)
for v in (.15,.08,.04,0.): S=S.solve(S.u,S.q,S.nu,'nu',v)
print(S.info());out={}
def follow(S,De,end,st):
    old=None;sg=np.sign(end-De);h=st;out[De]=S
    while sg*(end-De)>1e-9:
        d=De+sg*min(h,sg*(end-De));r=S.u[0][-1]*((De-1)/(d-1));s=newgrid(d,min(r,1.));u=S.interp(s);x=S.q/S.De
        if old is not None: f=(d-De)/(De-old.De);u+=f*(u-old.interp(s));x+=f*(x-old.q/old.De)
        k=s.solve(u,x*d,0.,'nu',0.,maxit=12)
        if k is None or (k.u[3]<-1e-9).any() or abs(k.u[3][0]/S.u[3][0]-1)>.4:
            h/=2
            if h<1e-3*st: print('stuck',De);return
            continue
        old,S,De=S,k,d;h=min(h*1.3,st if d<20 else d*.1);out[round(De,9)]=S;i=S.info()
        print('De=%.5f xmax=%.10f r=%.10f phi0=%.8f u=%.8f phimax=%.5f q r=%.6f con=%.0e'%(De,i['x'],i['r'],i['phi0'],i['u'],i['phimax'],S.q*i['r'],i['con']),flush=True)
import sys
if __name__=='__main__':
    follow(S,8.,float(sys.argv[1]),float(sys.argv[2]))
    pickle.dump(out,open('nu0_%s.pkl'%sys.argv[1],'wb'))
