from cont import *
import json
f=json.load(open('../out/fig.json'))
Xq=lambda x:0.6+(x-41.853)/(236.492-41.853)*1.4; Yq=lambda y:(y-96.52)/(248.983-96.52)*16
Xp=lambda x:0.6+(x-35.25)/(236.492-35.25)*1.4; Yp=lambda y:(y-96.52)/(248.983-96.52)*5
def figpts(qi,pi,sel):
    A=np.vstack([f['QN'][i][1] for i in qi]);B=np.vstack([f['psi0'][i][1] for i in pi]);out=[]
    for p0 in sel:
        k=np.argmin(abs(Yp(B[:,1])-p0));fr=k/len(B)*len(A);w=np.abs(Xq(A[:,0])-Xp(B[k,0]))*50+np.abs(np.arange(len(A))-fr)*.02;m=np.argmin(w);out.append((Yp(B[k,1]),Xp(B[k,0]),Yq(A[m,1])))
    return out
for e,qi,pi in((.25,(2,3),(2,3)),(.4,(4,),(4,)),(.02,(0,1),(0,1))):
    C=Cont(e,200.,1500);X=guess(.5,e,200.,1500);X=C.fixpsi(X,.5,maxit=30);cur=.5
    print('e',e)
    for p,Of,Qf in figpts(qi,pi,(.8,1.2,1.6,2.0,2.4,2.8,3.2,3.6,4.0) if e!=.4 else(.8,1.2,1.6,2.0,2.3,2.6,2.8,3.0,3.15)):
        while abs(cur-p)>1e-12:
            cur+=np.clip(p-cur,-.05,.05);X=C.fixpsi(X,cur,maxit=20)
        Y,L,_=C.P.split(X);r,w,s,pp,b,E,k=Y;rho=C.P.s*L
        lnh=np.r_[0,np.cumsum(np.diff(rho)*(k[1:]+k[:-1])/2)];lnh+=np.log(w[-1])-lnh[-1];h=np.exp(lnh);sig=h/w;N=w*w
        o=C.obs(X);a=b*h
        I=lambda g:np.trapezoid(g,rho)
        # dr = w drho ; a/(N sigma) dr = b/ w /... : a/(N sig)=b h/(w h)=b/w ; *w drho -> b
        c={'Gauss':o['QN'],'int':I(2*r*r*s*s*b),'no-sig':I(2*r*r*s*s*a/N*w),'sig^-2':I(2*r*r*s*s*a/N/sig**2*w),'noN':I(2*r*r*s*s*a/sig*w),'Omega':I(2*r*r*s*s*o['Om']/(N*sig)*w),'omega0':I(2*r*r*s*s*a[0]/(N*sig)*w),'M/al':o['M']/AL,'M/al/Om':o['M']/AL/o['Om'],'(M-aQ2..)':0}
        print(' psi0 %.3f Om fig %.4f mine %.4f  Qfig %.4f |'%(p,Of,o['Om'],Qf),' '.join(f'{q}={v:.4f}' for q,v in c.items()))
