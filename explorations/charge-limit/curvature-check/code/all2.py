from chiQ import *; import pickle,time,sys
f1=Y**2*(2-Y**2);theory(2,1.,1.);setq(1,1);u0,q0,a,sp=load('mw_a8.5');print('grid',sp);g=mk(*sp);p=Prob(g,1);kp=np.loadtxt(BASE+'/state/kp2.dat')
kp=kp[(kp[:,0]>=.9569)][::-1];u=u0;S=[];out=[];FF=dict((c,[]) for c in('leftover','true','right m2','right ansatz','v1 coefs'))
yg=np.sin(np.pi*np.arange(151)/300)**2
def lf(z,c,n):
    w=dict(z)
    if n==2: w['n2']=z['n2']*f1**2;w['p']=z['p']*f1**2;w['dF2']=np.gradient(np.sqrt(z['f2'])*f1,Y)**2/(4*z['Q2']/(Y*(1-Y**2)*(2-Y**2))**2)
    return KX(w,'tz',*ricT(w,*c))
t0=time.time()
for f,pb in kp:
    f=round(f*2000)/2000
    if S and S[-1][0]==f: continue
    gs=u0 if f==1 else (S[-1][1] if len(S)<2 else S[-1][1]+(S[-1][1]-S[-2][1])*LD((f-S[-1][0])/(S[-1][0]-S[-2][0])))
    w,_,_,ok=p.newton(gs,2*f,a,tol=1e-7,maxit=12)
    if not ok:print('fail',f);break
    S=(S+[(f,w)])[-2:];d=raw(g,w,2*f,a);d.update(q=f,pub=pb,g=g,u=w);z=data(2,[d])[0]
    k=lf(z,(4,4,-2),2);row=(f,pb,k.max(),Y[k.argmax()],z['Ka'].max(),lf(z,(4,4,1),2).max(),lf(z,(4,4,-2),1).max(),lf(z,(2,2,-1),2).max(),float(d['xi2'].max()))
    out.append((row,k));print(' '.join('%.5g'%v for v in row),'ratio %.5f'%(k.max()/pb),flush=True)
    pickle.dump((Y,out),open('../state/all2.pkl','wb'))
print(time.time()-t0)
