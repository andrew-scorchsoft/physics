import sys
from graze import *
s=sys.argv[1]; S,jm,c,ex=mk(s); J=[];T=[];Dt=[]
for j in np.linspace(.004,min(jm,1.3),44):
    C=c(j);g=C/(1-2*C);tm=min(1-g/(3*S),3*C/j)
    # exit time increases as theta decreases from tm; bracket the steepest rise
    a,b=tm-1e-7,tm*0.80; ta,tb=ex(j,a,.01)[1],0
    th=np.linspace(tm-1e-7,tm*.78,24); t=np.array([ex(j,q,.01)[1] for q in th]); i=int(np.argmax(np.diff(t))); 
    lo,hi=th[i],th[i+1]; tmid=.5*(t[i]+t[i+1]); jump=0
    for _ in range(11):
        m=.5*(lo+hi); 
        if ex(j,m,.01)[1]<tmid: lo=m
        else: hi=m
    e=5e-4;jump=(ex(j,hi-e,.004)[1]-ex(j,lo+e,.004)[1])/(2*e); J.append(j);T.append(.5*(lo+hi));Dt.append(jump)
J=np.array(J);T=np.array(T);Dt=np.array(Dt); ok=np.where(Dt>60)[0]
print(s,'jumps',' '.join('%.2f:%.4f:%.2f'%(a,b,d) for a,b,d in zip(J[::3],T[::3],Dt[::3])))
last=ok.max(); 
sel=slice(0,last+1); p=np.polyfit(J[sel],T[sel],5)[::-1]; r=abs(np.polyval(p[::-1],J[sel])-T[sel]).max()
jS=J[last]; w=1/128 if r<2e-3 else 1/64
print('jS',jS,'fit err',r)
open(f'par/s{s}.strip','w').write('%.4f %.10f '%(jS,w)+' '.join('%.6f'%q for q in p)+'\n'); print(open(f'par/s{s}.strip').read())
