from fc import *
f=sys.argv[1]; tag=sys.argv[2]; res=float(sys.argv[3]); AS=eval(sys.argv[4])
P,u,a,q2=start(f); z=np.load(f); T=(z['T0'],0.); F=fold_on(P,u,a,q2,T,res,tag)
cur=F
for x in AS:
    n=stepa(cur,x,tag,res,sub=max(1,int(np.ceil(abs(x-cur[2])/.004)))); 
    if n is None: break
    cur=n
