from fc import *
# start from a saved fold; go through a list of amplitudes at a given resolution (and box)
f,tag,res,AS=sys.argv[1],sys.argv[2],float(sys.argv[3]),eval(sys.argv[4]); nk=opts(sys.argv[5]) if len(sys.argv)>5 else {}
F0=loadf(f); cur=None
for x in AS:
    P,u,a,q2,T,q=cur or F0; L=LU(); refac(P,u,a,q2*1.002,L)
    if abs(x-a)>1e-9:
        n=max(1,int(np.ceil(abs(x-a)/(.0035*a))))
        for y in np.linspace(a,x,n+1)[1:]:
            r=arck(P,u,y,q2,T,0.,'q2',L,itmax=15); assert r[3],y; u,q2,T=r[0],r[2],r[4]
    F=fold_on(P,u,x,q2,T,res,tag,**(nk if cur is None else {}))
    if F is None: break
    cur=F
