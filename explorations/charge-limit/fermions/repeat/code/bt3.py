from bvp import *
# fold disappearance: slope of a along curve, collocation, continued by outer length-free arc: fix A0+k lnR0 combination
for x,bs in [(1.3,[24.6,25.0,25.4,25.8]),(2.0,[1.58,1.61,1.64,1.67])]:
  for b in bs:
    tr=trace(x,b,ds0=.02);a=tr[:,2];ii=np.where((a>.6)&(tr[:,3]>.005))[0];j=ii[np.argmin(np.diff(a)[ii]/np.hypot(np.diff(np.log(tr[:,0])),np.diff(tr[:,1]))[ii])]
    i=j-4;s,Y,p=start(tr[i,0],tr[i,1]/x,x,b);A=[]
    # line param u = projection on local tangent direction
    q0=np.array([np.log(tr[i,0]),tr[i,1]/x]);q1=np.array([np.log(tr[j+5,0]),tr[j+5,1]/x]);d=q1-q0
    for u in np.linspace(0,1,12):
        r=solve(x,b,lambda a,p:((p[0]-q0[0])*d[0]+(p[1]-q0[1])*d[1])/(d@d)-u,s,Y,p,1e-8)
        if not r.success:print('fail',u,r.message);break
        s,Y,p=r.x,r.y,r.p;A.append(r.a)
    D=np.diff(A)*11;print(x,b,'min slope',D.min(),'at',np.argmin(D),flush=True)
