import numpy as np,sys
d=np.loadtxt(sys.argv[1]);De=float(sys.argv[2])
p=np.unique(d[:,0]);A=np.unique(d[:,1])
q=np.full((len(p),len(A)),np.nan);Q=q.copy();mu=q.copy()
for r in d:
    i=np.searchsorted(p,r[0]);j=np.searchsorted(A,r[1]);q[i,j]=r[2]/De;Q[i,j]=r[3];mu[i,j]=r[5]
# min q over p at fixed Q
for Qt in [.003,.01,.02,.03,.05,.07,.1,.15,.2,.3,.5,1,2,5,20]:
    out=[]
    for i in range(len(p)):
        ok=np.isfinite(Q[i]);x=Q[i][ok];y=q[i][ok];m=mu[i][ok];a=A[ok]
        for j in range(len(x)-1):
            if (x[j]-Qt)*(x[j+1]-Qt)<0:
                t=(Qt-x[j])/(x[j+1]-x[j]);out.append((p[i],y[j]+t*(y[j+1]-y[j]),m[j]+t*(m[j+1]-m[j])))
    if out:
        k=min(range(len(out)),key=lambda k:out[k][1]);print("Q=%g  qmin/D=%.4f at p0=%.3f mu=%.4f   [n=%d]"%(Qt,out[k][1],out[k][0],out[k][2],len(out)))
