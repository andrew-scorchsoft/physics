# follow the throat end-point (s0,w,r*) in q. usage: q0 s0 w rs qend dq T
from ends3 import *
q,s0,w,rs,qe,dq,T=map(float,sys.argv[1:8])
v=np.array([np.log(s0),np.log(w),rs]); r=newton(q,v,T); print('start',r); H=[(q,r[0])]; tr=lambda v,q:np.array([v[0],v[1],np.log(v[2]-guess_min(q)/1.002)])
inv=lambda u,q:np.array([u[0],u[1],np.exp(u[2])+guess_min(q)/1.002]); n=0
report(q,r[0],T,r[1]); sg=np.sign(qe-q); dmax=dq
while (qe-q)*sg>1e-9 and dq>1e-6 and n<400:
    n+=1; qn=q+sg*min(dq,abs(qe-q))
    if len(H)>1:
        (qa,va),(qb,vb)=H[-2:]; u=tr(vb,qb)+(tr(vb,qb)-tr(va,qa))*(qn-qb)/(qb-qa); 
    else: u=tr(H[-1][1],q)
    r=None
    if np.all(np.isfinite(u)): r=newton(qn,inv(u,qn),T)
    ok=r is not None and r[1]<1e-7
    if ok:
        c=res(r[0],qn,T,1); ok=np.max(np.abs(c[3:]))<.03
    if not ok: dq/=2; continue
    q=qn;H.append((q,r[0]));report(q,r[0],T,r[1]); dq=min(dmax,dq*1.4)
print('stop q',q,'dq',dq)
