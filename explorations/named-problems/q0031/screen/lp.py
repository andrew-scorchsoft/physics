from box import *
def winding(b,a,ys,G):
    g=a+G@b; ph=np.unwrap(np.angle(g)); return (ph[0]-ph[-1])/np.pi-1, g   # x from inf to 0
ysfit=np.concatenate([np.linspace(.02,12,700),np.linspace(12.1,40,250)])
ystest=np.concatenate([np.geomspace(.01,.5,300),np.linspace(.5,40,8000)])
LM=int(sys.argv[1])
Gf=basis(LM,ysfit); Gt=basis(LM,ystest)
A,rhs,av=eqs(3); b=np.linalg.solve(A,rhs); print("L=3 zeros:",winding(b,av@b,ystest,Gt[:,:4])[0])
for L in range(4,LM+1):
    A,rhs,av=eqs(L); best=None
    for X in np.arange(1.5,9,.25):
        lo=ysfit<=X; hi=~lo
        # vars b (L+1), delta ; maximise delta ; a+Re G b <= -delta|...  ; Im<=0 (scaled by y^4 margin)
        col=np.sqrt((A**2).sum(0))+1
        scale=1/col
        R=(Gf[hi][:,:L+1].real+av)*scale; I=(Gf[lo][:,:L+1].imag/np.minimum(ysfit[lo],1)[:,None]**4)*scale
        Au=np.vstack([np.c_[R,np.ones(hi.sum())],np.c_[I,0.02*np.ones(lo.sum())]]); bu=np.zeros(len(Au))
        Ae=np.c_[A*scale,np.zeros(4)]
        r=linprog(np.r_[np.zeros(L+1),-1],A_ub=Au,b_ub=bu,A_eq=Ae,b_eq=rhs,bounds=[(None,None)]*(L+1)+[(None,1)],method='highs')
        if r.status==0 and r.x[-1]>1e-6 and (best is None or r.x[-1]>best[0]): best=(r.x[-1],X,r.x[:-1]*scale)
    if best:
        d,X,b=best; a=av@b; N,g=winding(b,a,ystest,Gt[:,:L+1])
        print(L,"delta",d,"X",X,"a",a,"zeros",N,"min|g|/min(y^2,1)",np.min(abs(g)/np.minimum(ystest**2,1)),"resid",abs(A@b-rhs).max(),"b",np.round(b,3).tolist())
    else: print(L,"infeasible for this sufficient test")
