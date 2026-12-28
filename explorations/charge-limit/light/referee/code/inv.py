import sol; from sol import *
sol.L=L2=ctypes.CDLL(HERE+'/eq2.so')
def invs(g,u,q,a):
    I=g.int;X=np.zeros((10,len(I)),LD);L2.setxo(P(X));R,K,x2=g.resid(u,q,a,True);L2.setxo(None);X=X.astype(float)
    K=K[I];Rt=X[4]*-1; # R^t_t = -(uu+ab)
    Rp=-X[5];Ric2=Rt**2+Rp**2+X[6];Rs=Rt+Rp+X[7];C2=K-2*Ric2+Rs**2/3
    return dict(K=K,C2=C2,Ric2=Ric2,Rs=Rs,U4=4*X[0],W4=4*X[1],ab4=4*X[2],KG4=4*X[3],E2=X[8],f2=X[9]),g.xg[I].astype(float),g.yg[I].astype(float)
if __name__=='__main__':
    kp=np.loadtxt(BASE+'/state/kretpub.dat')
    for f in(None,0.99,0.98,0.97,0.96,0.957):
        fn='mw_a8.5' if f is None else f'C8.5_q{f}'
        u,q,a,sp=load(fn);g=mk(*sp);d,x,y=invs(g,u,q,a);print(round(q/2,4),'PUB',round(np.interp(q/2,kp[:,0],kp[:,1]),1),' '.join(f"{k}:{v[np.abs(v).argmax()]:.2f}@{x[np.abs(v).argmax()]:.2f},{y[np.abs(v).argmax()]:.3f}" for k,v in d.items()))
