from sol import *
kp=np.loadtxt(BASE+'/state/kretpub.dat')
print('  q    Kpub   Kours  ratio  x* with max_y K(x*)=Kpub  | Ric2 F2-type parts')
for f in(None,0.99501,0.99,0.985,0.98,0.975,0.97,0.965,0.962,0.96,0.9585,0.957,0.9562):
    fn='mw_a8.5' if f is None else f'C8.5_q{f}'
    u,q,a,sp=load(fn);g=mk(*sp);k=Kpeak(g,u,q,a);K=k[4];x=g.X.x.astype(float);y=g.Y.x.astype(float)
    pub=np.interp(q/2,kp[:,0],kp[:,1]); mx=K[1:-1].max(1); xs=np.interp(-np.log(pub),-np.log(mx[:28]),x[1:29])
    # y at which on-axis K equals pub either side
    ax=K[1]; i=ax.argmax(); yl=np.interp(pub,ax[2:i+1],y[2:i+1]); yr=np.interp(-pub,-ax[i:-3],y[i:-3])
    print(f"{q/2:.5f} {pub:8.1f} {k[0]:8.1f} {pub/k[0]:.4f}  x*={xs:.4f}  axis y: {yl:.4f} {k[1]:.4f} {yr:.4f}  (pub-24)/(K-24) {(pub-24)/(k[0]-24):.4f} sqrt ratio {np.sqrt(pub/k[0]):.4f}")
