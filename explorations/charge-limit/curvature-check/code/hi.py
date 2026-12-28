from chiQ import *
theory(2,1.,1.);setq(1,1);Yq=Y
kp=np.loadtxt(BASE+'/state/kp2.dat')
f1=Y**2*(2-Y**2);yg=np.sin(np.pi*np.arange(151)/300)**2
def lf(z,c):
    w=dict(z);w['n2']=z['n2']*f1**2;w['p']=z['p']*f1**2;w['dF2']=np.gradient(np.sqrt(z['f2'])*f1,Y)**2/(4*z['Q2']/(Y*(1-Y**2)*(2-Y**2))**2);return KX(w,'tz',*ricT(w,*c))
for grp in(['gq85_q%s'%s for s in('1.0','0.9925','0.985','0.98','0.975','0.97','0.965','0.961','0.958','0.956')],['gq90_q%s'%s for s in('1.0','0.9975','0.995','0.9925','0.99','0.9875','0.985','0.9825','0.98','0.978')]+['Q90'],['gq95_q%s'%s for s in('1.0','0.9975','0.995','0.9925')]+['Q95'],['gq100_q1.0','gq100_q0.9985','gq100_q0.997','h100','Q100']):
    T=[]
    for fn in grp:
        u,q,a,sp=load(fn);g=mk(*sp);d=raw(g,u,q,a);d.update(q=q/2,pub=0,g=g,u=u);z=data(2,[d])[0];k=lf(z,(4,4,-2));P=np.interp(q/2,kp[:,0],kp[:,1]) if a==8.5 else np.nan
        kf=Kpeak(g,u,q,a);T.append((q/2,kf[0],k.max()));print(fn,'a %.2f q %.4f trueK %.1f y %.3f leftover(cont) %.1f y %.3f grid150 %.1f'%(a,q/2,kf[0],kf[1],k.max(),Y[k.argmax()],np.interp(yg,Y,k).max()),'pub %.1f'%P,'xi2 %.1e'%np.abs(d['xi2']).max())
    T=np.array(T);
    for j in range(2,len(T)):print('  last-3 linear 1/K zero from q>=%.4f: true %.4f leftover %.4f'%(T[j,0],*[np.roots(np.polyfit(T[j-2:j+1,0],1/T[j-2:j+1,c],1))[0] for c in(1,2)]),end=';')
    print()
