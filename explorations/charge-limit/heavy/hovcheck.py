from hov import *; from pde_orig import eqs
rng=np.random.default_rng(2); z=np.array([.2,.37,.6,.8]); o=1-z*z; De=5; q=5.5
v=rng.normal(size=(6,7,4))*.3; v[0,[0,1,2,4]]+=1   # order old: f,z,s,zz,zs,ss ; new: f,y(=s),C(=z),yy,yC,CC
old,_=eqs(z,v,q,De); vn=v[[0,2,1,5,4,3]]
def J(p,dz,dzz,k): return [p,k*p,dz,k*k*p,k*dz,dzz]
z2=z**-2.;d2=-2*z**-3.;dd2=6*z**-4.; p=1/(z*z*o); d=2*z-4*z**3; pz=-d*p*p; pzz=-(2-12*z*z)*p*p+2*d*d*p**3; O=np.ones(4); Zr=0*z
P=[J(-z2,-d2,-dd2,2),J(z2,d2,dd2,0),J(p,pz,pzz,0),J(z2,d2,dd2,0),J(z2-1,d2,dd2,0),J(O,Zr,Zr,1),J(z**(De-1.),(De-1)*z**(De-2.),(De-1)*(De-2)*z**(De-3.),0)]
new,_=eqsG(P,vn,q,De); print(np.abs(new-old).max(),np.abs(old).max())
# exact extremal RN-AdS in the hole chart: Q0=(1+R^2)/N0^2, A=mu(1-rh/R); Einstein residual minus gauge part must vanish
rh=.6; mu=np.sqrt(1+3*rh**2)
for nt in (16,24):
    g=HB(nt,ygr(60),6,6.,rh,1.,ep=1.); R=g.R[:,None]; N0=np.sqrt(1+R**2)-R*g.c[None]; 
    U=g.ads(); U[:-1,:,0]=(1+R**2)/N0**2; U[:-1,:,5]=mu*(1-rh/R)/g.y[:-1,None]; U[-1,:,0]=0;U[-1,:,5]=mu
    U[-1,:,0]=1/(1-g.c)**2*1.
    J_=g.jets2(U); vv=np.moveaxis(J_[:,1:-1],3,1).reshape(6,nf,-1)
    # use the metric itself as reference => xi=0
    w=vv.copy(); w[:,5:]=0; F,d=eqsG(g.P,vv,6.,6.,None); G,dG=d['G'],d['dG']; F,d=eqsG(g.P,vv,6.,6.,(G,dG)); FF=np.abs(F.reshape(7,g.ny-2,nt)); print(nt,'residuals per eq (mid rows)',FF[:,3:-12,3:-3].max((1,2)))
