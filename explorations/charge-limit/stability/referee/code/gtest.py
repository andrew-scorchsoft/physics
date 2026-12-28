# pure-gauge perturbations must solve the un-gauge-fixed linear equations: U(1) theta and time diffeo f d_t, both e^{lam t}
from op import *
b=Bg(D_+'B098bp.npz');o=Op2(b,20,12,0,eps=.06);B=o.B;g,dg,dd,A,dA,ddA,r,dr,ddr=B[:9];X,Y=o.X,o.Y;M=len(X);q=b.q;m2=b.De*(b.De-3)
lam=.7
def fjets(): # f=e^{lam t}(1+.3X+X^2 Y^2+ .5 Y^2 X) up to third derivs, coordinates t,X,Y,phi at t=0
    P=np.array
    F={(0,0):1+.3*X+X**2*Y**2+.5*Y**2*X,(1,0):.3+2*X*Y**2+.5*Y**2,(0,1):2*X**2*Y+Y*X,(2,0):2*Y**2,(1,1):4*X*Y+Y,(0,2):2*X**2+X,(3,0):0*X,(2,1):4*Y,(1,2):4*X+1,(0,3):0*X}
    def D(*ix):
        nt=ix.count(0);n1=ix.count(1);n2=ix.count(2)
        return 0*X if 3 in ix else lam**nt*F[(n1,n2)]
    f1=P([D(a) for a in range(4)]);f2=P([[D(a,c) for c in range(4)] for a in range(4)]);f3=P([[[D(a,c,d) for d in range(4)] for c in range(4)] for a in range(4)])
    return D(),f1,f2,f3
f,f1,f2,f3=fjets();e=1e-30
def run(dJ,name):
    J=[x.astype(complex) for x in B]
    for k,v in dJ.items(): J[k]=J[k]+1j*e*v
    rr=EQall(J,o.ref,q,m2,(A,dA,ddA),0.);n=[np.abs(x.imag/e).max() for x in rr];print(name,'residual E,Max,kr,ki',n)
# U(1): dA=grad th, dPhi=i q th Phi (real Phi): di=q th r
z=[f*r*q, q*(f1*r+f*dr), q*(f2*r+es('am,bm->abm',f1,dr)+es('bm,am->abm',f1,dr)+f*ddr)]
run({3:f1,4:f2,5:f3,9:z[0],10:z[1],11:z[2]},'U(1)');run({3:f1,4:f2,5:f3},' (without scalar, for scale)')
G,dG_,ddG=g[0,0],dg[0,0],dd[0,0];h=np.zeros((4,4,M));dh=np.zeros((4,4,4,M));ddh=np.zeros((4,4,4,4,M))
def pr(u,u1,u2,v,v1,v2): return u*v,u1*v+u*v1,u2*v+u*v2+es('am,bm->abm',u1,v1)+es('bm,am->abm',u1,v1)
for a in range(4):
    p=pr(G,dG_,ddG,f1[a],f2[a],f3[a])
    for (i,j) in ((0,a),(a,0)): h[i,j]+=p[0];dh[i,j]+=p[1];ddh[i,j]+=p[2]
a_=np.zeros((4,M));da=np.zeros((4,4,M));dda=np.zeros((4,4,4,M))
for a in range(4): a_[a],da[a],dda[a]=pr(A[0],dA[0],ddA[0],f1[a],f2[a],f3[a])
run({0:h,1:dh,2:ddh,3:a_,4:da,5:dda},'time diffeo');run({0:h,1:dh,2:ddh},' (metric only, for scale)')
