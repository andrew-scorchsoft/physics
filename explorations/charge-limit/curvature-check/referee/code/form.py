from my import *
def sect(g,u,q,y,xs=(.006,.009)):
    "on-axis sectional curvatures & source eigenvalues, even-extrapolated. Conv: Riem_ab^ab = k_ab ; AdS all=-1"
    res=[]
    for x in xs:
        X=0*y+x;J=at(g,u,X,y);r=eqs(X,y,J,q,full=True);gg,gi=r['g'],r['gi']
        RL=E4('ae...,ebcd...->abcd...',gg,r['R'])
        # k_ab=R_abab/(g_aa g_bb-g_ab^2); frame: use e_y direction = along axis; on axis gxy=0
        k=lambda a,b:RL[a,b,a,b]/(gg[a,a]*gg[b,b]-gg[a,b]**2)
        K=[k(0,2),k(0,1),k(0,3),k(2,1),k(2,3),k(1,3)]
        A=r['A'];F1=r['F'];out=K+[Kret(r)]
        # source pieces separately (mixed components on axis): Maxwell energy e=(E_y)^2 , scalar pieces
        Q=[Jt([J[f,kk] for kk in range(6)]) for f in range(7)]
        E2=A.c[2]**2/(-gg[0,0]*gg[2,2])
        out+=[E2]
        for pw in(2,4):
            _,F=matter(X,y,Q,pw,q)
            out+=[F.c[2]**2/gg[2,2],q*q*A.c[0]**2*F.c[0]**2/(-gg[0,0]),F.c[0]**2]
        res.append(np.array(out))
    w=np.array(xs)**2
    return (res[0]*w[1]-res[1]*w[0])/(w[1]-w[0])
def ricci(E2,gr,pot,f2,m2,n):
    """mixed source S^a_a = R^a_a+3 : Maxwell: 2(F_ac F^bc - g/4 F^2); F^2=-2E2 -> t,y: -E2 ; x,phi:+E2. scalar: n*(2 D_aPhi D^aPhi) + n m2 Phi^2; tt: D_t^2 g^tt=-pot; yy: grad^2"""
    s=n*m2*f2
    return -E2-2*n*pot+s-3, -E2+2*n*gr+s-3, E2+s-3   # Ric tt, yy, xx
def Kof(kty,ktx,kyx,kxp): return 4*(kty**2+2*ktx**2+2*kyx**2+kxp**2)
def assemble(which,k,T,Y,Xx):
    "given one sectional curv + Ricci (tt=kty+2ktx; yy=kty+2kyx; xx=ktx+kyx+kxp)"
    if which=='ty': a=k;b=(T-a)/2;c=(Y-a)/2;d=Xx-b-c
    if which=='tx': b=k;a=T-2*b;c=(Y-a)/2;d=Xx-b-c
    if which=='yx': c=k;a=Y-2*c;b=(T-a)/2;d=Xx-b-c
    if which=='xp': d=k; bc=Xx-d; a=(T+Y)/2-bc; b=(T-a)/2;c=(Y-a)/2
    return Kof(a,b,c,d)
def allK(s,m2,pw,n=2.):
    E2=s[7];gr,pot,f2=s[8:11] if pw==2 else s[11:14]
    T,Y,Xx=ricci(E2,gr,pot,f2,m2,n)
    o={w:assemble(w,s[i],T,Y,Xx) for w,i in(('ty',0),('tx',1),('yx',3),('xp',5))}
    o['true']=s[6]
    # Weyl from metric + Ricci from source
    a,b,c,d=s[0],s[1],s[3],s[5];Rs=2*(a+2*b+2*c+d);RR=(a+2*b)**2+(a+2*c)**2+2*(b+c+d)**2;C2=Kof(a,b,c,d)-2*RR+Rs**2/3
    R2=T+Y+2*Xx;o['weyl']=C2+2*(T**2+Y**2+2*Xx**2)-R2**2/3
    return o
