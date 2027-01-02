"""Finite-modulus check, all even spin structures, explicit graded words:
   Om_A(u)-Om_B(u;x) = d/du F(u;x),  F=<B_t (xi_avg(-u)-xi(x)) W(u)>,
   and the spin sum of Om_A; for the transverse (trace 8) and ghost-completed (trace 10) dilaton."""
import numpy as np, sys
n=np.arange(1,14)
def setT(T):
    global TT,v,eta
    TT=T;v=np.exp(-T);eta=v**(1/24)*np.prod(1-v**n)   # T=2 pi t
setT(4.2)
def P(z,s,h):                # prod (1+s v^{n-h} e^{iz})(1+s v^{n-h} e^{-iz})
    r=1.
    for k in n: q=v**(k-h); r=r*(1+2*s*q*np.cos(z)+q*q)
    return r
E=lambda z:2*np.sin(z/2)*P(z,-1,0)/np.prod((1-v**n)**2)
th1=lambda z:2*np.sin(z/2)*P(z,-1,0)*v**.125*np.prod(1-v**n)
TH={2:lambda z:2*np.cos(z/2)*P(z,1,0)*v**.125*np.prod(1-v**n),
    3:lambda z:P(z,1,.5)*np.prod(1-v**n),4:lambda z:P(z,-1,.5)*np.prod(1-v**n)}
def wp(z): # -d^2 log theta1
    r=1/(4*np.sin(z/2)**2)
    for k in range(1,30): r=r-2*0+ (2*k*v**k/(1-v**k))*(-np.cos(k*z))*1.0
    return r
PAR={'b':1,'c':1,'psi':1,'xi':1,'eta':1,'dX':0}; ORD={'b':0,'c':1,'e':2,'psi':3,'xi':4,'eta':5,'dX':6}
par=lambda f:(f[2]%2) if f[0]=='e' else PAR[f[0]]
def corr(w,nu,x0=0.37+0.9j):
    th=TH[nu]
    w=[('xi',x0)]+list(w)
    idx=sorted(range(len(w)),key=lambda i:(ORD[w[i][0]],i)); odd=[i for i in idx if par(w[i])]
    sg=(-1)**sum(odd[a]>odd[b] for a in range(len(odd)) for b in range(a+1,len(odd)))
    g=lambda t:[w[i] for i in idx if w[i][0]==t]
    b,c,e,p,x,y,X=[g(t) for t in('b','c','e','psi','xi','eta','dX')]
    if len(b)!=len(c) or len(b)==0 or len(x)!=len(y)+1 or sum(f[2] for f in e)!=0 or len(p)%2 or len(X)%2: return 0.
    r=sg*th1(sum(f[1] for f in b)-sum(f[1] for f in c))
    for L in(b,c,x,y):
        for i in range(len(L)):
            for j in range(i+1,len(L)): r=r*E(L[i][1]-L[j][1])
    for i in b:
        for j in c: r=r/E(i[1]-j[1])
    S=sum(f[1] for f in x)-sum(f[1] for f in y)+sum(f[2]*f[1] for f in e)
    for f in y: r=r*th(S-f[1])
    for f in x: r=r/th(S-f[1])
    for i in x:
        for j in y: r=r/E(i[1]-j[1])
    for i in range(len(e)):
        for j in range(i+1,len(e)): r=r*E(e[i][1]-e[j][1])**(-e[i][2]*e[j][2])
    def pf(L,f,s):
        if not L: return 1
        return sum((s**(k-1))*f(L[0][1]-L[k][1])*pf(L[1:k]+L[k+1:],f,s) for k in range(1,len(L)))
    r=r*pf(p,lambda z:th(z)/(E(z)*th(0.)),-1)*pf(X,wp,1)
    return r*th(0.)**5/eta**15    # <B_t c> gives theta_nu(0)^4/eta^12
ND=7
def circ(r,ax,m):
    t=np.exp(2j*np.pi*(np.arange(m)+.5)/m)*r; sh=[1]*ND; sh[ax]=m; return t.reshape(sh)
# axes 0 avg x(+u);1 deriv;2 avg x(-u);3 deriv;4 deriv spectator;5 xi_avg;6 B_t
zx,s1,zy,s3,s4=circ(.16,0,16),circ(.03,1,6),circ(.16,2,16),circ(.03,3,6),circ(.03,4,6); z5=circ(.11,5,10)
yS=3.0j+np.linspace(0,2*np.pi,28,endpoint=False).reshape([1]*6+[28])
def Xw(x,s): return [(1,[('c',x),('xi',x+s)],1,0),(1,[('e',x,1),('psi',x),('dX',x)],0,1),(1,[('b',x+s),('e',x+s,2),('eta',x+2*s)],1,0)]
def Aw(z): return [('c',z),('e',z,-1),('psi',z)]
def XAw(z): return [(-1,[('c',z),('dX',z)]),(-1,[('eta',z),('e',z,1),('psi',z)])]
def Dw(z): return [('c',z),('eta',z)]
def Bw(z,s): return [('c',z),('e',z,-2),('xi',z+s)]
wt=lambda z,a:(1+2*a*z)/(1+a*z)
def mean(f,ders):
    for s,ax in ders: f=np.mean(f*np.ones_like(s)/s,axis=ax,keepdims=True)
    return complex(np.mean(f))
def Bu(pre,W):   # W: list of (sign_site, field): returns list of words with one c removed; pre: fields left of B_u
    out=[]
    for i,(s,f) in enumerate(W):
        if f[0]=='c': out.append((s*(-1)**sum(par(g[1]) for g in W[:i]),[g[1] for j,g in enumerate(W) if j!=i]))
    return out
tag=lambda s,w:[(s,f) for f in w]
def terms_W(u,rep,a):
    """W(u)=X_avg(u)V : list (coef, tagged word, ders, weight, hasG, tracefactor)"""
    L=[]
    tr=8 if rep==1 else 10
    for c,w in XAw(u): L.append((-c*tr,tag(1,w),tag(-1,Aw(-u)),[],1.,0,'A'))
    if rep==2:
        L.append((-1,[],tag(-1,Dw(-u)),[],1.,0,'D'))
        for c,w,d,G in Xw(u+zx,s1): L.append((c,tag(1,w)+tag(1,Dw(u)),tag(-1,Bw(-u,s4)),[(s4,4)]+([(s1,1)] if d else []),wt(zx,a),G,'B'))
    return L
BT=('b',yS)
def F(u,x,rep,nu,a=0.):
    r=0
    for c,w1,w2,d,wg,G,_ in terms_W(u,rep,a):
        W=[f for _,f in w1+w2]
        r+=c*mean(corr([BT,('xi',-u+z5)]+W,nu)*wt(z5,-a)*wg,d)-c*mean(corr([BT,('xi',x)]+W,nu)*wg,d)
    return r
def Fu(u,x,rep,nu,a=0.):   # <B_u (xi_avg(-u)-xi(x)) W> ; B_u passes odd Delta xi
    r=0
    for c,w1,w2,d,wg,G,_ in terms_W(u,rep,a):
        for sg,W in Bu(None,w1+w2):
            r+=-sg*c*(mean(corr([('xi',-u+z5)]+W,nu)*wt(z5,-a)*wg,d)-mean(corr([('xi',x)]+W,nu)*wg,d))
    return r
def OmB(u,x,rep,nu,a=0.):   # X(x) W(u); X even
    r=0
    for c,w1,w2,d,wg,G,k in terms_W(u,rep,a):
        for cx,wx,dx,Gx in Xw(x,s3):
            tr=10 if (G and Gx) else 1
            if k!='A' and G!=Gx: continue
            for sg,W in Bu(None,w1+w2):
                # order: B_t B_u X(x) ... : B_u passes X (even) without acting
                r+=c*cx*tr*sg*mean(corr([BT]+wx+W,nu)*wg,d+([(s3,3)] if dx else []))
    return r
def OmA(u,rep,nu,a=0.):
    r=0
    tr=8 if rep==1 else 10
    L=[]
    for c,w in XAw(u):
        for c2,w2 in XAw(-u): L.append((-c*c2*tr,tag(1,w)+tag(-1,w2),[],1.))
    if rep==2:
        for c,w,d,G in Xw(-u+zy,s3):
            if not G: L.append((-c,tag(-1,w)+tag(-1,Dw(-u)),[(s3,3)] if d else [],wt(zy,-a)))
        # - ( - XD X'B' ) with X'B'=1
        for c,w,d,G in Xw(u+zx,s1):
            if not G: L.append((c,tag(1,w)+tag(1,Dw(u)),[(s1,1)] if d else [],wt(zx,a)))
    for c,w,d,wg in L:
        for sg,W in Bu(None,w): r+=c*sg*mean(corr([BT]+W,nu)*wg,d)
    return r
if __name__=='__main__':
    u=.8;x=.5+1.6j;h=2e-3
    for rep in(1,2):
        tot=0
        for nu in(2,3,4):
            dF=(F(u+h,x,rep,nu)-F(u-h,x,rep,nu))/(2*h)
            setT(4.2+h);p=Fu(u,x,rep,nu);setT(4.2-h);p=(p-Fu(u,x,rep,nu))/(2*h);setT(4.2)
            A=OmA(u,rep,nu);B=OmB(u,x,rep,nu)
            tot+=(-1)**nu*A
            print('rep',rep,'nu',nu,'Om_A-Om_B=',np.round(A-B,5),' d_u F_t - d_T F_u=',np.round(dF-p,5),' F_u=',np.round(Fu(u,x,rep,nu),6),' Om_A=',np.round(A,6))
        print('   spin sum of Om_A =',np.round(tot,8))
    print('--- long neck: F_t/(16 cot u), F_u/16 ; nu=2, T=24, x at mid-neck, Om_B')
    setT(24.); 
    for M in [None]:
        pass
    nat=lambda u:-np.cos(u)/np.sin(u)/2
    globals()['yS']=18.j+np.linspace(0,2*np.pi,28,endpoint=False).reshape([1]*6+[28]); globals()['BT']=('b',yS)
    for rep,a,nm in((1,lambda u:0.,'transverse'),(2,lambda u:0.,'completed, flat average'),(2,nat,'completed, SL2 average')):
        for u in(.45,.9,1.4,2.2):
            X=12.j+np.linspace(0,2*np.pi,8,endpoint=False)
            f=np.mean([F(u,x,rep,2,a(u)) for x in X])/16;g=np.mean([Fu(u,x,rep,2,a(u)) for x in X])/16;c=np.cos(u)/np.sin(u)
            o=np.mean([OmB(u,x,rep,2,a(u)) for x in X])/16; oa=OmA(u,rep,2,a(u))/16
            print(nm,'u=%.2f'%u,'F_t/cot=',np.round(f/c,7),' F_u=',np.round(g,7),' F_u/cot^2=',np.round(g/c**2,6),' Om_B=',np.round(o,7),'Om_A sin^2=',np.round(oa*np.sin(u)**2,6))
