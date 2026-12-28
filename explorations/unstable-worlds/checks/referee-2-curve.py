"""Referee 2. Everything about the curve, the mode count and the special points. Needs sympy, numpy, scipy; under a minute. Commands (default: all):
  curve     the rational parametrisation of 2610.08939's Sigma=0, exactly
  count     constraint ranks, exactly, for all sizes and fluxes
  ke        the symmetric point and (4,4), exact characteristic polynomials; the 2-form Laplacian
  compare   all 15 masses and rho(u) against blind-spectrum.py at 30 points; where the 8 comes closest to the bound
  singlets  the four uniform modes against the paper's own three-scalar potential"""
import importlib.util,os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import sympy as sp, numpy as np
def load(n):
    s=importlib.util.spec_from_file_location(n.replace('-','_'),os.path.join(os.path.dirname(os.path.abspath(__file__)),n+'.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
mx=load('referee-2-matrix'); o=mx.o; R=sp.Rational; u=sp.symbols('u')
E2=(u*u-8*u+720)/(4*(u*u+512)); E3=(u-26)*(u*u-88*u+2800)/(54*(u-48)*(u*u+512))
def ev(p,v): return sum((c if isinstance(v[0],float) else R(c.numerator,c.denominator))*sp.prod([x**e for x,e in zip(v,k)]) if not isinstance(v[0],float) else float(c)*np.prod([x**float(e) if x or e else 1. for x,e in zip(v,k)]) for k,c in p.items())
def sizes(U): return [float(x) for x in np.sort(np.roots([1,-1,float(E2.subs(u,U)),-float(E3.subs(u,U))]).real)]
def fluxes(a):
    v=list(a)+[1.,1.]; q=[ev(x,v) for x in (mx.Q1,mx.Q2,mx.Q3)]; f1=max(q[0],0)**.5; return f1,(q[2]/f1 if f1>1e-6 else max(q[1],0)**.5)
def curve():
    e2,e3,t,x=sp.symbols('e2 e3 t x')
    a=sp.symbols('A1:4'); e=[sum(a),a[0]*a[1]+a[0]*a[2]+a[1]*a[2],a[0]*a[1]*a[2]]
    toS=lambda p:sum(R(c.numerator,c.denominator)*sp.prod([y**n for y,n in zip(a,k)]) for k,c in p.items())
    Sig=-(e[0]**2-4*e[1])*(5*e[0]**3-22*e[0]*e[1])**2/9-R(4,9)*e[0]*(19*e[0]**2-80*e[1])*(5*e[0]**2-22*e[1])*e[2]+12*(-15*e[0]**2+64*e[1])*e[2]**2
    r=sp.factor(sp.together(toS(mx.SIG))/Sig); print('f1^2 f2^2=(f1 f2)^2 is Sigma=0: ratio',r)
    S=-(1-4*e2)*(5-22*e2)**2/9-R(4,9)*(19-80*e2)*(5-22*e2)*e3+12*(-15+64*e2)*e3**2
    print('e3=t(5-22 e2) turns Sigma into (5-22 e2)^2 times',sp.factor(sp.cancel(S.subs(e3,t*(5-22*e2))/(5-22*e2)**2)))
    print('t(u) =',sp.factor(E3/(5-22*E2)),'| Sigma(e2(u),e3(u)) =',sp.simplify(S.subs({e2:E2,e3:E3})),'| 5-22 e2 =',sp.factor(5-22*E2))
    print('discriminant of the cubic for A:',sp.factor(sp.discriminant(x**3-x**2+E2*x-E3,x)))
    print('sum of f_a^2/A_a^2 =',sp.factor(2*(8*E2-1)/E3)); W=[sp.symbols('W%d'%i) for i in range(3)]
    # product of the three W_a=f_a^2/A_a^2 : symmetric in A, so a function of u
    q1,q2,q3=[toS(p) for p in (mx.Q1,mx.Q2,mx.Q3)]; w=[q1/a[0]**2,q2/a[1]**2,(q1+q2+2*q3)/a[2]**2]
    from sympy.polys.polyfuncs import symmetrize
    pr=sp.expand(sp.cancel(w[0]*w[1]*w[2]*(a[0]*a[1]*a[2])**3)); sy=symmetrize(pr,a,formal=True); print('  symmetric remainder',sy[1]); s=[z for z,_ in sy[2]]
    print('product f1^2 f2^2 f3^2/(A1 A2 A3)^2 =',sp.factor(sy[0].subs({s[0]:1,s[1]:E2,s[2]:E3})/E3**3))
    print('ends: 36-4 sqrt31 =',float(36-4*sp.sqrt(31)),' 36+4 sqrt31 =',float(36+4*sp.sqrt(31)))
    for nm,U in (('u=8',8),('u=36-4 sqrt31',36-4*sp.sqrt(31)),('u=36+4 sqrt31',36+4*sp.sqrt(31)),('u=infinity',sp.oo)):
        y=sp.solve(x**3-x**2+(sp.limit(E2,u,U) if U==sp.oo else sp.radsimp(E2.subs(u,U)))*x-(sp.limit(E3,u,U) if U==sp.oo else sp.radsimp(E3.subs(u,U))),x) if U in (8,sp.oo) else sorted(np.roots([1,-1,float(E2.subs(u,U)),-float(E3.subs(u,U))]).real)
        print('  ',nm,'A =',[sp.nsimplify(z) if U in(8,sp.oo) else round(z,6) for z in y])
    # the paper prints -2584 for the first coefficient; that polynomial has no root near 6. With +2584 (from the resultant of its two conditions) it gives p1,p2
    P=sp.Poly(2584*(1+x**8)-19752*x*(1+x**6)+8689*x**2*(1+x**4)-459612*x**3*(1+x**2)+3496182*x**4,x)
    for r in P.nroots(n=20):
        if abs(sp.im(r))<1e-12 and 6<sp.re(r)<7:
            s1=r/sp.sqrt(1-6*r+r*r); A=[1/s1,1/r,1]; T=sum(A); A=[y/T for y in A]; ee2=A[0]*A[1]+A[0]*A[2]+A[1]*A[2]; ee3=A[0]*A[1]*A[2]; tt=ee3/(5-22*ee2); U=(26+1296*tt)/(1+27*tt)
            print('   paper\'s dark bubble point s=(%.5f,%.5f): u=%.6f, e2 and e3 off by %.0e %.0e'%(s1,r,U,abs(E2.subs(u,U)-ee2),abs(E3.subs(u,U)-ee3)))
def rank(M,v): return sp.Matrix([[ev(x,v) for x in r] for r in M]).rank()
def count():
    for e in (1,-1):
        S=mx.sector(e); nt=S['nt']; v=[R(2),R(3),R(7),R(5),R(-11)]; h=[r[:nt] for r in S['C1']]; c=[r[nt:] for r in S['C2']]
        print('parity',e,': raw',S['n'],'rank of the metric part of constraint 1',rank(h,v),', of constraint 2',rank(c,v))
        A=sp.symbols('A1:4',positive=True); H=sp.Matrix([[ev(x,list(A)+[0,0]) if x else 0 for x in r] for r in h]) if nt else None
        if e==1: print('   minor of columns',[S['names'][j] for j in (0,4,8)],'=',sp.factor(H[:,[0,4,8]].det()))
        else:
            m=[sp.factor(H[[0,1],list(j)].det()*A[0]*A[1]*A[2]) for j in ((0,1),(0,2),(1,2))]; print('   2x2 minors x A1A2A3:',m); print('   determinant',sp.simplify(H.det()))
    print('   mode count: 17-3-2=12 and 11-2-6=3')
    # Killing vectors: no harmonic form in the 8, so ranks of d are fixed by dimensions 2,6,12,16 -> closed 3-forms 8, coclosed 8
def ke():
    x=sp.symbols('x'); S,K,free,left,P,MK=mx.twelve(); nt=S['nt']
    for A in ((1,1,2),(1,1,4)):                       # s=(2,2) and (4,4): f1=f2
        v=[R(a) for a in A]; ff=ev(mx.Q1,v+[1,1]); assert ff==ev(mx.Q2,v+[1,1])==ev(mx.Q3,v+[1,1]); m4=ev(mx.onshell(o.m4),v+[1,1])
        def en(p,i,j):                                # f=sqrt(ff): keep f^odd as f and scale it away
            t=0
            for k,c in p.items(): n=k[3]+k[4]; t+=R(c.numerator,c.denominator)*sp.prod([y**e for y,e in zip(v,k)])*ff**(n//2)*(1 if n%2==0 else (ff if free[i]<nt else 1)); assert n%2==((free[i]<nt)!=(free[j]<nt))
            return 4*t/m4
        Mx=sp.Matrix(12,12,lambda i,j:en(P[i][j],i,j)); print('A =',A,'f1^2 =',ff,'| 12-sector, polynomial with roots m^2L^2:',sp.factor(Mx.charpoly(x).as_expr()))
        S1=mx.sector(1,(-1,)); fr=[0,1,2,3]; n1=S1['nt']
        def e1(p,i,j):
            t=0
            for k,c in p.items(): n=k[3]+k[4]; t+=R(c.numerator,c.denominator)*sp.prod([y**e for y,e in zip(v,k)])*ff**(n//2)*(1 if n%2==0 else (ff if i<n1 else 1))
            return 4*t/m4
        X=sp.Matrix(4,4,lambda i,j:e1(S1['M'][i][j],i,j)); print('    singlets:',sp.factor(X.charpoly(x).as_expr()))
        X=X[:3,:3]-X[:3,3:]*X[3:,:3]/X[3,3]; print('    singlets if the three-form one is held at the minimum of the potential instead (flux kept harmonic):',sp.factor(X.charpoly(x).as_expr()))
    r=sp.sqrt(33); lam=9-r; print('30-6 sqrt33 is a root of x^2-60x-288:',sp.expand((30-6*r)**2-60*(30-6*r)-288)==0,'| 2(lam+2-sqrt(16 lam+4)) at lam=9-sqrt33, using (2 sqrt33-4)^2 = 16 lam+4:',sp.expand((2*r-4)**2-16*lam-4)==0,sp.expand(2*(lam+2-(2*r-4))),float(30-6*r),'| 40-8 sqrt33 =',float(40-8*r))
    # Hodge Laplacian on the 2-forms of the 8 at A=(1,1,2), Ric=4 g=2c^2 g -> c^2=2 ; J=A1 j1+A2 j2-A3 j3
    v=[R(1),R(1),R(2),R(0),R(0)]; print('Ricci at (1,1,2):',[ev(p,v) for p in o.ricci()])
    J={}
    for a,sg in ((0,1),(1,1),(2,-1)): J=o.tadd(J,o.alt(-1,(2*a,2*a+1),o.sc(o.A[a],sg)))
    dJ=o.ext(J); print('dJ=0 at A3=A1+A2:',all(sum(ev(p,[R(1),R(1),R(2),0,0]) for p in [q])==0 for q in dJ.values()))
    for e in (1,-1):
        B=o.raw(2,0,e); n=len(B); num=lambda T:{k:w for k,p in T.items() if (w:=ev(p,v))!=0}
        def crd(T): return [num(T).get(k,0) for k,_ in B]
        L=[];cons=[]
        for _,b in B:
            y=o.div(o.ext(b)); dd=o.div(b); z=o.ext(dd) if dd else {}
            L.append([-R(p)-R(q) for p,q in zip(crd(y),crd(z))])
            # (1,1): J_a^c J_b^d w_cd = w_ab ; in the Weyl basis J_a^b=+-i, so w_ab survives only if the signs of a and b differ
            sgn=lambda a:(1 if a%2==0 else -1)*(-1 if a>=4 else 1)
            c={('d',)+k:w for k,w in num(dd).items()}; c.update({('t',)+k:w for k,w in num(b).items() if sgn(k[1])==sgn(k[2])}); c.update({('J',)+k:w for k,w in num(o.dot(b,J,2)).items()}); cons.append(c)
        L=sp.Matrix(L).T; ks=sorted({k for c in cons for k in c},key=str); C=sp.Matrix([[c.get(k,0) for c in cons] for k in ks]); N=sp.Matrix.hstack(*C.nullspace()); m=(N.T*N).inv()*N.T*L*N; assert (L*N-N*m).is_zero_matrix
        lam_=sp.symbols('lam'); print('parity',e,': co-closed primitive (1,1)-forms',N.cols,', Laplacian/c^2 has characteristic polynomial',sp.factor((m/2).charpoly(lam_).as_expr()))
    print('  lowest eigenvalue 9-sqrt33 =',float(9-r))
def masses(a,fns=range(8)):
    f=fluxes(a); v=list(map(float,a))+list(map(float,f)); L=4/ev(o.m4,v); out=[]
    for e in (1,-1):
        S=mx.sector(e,fns); num=lambda M:np.array([[ev(p,v) if p else 0. for p in r] for r in M],float)
        C=[num(M) for M in (S['C1'],S['C2']) if M]; M=num(S['M']); 
        if C and fns!=(-1,): _,s,vh=np.linalg.svd(np.vstack(C)); k=vh[(s>1e-9*s[0]).sum():].T
        else: k=np.eye(S['n'])
        if fns==(-1,) and e==-1: continue
        w=np.linalg.lstsq(k,M@k,rcond=None)[0]; assert abs(k@w-M@k).max()<1e-8*abs(M).max(); w=np.linalg.eigvals(w); assert abs(w.imag).max()<1e-5; out.append(np.sort(w.real)*L)
        if fns!=(-1,):                               # the kinetic form is definite on each sector
            N=num(mx.norm(S)); q=np.linalg.eigvalsh(k.T@N@k); assert q[0]*q[-1]>0
    return out
def compare():
    b=load('blind-spectrum'); r1=load('referee-1-flag8'); worst=0; wr=0; hi=-99
    rho=lambda U:float(sum(R(c)*R(U)**k for k,c in enumerate(r1.NUM['4'][0][::-1]))/((R(U)-48)**7*(R(U)**2-16*R(U)+928)**12))
    pts=[R(8),R(801,100)]+[8+R(573*k,1500) for k in range(1,15)]+[R(5828,100),R(59),R(60),R(62),R(65),R(70),R(76),R(85),R(100),R(130),R(200),R(400),R(1000),R(10**5)]
    for U in pts:
        a=sizes(U); m12,m3=masses(a); c=b.flag(a); F,_=b.flux(a); mb=np.sort(b.scalar_spectrum(c,F,b.rep(1,1))['m2']); mine=np.sort(np.concatenate([m12,m3])); assert len(mb)==15
        d=abs(mine-mb).max(); p=np.prod(1+m12/4); e=abs(p/rho(U)-1); worst=max(worst,d); wr=max(wr,e); hi=max(hi,m12[0]); print('u=%10.3f s=(%.4f,%.4f) lowest %.5f modes below -4: %d (12) %d (3) | off blind by %.0e | product/formula-1 %.0e'%(U,a[2]/a[0],a[2]/a[1],m12[0],(m12<-4).sum(),(m3<-4).sum(),d,e),flush=True)
    print(len(pts),'points, largest mass difference %.1e, largest relative error in rho %.1e, highest lowest-mode %.5f'%(worst,wr,hi))
    from scipy.optimize import minimize_scalar
    z=minimize_scalar(lambda U:-masses(sizes(U))[0][0],bounds=(8,13.7),method='bounded'); a=sizes(z.x); print('closest approach: m^2L^2=%.6f at u=%.5f, s=(%.4f,%.4f)'%(-z.fun,z.x,a[2]/a[0],a[2]/a[1]),'| ordered into s2>=s1>=1 that is s=(%.4f,%.4f)'%(a[2]/a[1],a[2]/a[0]))
def singlets():
    """the paper's V(R,s1,s2) at fixed n1,n2 and its own field-space metric g, L_5 = R - (1/2) g dphi dphi - V, so V0=-12/L^2"""
    def paper(a):
        f=fluxes(a); y0=np.log([a[2]/a[0],a[2]/a[1],a[2]**.5])
        def al(y): s1,s2,Rr=np.exp(y); return Rr*Rr/s1,Rr*Rr/s2,Rr*Rr
        def mat(p): x,y,z=p; return np.array([[y*z/x+x*y/z,x*y/z],[x*y/z,x*z/y+x*y/z]])
        n=mat(al(y0))@np.array(f)
        def V(y):
            p=al(y); h=np.linalg.solve(mat(p),n); W=(h[0]/p[0])**2+(h[1]/p[1])**2+((h[0]+h[1])/p[2])**2
            R6=2*sum(ev(q,[float(t) for t in p]+[1.,1.]) for q in o.ricci()); s1,s2,Rr=np.exp(y); return (-R6+W/2)*Rr**-4*(s1*s2)**(2/3)
        h=2e-3; I=np.eye(3)*h; H=np.zeros((3,3)); G=[(8*(V(y0+e)-V(y0-e))-V(y0+2*e)+V(y0-2*e))/(12*h) for e in I]
        for i in range(3):
            for j in range(3):
                d=lambda q:(V(y0+q*I[i]+q*I[j])-V(y0+q*I[i]-q*I[j])-V(y0-q*I[i]+q*I[j])+V(y0-q*I[i]-q*I[j]))/(4*q*q*h*h); H[i,j]=(4*d(1)-d(2))/3
        g=np.array([[5,2,-18],[2,5,-18],[-18,-18,108]])/3; return np.sort(np.linalg.eigvals(np.linalg.solve(g,H)).real)*(-12/V(y0)),max(map(abs,G))/abs(V(y0))
    L=[('(2,2)',(.5,.5,1)),('(4,4)',(.25,.25,1))]
    for nm,s in (('p1',(2.87736,6.65331)),('p2',(3.55091,6.34568))): L.append((nm,(1/s[0],1/s[1],1.)))
    for U in (8.0001,10,13.5,58.3,60,62,65,70,80,150): a=sizes(U); L.append(('u=%g'%U,(a[1],a[0],a[2])))
    for nm,a in L:
        a=tuple(x/sum(a) for x in a)
        if nm in('p1','p2'):                           # polish onto the curve
            e2=a[0]*a[1]+a[0]*a[2]+a[1]*a[2]; t=a[0]*a[1]*a[2]/(5-22*e2); z=sizes((26+1296*t)/(1+27*t)); a=(z[1],z[0],z[2])
        p,gr=paper(a); m=masses([float(x) for x in a],(-1,))[0]; print('%-8s s=(%.3f,%.3f) paper\'s three:'%(nm,a[2]/a[0],a[2]/a[1]),p.round(4),'(gradient %.0e) | true four:'%gr,m.round(4),'| below -4: paper %d, true %d'%((p<-4-1e-3).sum(),(m<-4-1e-3).sum()))
    from scipy.optimize import brentq
    def low(U,paper_):
        a=sizes(U); a=(a[1],a[0],a[2]); return (paper(a)[0] if paper_ else masses(a,(-1,))[0])[0]
    for nm,p in (('true',0),('paper',1)): print(nm,'lowest uniform mode crosses -4 on the boomerang at u =',[round(brentq(lambda U:low(U,p)+4,*b,xtol=1e-6),4) for b in ((62,75),(90,400))],'and 0 at',[round(brentq(lambda U:low(U,p),*b,xtol=1e-6),4) for b in ((59,65),(150,2000))])
    print('true lowest uniform mode on the triangle, u=8 to 13.728:',[round(low(U,0),4) for U in (8,8.5,9,10,11,12,13,13.728)])
if __name__=='__main__':
    for c in (sys.argv[1:] or ['curve','count','ke','compare','singlets']): print('==',c); globals()[c]()
