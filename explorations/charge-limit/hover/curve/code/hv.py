import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, scipy.linalg as sl, pickle, time, sys
import eom
NF=6
def cgl(N): return -np.cos(np.pi*np.arange(N+1)/N)
def radau(N): return -np.cos(2*np.pi*np.arange(N+1)/(2*N+1))[::-1]*-1  # includes +1, not -1
def bary(x):
    N=len(x); w=np.array([1/np.prod(4*(x[i]-np.delete(x,i))/2) for i in range(N)])
    D=np.empty((N,N))
    for i in range(N):
        for j in range(N):
            if i!=j: D[i,j]=w[j]/w[i]/(x[i]-x[j])
        D[i,i]=0; D[i,i]=-D[i].sum()
    return D,w
def interp(x,w,y):
    d=y[:,None]-x[None,:]; hit=np.abs(d)<1e-14; d[hit]=1; M=w/d; M/=M.sum(1)[:,None]
    for i in np.where(hit.any(1))[0]: M[i]=hit[i]
    return M
def quadw(x):
    n=len(x); V=np.polynomial.legendre.legvander(x,n-1).T; b=np.zeros(n); b[0]=2; return np.linalg.solve(V,b)
def gammaL(R,l=2):
    s=1+6*R*R; k=l*(l+1); return .5*(np.sqrt(5+4*k/s-4*np.sqrt(1+4*k*(1+3*R*R)/s**2))-1) if l==2 else None
# ---------- jets (value, d1,d2,d11,d12,d22)
class Jt:
    def __init__(s,a): s.a=[np.asarray(x,float) for x in a]
    def f(s,g,g1,g2):
        v,a,b,aa,ab,bb=s.a; return Jt([g,g1*a,g1*b,g2*a*a+g1*aa,g2*a*b+g1*ab,g2*b*b+g1*bb])
    def __add__(s,o):
        if isinstance(o,Jt): return Jt([x+y for x,y in zip(s.a,o.a)])
        return Jt([s.a[0]+o]+s.a[1:])
    __radd__=__add__
    def scale(s,k): return Jt([k*x for x in s.a])
    def __mul__(s,o):
        if not isinstance(o,Jt): return s.scale(o)
        v,a,b,aa,ab,bb=s.a; V,A,B,AA,AB,BB=o.a
        return Jt([v*V,a*V+v*A,b*V+v*B,aa*V+2*a*A+v*AA,ab*V+a*B+b*A+v*AB,bb*V+2*b*B+v*BB])
    __rmul__=__mul__
    def ln(s): v=s.a[0]; return s.f(np.log(v),1/v,-1/v**2)
    def inv(s): v=s.a[0]; return s.f(1/v,-1/v**2,2/v**3)
def reJ(F,F1,F2): return Jt([F.real,F1.real,-F1.imag,F2.real,-F2.imag,-F2.real])
def imJ(F,F1,F2): return Jt([F.imag,F1.imag,F1.real,F2.imag,F2.real,-F2.imag])
EL2=[1.]
class Ref:
    """reference jets in patch 'L' (s,psi) or 'Z' (r,z)"""
    def __init__(o,kind,Y1,Y2,R):
        p=np.sqrt(1+6*R*R)
        with np.errstate(all='ignore'):
            if kind=='L':
                Y=Y1+1j*Y2; e=np.exp(1j*Y2); V=np.exp(np.maximum(Y1,-700))*e; q=np.sqrt(1-V)
                # on V>1 real axis take limit from above
                bad=(np.abs(Y2)<1e-15)&(Y1>0); q=np.where(bad,-1j*np.sqrt(np.abs(np.exp(Y1)-1)),q)
                Z=1j*q; Z1=V/(2*Z); Z2=V/(2*Z)-V*V/(4*Z**3)
                es=np.exp(np.maximum(Y1,-700))
                z=imJ(Z,Z1,Z2); G=-1j*e/(1+q); r=reJ(G,e/(2*Z),e/(2*Z)-e*V/(4*Z**3))   # r e^{-s}: NB raw derivatives scaled by e^{-s}
                lr=r.ln()                       # = ln(r)-s value, derivs of ln r
                lz=z.ln(); az=reJ(np.log(Z),V/(2*Z*Z),V/(2*Z*Z)-V*V/(2*Z**4))
                rr=reJ(Z,Z1,Z2); mod=rr*rr+z*z
                U=(2*R*(1+1/EL2[0]))*(z*z)*(mod.scale(1/EL2[0])+1.).inv()
                E=Jt([es,es,0*es,es,0*es,0*es]); lu=(E+U).ln()          # ln(1+u)+s
                S=Jt([0*Y1,1+0*Y1,0*Y1,0*Y1,0*Y1,0*Y1])  # derivs of s, value 0
                l1u=lu+S.scale(-1)                       # derivs of ln(1+u); value ln(1+u)+s
                o.c=lu+lz.scale(-1)+az.scale(-1)+(-np.log(2.))
                o.sb=lr+lz.scale(-1)+l1u                 # value: ln(r/z (1+u))  (s cancels)
                o.a0=l1u.scale(-p); o.nb=o.a0+lz.scale(-1)
                o.chi=np.angle(Z1*np.exp(-np.maximum(Y1,-700))) if np.all(Y1<0) else np.angle(Z1)
                w=1/Z1*Z2 ; w=1-V/(2*Z*Z)
                o.chi1=w.imag; o.chi2=w.real; o.dz=Z1
                o.Z=Z
            else:
                Z=Y1+1j*Y2; o.Z=Z; V=1+Z*Z
                z=Jt([Y2,0*Y1,1+0*Y1,0*Y1,0*Y1,0*Y1]); r=Jt([Y1,1+0*Y1,0*Y1,0*Y1,0*Y1,0*Y1])
                L=reJ(np.log(V),2*Z/V,2/V-4*Z*Z/V**2); mod=r*r+z*z
                iV=L.f(np.exp(-L.a[0]),-np.exp(-L.a[0]),np.exp(-L.a[0]))
                u=(2*R*(1+1/EL2[0]))*(z*z)*(mod.scale(1/EL2[0])+1.).inv()*iV; l1u=(u+1.).ln()
                lz=z.ln(); o.c=l1u+lz.scale(-1); o.sb=l1u+lz.scale(-1)+r.ln(); o.a0=l1u.scale(-p); o.nb=o.a0+lz.scale(-1)
            lw=(mod+1.).ln().scale(-.5); o.lw=lw; o.w=np.exp(lw.a[0])
            o.al=o.a0+lw; o.la=lz+lw; o.Zf=np.exp(o.la.a[0]); o.e2c=np.exp(2*o.c.a[0]); o.esb=np.exp(o.sb.a[0])
            o.zz=z.a[0]
    def args(o):
        return [x for J in (o.c,o.nb,o.sb,o.al,o.la) for x in J.a[1:]]+[o.e2c,o.Zf]
class Elem:
    def __init__(e,name,kind,x,y,mapf,R,tag=None):
        e.name=name; e.kind=kind; e.x=x; e.y=y; e.nx,e.ny=len(x),len(y); e.n=e.nx*e.ny
        Dx,_=bary(x); Dy,_=bary(y); X,Y=np.meshgrid(x,y,indexing='ij')
        KX=np.kron(Dx,np.eye(e.ny)); KY=np.kron(np.eye(e.nx),Dy)
        Y1,Y2,m=mapf(X,Y)   # m: dY1/dX,dY1/dY,dY2/dX,dY2/dY
        Y1,Y2=Y1.ravel(),Y2.ravel(); m=[np.broadcast_to(q,X.shape).ravel() for q in m]
        dt=m[0]*m[3]-m[1]*m[2]
        e.D1=(m[3]/dt)[:,None]*KX-(m[2]/dt)[:,None]*KY; e.D2=-(m[1]/dt)[:,None]*KX+(m[0]/dt)[:,None]*KY
        e.Y1,e.Y2=Y1,Y2
        e.ref=Ref(kind,Y1,Y2,R)
        e.Ds=[np.eye(e.n),e.D1,e.D2,e.D1@e.D1,e.D1@e.D2,e.D2@e.D2]
        # directional s,psi derivative matrices
        if kind=='L': e.Ds_s,e.Ds_p=e.D1,e.D2
        else:
            Z=e.ref.Z
            with np.errstate(all='ignore'):
                V=1+Z*Z; zp=V/(2*Z)
            e.Ds_s=zp.real[:,None]*e.D1+zp.imag[:,None]*e.D2; e.Ds_p=-zp.imag[:,None]*e.D1+zp.real[:,None]*e.D2
    def edge(e,k):  # k in 'W','E','S','N' : x-,x+,y-,y+
        g=np.arange(e.n).reshape(e.nx,e.ny)
        return {'W':g[0],'E':g[-1],'S':g[:,0],'N':g[:,-1]}[k]
def build(R,N,M,s2=-.7,s3=.7,len1=None,psm=np.pi/2,Nt=None,kfac=1.0,s4=None,ka=1,kb=1,el2=1.,cbl=None):
    if cbl: kb=len(cbl)-1; s4=cbl[-1]
    EL2[0]=el2
    s4=s4 or max(2.7,s3+2.); 
    p=np.sqrt(1+6*R*R); kap=kfac*gammaL(R)*p
    if len1 is None: len1=max(2.5, 6/p, -np.log(min(R,1))+2.)
    s1=s2-len1; Nt=Nt or N
    gx=cgl(N); gy=cgl(M); rx=np.sort(-np.cos(2*np.pi*np.arange(Nt+1)/(2*Nt+1))*-1); rx=-np.sort(-rx)
    rx=np.sort(np.cos(2*np.pi*np.arange(Nt+1)/(2*Nt+1)))  # includes +1
    lin=lambda a,b:(lambda t:(a+(b-a)*(t+1)/2,(b-a)/2))
    pl=lin(0,psm); pu=lin(psm,np.pi); els={}
    def thr(P):
        def f(X,Y): x=(X+1)/2; q,dq=P(Y); return s1+np.log(x)/kap,q,(1/(2*x*kap),0,0,dq)
        return f
    def rec(a,b,P):
        S=lin(a,b)
        def f(X,Y): s,ds=S(X); q,dq=P(Y); return s,q,(ds,0,0,dq)
        return f
    def out(P):
        def f(X,Y):
            w=(1-X)/2; q,dq=P(Y)
            with np.errstate(all='ignore'): return np.where(w>0,s4-2*np.log(np.where(w>0,w,1)),60.),q,(np.where(w>0,1/np.where(w>0,w,1),1e200),0,0,dq)
        return f
    Q=[]
    def add(name,kind,x,f): els[name]=Elem(name,kind,x,gy,f,R)
    add('T1','L',rx,thr(pl)); add('T2','L',rx,thr(pu)); ca=[s1+(s2-s1)*i/ka for i in range(ka+1)]; cb=cbl or [s3+(s4-s3)*i/kb for i in range(kb+1)]
    for i in range(ka-1): add(f'A{i}_1','L',gx,rec(ca[i],ca[i+1],pl)); add(f'A{i}_2','L',gx,rec(ca[i],ca[i+1],pu))
    add('N1','L',gx,rec(ca[-2],s2,pl)); add('N2','L',gx,rec(ca[-2],s2,pu))
    # curved elements: x along (arc->O-M or OM->arc), y along psi-like
    zeta=lambda s,ps:(lambda V:1j*np.where((np.abs(np.asarray(ps))<1e-15)&(np.asarray(s)>0),-1j*np.sqrt(np.abs(np.exp(s)-1)),np.sqrt(1-V)))(np.exp(np.asarray(s)+1j*np.asarray(ps)))
    dzeta=lambda s,ps:np.exp(s+1j*ps)/(2*zeta(s,ps))
    Mz=zeta(0.,psm)
    def curved(sa,left):
        # left: x=-1 arc s=sa, x=+1 line O-M ; right: reversed.  y=-1: axis (left) or boundary (right); y=+1: psi=psm
        arc=lambda q:zeta(sa+0*q,q); arcd=lambda q:1j*dzeta(sa+0*q,q)
        cA=zeta(sa,0.)
        def f(X,Y):
            q,dq=pl(Y); t=(X+1)/2; v=(Y+1)/2
            if left: xa,dxa=1-t,-.5     # weight of arc
            else: xa,dxa=t,.5
            sline=sa*xa; dsl=sa*dxa
            A=arc(q); Ad=arcd(q)*dq; OM=Mz*v; OMd=Mz*.5
            low=cA*xa; lowd=cA*dxa; up=zeta(sline,psm+0*sline); upd=dzeta(sline,psm+0*sline)*dsl
            Pz=xa*A+(1-xa)*OM+(1-v)*low+v*up-(xa*(1-v)*cA+xa*v*zeta(sa,psm)+(1-xa)*v*Mz)
            PX=dxa*(A-OM)+(1-v)*lowd+v*upd-(dxa*(1-v)*cA+dxa*v*zeta(sa,psm)-dxa*v*Mz)
            PY=xa*Ad+(1-xa)*OMd+.5*(up-low)-(-.5*xa*cA+.5*xa*zeta(sa,psm)+.5*(1-xa)*Mz)
            return Pz.real,Pz.imag,(PX.real,PY.real,PX.imag,PY.imag)
        return f
    add('E1','L',gx,rec(s2,0,pu)); add('E2','L',gx,rec(0,s3,pu))
    add('Qa','Z',gx,curved(s2,True)); add('Qb','Z',gx,curved(s3,False))
    add('O1','L',gx,rec(s3,cb[1],pl)); add('O2','L',gx,rec(s3,cb[1],pu))
    for i in range(kb-1): add(f'B{i}_1','L',gx,rec(cb[i+1],cb[i+2],pl)); add(f'B{i}_2','L',gx,rec(cb[i+1],cb[i+2],pu))
    add('F1','L',gx,out(pl)); add('F2','L',gx,out(pu))
    G=Grid(); G.R=R; G.els=els; G.names=list(els); G.par=dict(R=R,N=N,M=M,s2=s2,s3=s3,len1=len1,psm=psm,Nt=Nt,kfac=kfac,s4=s4,ka=ka,kb=kb,el2=el2,cbl=cbl)
    G.kap=kap; G.s1=s1; G.p=p
    G.inter=[('T1','E','N1','W','s'),('T2','E','N2','W','s'),('N1','E','Qa','W','s'),('N2','E','E1','W','s'),('E1','E','E2','W','s'),
             ('Qa','E','Qb','W','d'),('Qb','E','O1','W','s'),('O1','E','F1','W','s'),('O2','E','F2','W','s'),('O1','N','O2','S','p'),('E2','E','O2','W','s'),
             ('T1','N','T2','S','p'),('N1','N','N2','S','p'),('Qa','N','E1','S','p'),('Qb','N','E2','S','p'),('F1','N','F2','S','p')]
    G.axis=[('T1','S'),('T2','N'),('N1','S'),('N2','N'),('E1','N'),('E2','N'),('Qa','S'),('O2','N'),('F2','N')]
    G.bdy=[('Qb','S'),('O1','S'),('F1','S')]; G.hor=[('F1','E'),('F2','E')]
    ch=lambda j:[f'T{j}']+[f'A{i}_{j}' for i in range(ka-1)]+[f'N{j}']; ot=lambda j:[f'O{j}']+[f'B{i}_{j}' for i in range(kb-1)]+[f'F{j}']
    G.inter=[l for l in G.inter if (l[0][0],l[2][0]) not in (('T','N'),('O','F'))]
    for j in '12':
        for c in (ch(j),ot(j)): G.inter+=[(c[i],'E',c[i+1],'W','s') for i in range(len(c)-1)]
    for i in range(ka-1): G.inter.append((f'A{i}_1','N',f'A{i}_2','S','p')); G.axis+=[(f'A{i}_1','S'),(f'A{i}_2','N')]
    for i in range(kb-1): G.inter.append((f'B{i}_1','N',f'B{i}_2','S','p')); G.bdy.append((f'B{i}_1','S')); G.axis.append((f'B{i}_2','N'))
    G.ca,G.cb=ca,cb; G.ch,G.ot=ch,ot
    G.dline=Mz; G.setup(); return G
class Grid:
    def setup(G):
        G.off={}; k=0
        for nm in G.names: G.off[nm]=k; k+=G.els[nm].n*NF
        G.ntot=k
        # linear boundary rows: list of (row (el,node,f)), entries [(el,f,matrixrow)] stored as dense per element dict
        G.brows=[]   # each: dict el-> array(n*NF) , rhs type
        G.own={nm:np.zeros(G.els[nm].n,int)-1 for nm in G.names}  # rows claimed per node
        claimed={nm:np.zeros(G.els[nm].n,bool) for nm in G.names}
        used={}
        def row(ent,rhs=0.): G.brows.append((ent,rhs))
        def vec(e,f,r):
            v=np.zeros((e.n,NF)); v[:,f]=r; return v.ravel()
        eye=lambda e,i:np.eye(1,e.n,i)[0]
        rowsat={nm:{} for nm in G.names}
        G.nl=[]  # nonlinear rows H=exp(2t): (el,node,comp, brow index)
        # physical boundaries
        for nm,k in G.bdy+G.hor:
            e=G.els[nm]
            for i in e.edge(k):
                if claimed[nm][i]: continue
                claimed[nm][i]=True
                for f in range(5): row({nm:vec(e,f,eye(e,i))},1. if f in(2,4) else 0.)
                row({nm:vec(e,5,eye(e,i))},('mu',nm,i) if k=='S' else 0.)
        for nm,k in getattr(G,'hole',[]):   # regular non-extremal horizon
            e=G.els[nm]
            for i in e.edge(k):
                claimed[nm][i]=True; ax=i in (e.edge(k)[0],e.edge(k)[-1]) and any(nm==a and i in e.edge(kk) for a,kk in G.axis)
                for f in (0,1,5): row({nm:vec(e,f,e.D1[i])})
                row({nm:vec(e,3,eye(e,i))}); G.nl.append((nm,i,2,len(G.brows),0)); row({nm:vec(e,2,eye(e,i))},'nl')
                if ax: G.nl.append((nm,i,4,len(G.brows))); row({nm:vec(e,4,eye(e,i))},'nl')
                else: row({nm:vec(e,4,e.D1[i])})
        for nm,k in G.axis:
            e=G.els[nm]; L=e.kind=='L'
            for i in e.edge(k):
                if claimed[nm][i]: continue
                claimed[nm][i]=True; Dn=e.D2 if L else e.D1
                par,perp=(2,4) if L else (4,2)   # component parallel to the axis ; radial one
                for f in (0,1,5,par): row({nm:vec(e,f,Dn[i])})
                row({nm:vec(e,3,eye(e,i))}); G.nl.append((nm,i,perp,len(G.brows))); row({nm:vec(e,perp,eye(e,i))},'nl')
        # interfaces
        def rot(e,i,chi):  # rows giving (n,t,H11,H12,H22,P) in (s,psi) frame from element frame, as 6x6
            M=np.eye(6)
            if e.kind=='Z':
                c,s=np.cos(chi),np.sin(chi); R=np.array([[c,-s],[s,c]])  # v=R vY
                # H_Y=R^T H R
                T=np.zeros((3,3))
                for j,Hs in enumerate(([[1,0],[0,0]],[[0,1],[1,0]],[[0,0],[0,1]])):
                    h=R.T@np.array(Hs,float)@R; T[:,j]=[h[0,0],h[0,1],h[1,1]]
                M[2:5,2:5]=T
            return M
        def drot(chi):
            c,s=np.cos(chi),np.sin(chi); R=np.array([[c,-s],[s,c]]); dR=np.array([[-s,-c],[c,-s]]); T=np.zeros((6,6))
            for j,Hs in enumerate(([[1,0],[0,0]],[[0,1],[1,0]],[[0,0],[0,1]])):
                Hs=np.array(Hs,float); h=dR.T@Hs@R+R.T@Hs@dR; T[2:5,2+j]=[h[0,0],h[0,1],h[1,1]]
            return T
        def chis(e,i):
            Z=e.ref.Z[i]; V=1+Z*Z; w=1-V/(2*Z*Z); return np.angle(V/(2*Z)),w.imag,w.real
        def trows(e,i,kind,comp_frame):   # rows (6, n*6)
            if kind=='val': DD=eye(e,i); 
            out=np.zeros((6,e.n,NF))
            if comp_frame=='raw' or e.kind=='L':
                Mx=np.eye(6); dM=np.zeros((6,6))
            else:
                ch,c1,c2=chis(e,i); Mx=rot(e,i,ch); dM=drot(ch)*({'s':c1,'p':c2}.get(kind,0.))
            if kind=='val': base=eye(e,i); dM=0*Mx
            elif kind=='s': base=e.Ds_s[i]
            elif kind=='p': base=e.Ds_p[i]
            else: d=1j*G.dline/abs(G.dline); base=d.real*e.D1[i]+d.imag*e.D2[i]
            for a in range(6):
                for b in range(6):
                    if Mx[a,b]!=0: out[a,:,b]+=Mx[a,b]*base
                    if dM[a,b]!=0: out[a,i,b]+=dM[a,b]
            return out.reshape(6,-1)
        # group nodes: union-find over interface nodes
        parent={}
        def find(q):
            while parent.setdefault(q,q)!=q: q=parent[q]
            return q
        links=[]
        for a,ka,b,kb,dr in G.inter:
            ea,eb=G.els[a],G.els[b]
            for i,j in zip(ea.edge(ka),eb.edge(kb)):
                za,zb=ea.ref.Z[i],eb.ref.Z[j]
                if not((abs(za-zb)<1e-9*max(1,abs(za))) or a[0] in 'FOB'): print('mismatch',a,b,za,zb)
                links.append(((a,i),(b,j),dr)); parent[find((a,i))]=find((b,j))
        groups={}
        for q in list(parent): groups.setdefault(find(q),[]).append(q)
        lk={}
        for l in links: lk.setdefault(find(l[0]),[]).append(l)
        for g,mem in groups.items():
            ll=lk[g]; free=[q for q in mem if not claimed[q[0]][q[1]]]
            onb=len(free)<len(mem)
            if onb and len(free)==0:
                # keep BC in one, impose continuity? all copies have the same BC; axis corner: replace one copy by continuity
                ax=[l for l in ll]
                isax=any(any(nm==q[0] and q[1] in G.els[nm].edge(k) for nm,k in G.axis+getattr(G,'hole',[])) for q in mem) and not any(any(nm==q[0] and q[1] in G.els[nm].edge(k) for nm,k in G.bdy+G.hor) for q in mem)
                if isax: G.repl=getattr(G,'repl',[])+[ll[0]]
                continue
            if onb: print('partial',mem); 
            fr='raw' if all(l[2]=='d' for l in ll) else 'sp'
            # spanning continuity
            seen={mem[0]}; nc=0
            Ls=list(ll); chain=[]
            while len(chain)<len(mem)-1:
                for l in Ls:
                    if (l[0] in seen)!=(l[1] in seen): chain.append(l); seen|={l[0],l[1]}
            for l in chain:
                (a,i),(b,j),dr=l
                A=trows(G.els[a],i,'val',fr); B=trows(G.els[b],j,'val',fr)
                for q in range(6): row({a:A[q],b:-B[q]})
            l=ll[0]; (a,i),(b,j),dr=l
            A=trows(G.els[a],i,dr,fr); B=trows(G.els[b],j,dr,fr); 
            for q in range(6): row({a:A[q],b:-B[q]})
            for (nm,i) in mem: claimed[nm][i]=True
        # axis-interface corners: replace BC rows of second copy by continuity
        rep={}
        for (a,i),(b,j),dr in getattr(G,'repl',[]):
            for idx,(ent,rhs) in enumerate(G.brows): pass
            rep[(b,j)]=((a,i),(b,j))
        if rep:
            # find rows belonging to copy (b,j): rows generated sequentially; recompute by search
            G.nl2=[]; new=[]
            # rebuild with ownership recorded
            own=[]; 
            for nm,k in G.bdy+G.hor:
                pass
            G._fix(rep,trows)
        G.claimed=claimed
        G.bidx={nm:np.where(claimed[nm])[0] for nm in G.names}; G.iidx={nm:np.where(~claimed[nm])[0] for nm in G.names}
        nb=sum(len(v) for v in G.bidx.values())*NF
        assert nb==len(G.brows),(nb,len(G.brows))
        G.rowsof={nm:np.array([q for q,(ent,rhs) in enumerate(G.brows) if nm in ent],int) for nm in G.names}
        sc=np.zeros(nb)
        for q,(ent,rhs) in enumerate(G.brows): sc[q]=sum(np.abs(v).max() for v in ent.values())
        G.BM={}
        for nm in G.names: G.BM[nm]=np.array([G.brows[q][0][nm]/sc[q] for q in G.rowsof[nm]])
        G.brows=[(None,rhs) for ent,rhs in G.brows]
        G.bsc=sc; G.nb=nb
        # flux through s=s2 arc
        w=quadw(G.els['N1'].y); G.fl=[(nm,G.els[nm].edge('E'),w*(G.els[nm].Y2.max()-G.els[nm].Y2.min())/2) for nm in ('N1','N2')]
    def _fix(G,rep,trows):
        # locate BC rows for copy (b,j): they are the axis rows with node j on axis edge; identify through order
        order=[]; seen={nm:set() for nm in G.names}
        for nm,k in G.bdy+G.hor+getattr(G,'hole',[])+G.axis:
            for i in G.els[nm].edge(k):
                if i in seen[nm]: continue
                seen[nm].add(i); order.append((nm,i))
        drop=set()
        for (b,j),(A,B) in rep.items():
            pos=order.index((b,j)); (a,i),_=A,B
            RA=trows(G.els[a],i,'val','sp'); RB=trows(G.els[b],j,'val','sp')
            for q in range(6): G.brows[6*pos+q]=({a:RA[q],b:-RB[q]},0.)
            drop.add((b,j))
        G.nl=[x for x in G.nl if (x[0],x[1]) not in drop]
    # ---- state: dict name->(n,6)
    def init(G,mu=None):
        q={}
        for nm,e in G.els.items():
            u=np.zeros((e.n,NF)); u[:,2]=u[:,4]=1; q[nm]=u
        return q
    def rhs(G,q,a,muf):
        b=np.zeros(G.nb)
        for k,(ent,rh) in enumerate(G.brows):
            if isinstance(rh,tuple): 
                e=G.els[rh[1]]; r=e.ref.Z[rh[2]].real; b[k]=a*muf(r)*np.sqrt(1+r*r)
            elif rh=='nl': b[k]=0
            else: b[k]=rh
        return b
    def flux(G,q):
        F=0
        for nm,ed,w in G.fl:
            e=G.els[nm]; a=G.jets(e,q[nm],ed); F+=np.dot(w*e.ref.esb[ed],eom.aux(*a)[1])
        return F
    def jets(G,e,u,idx=None):
        out=[]
        for f in range(NF):
            for D in e.Ds: out.append((D if idx is None else D[idx])@u[:,f])
        ra=e.ref.args(); return out+[x if idx is None else x[idx] for x in ra]
    def residual(G,q,a,muf):
        rb=-G.rhs(q,a,muf)/G.bsc
        for nm in G.names: rb[G.rowsof[nm]]+=G.BM[nm]@q[nm].ravel()
        for nm,i,f,k,*g in G.nl: rb[k]-=np.exp(2*q[nm][i,(g or [1])[0]])/G.bsc[k]
        ri={}
        for nm,e in G.els.items():
            r=np.array(eom.res(*G.jets(e,q[nm],G.iidx[nm]))); ri[nm]=r.T
        return rb,ri
    def step(G,q,a,zh,Q,fixz=False):
        """Newton step; unknowns a (flux condition) and zh (no l=1 conformal shift of the throat sphere) unless fixz"""
        muf=muz(zh); fixa=getattr(G,'fixa',False)
        rb,ri=G.residual(q,a,muf); nb=G.nb
        cols=[]; k=0; bc={}
        for nm in G.names: bc[nm]=(k,k+len(G.bidx[nm])*NF); k+=len(G.bidx[nm])*NF
        S=np.zeros((nb+2,k+2)); rs=np.zeros(nb+2); rs[:nb]=rb
        # flux row
        frow={nm:np.zeros(G.els[nm].n*NF) for nm in G.names}; rs[nb]=0 if fixa else G.flux(q)-2*Q
        if not fixa:
            for nm,ed,w in G.fl:
                e=G.els[nm]; J=eom.jflux(*G.jets(e,q[nm],ed)); M=np.zeros((e.n,NF))
                for f in range(NF):
                    for d in range(6): M[:,f]+=(w*e.ref.esb[ed]*J[6*f+d])@e.Ds[d][ed]
                frow[nm]+=M.ravel()
                one=G.rhs(q,1.,muf)-G.rhs(q,0.,muf); S[:nb,k]=-one/G.bsc
        if fixa: S[nb,k]=1
        h=1e-6; S[:nb,k+1]=-(G.rhs(q,a,muz(zh+h))-G.rhs(q,a,muz(zh-h)))/(2*h)/G.bsc
        zrow={nm:np.zeros(G.els[nm].n*NF) for nm in G.names}
        if fixz: S[nb+1,k+1]=1
        else:
            e=G.els['T1']; ed=e.edge('W'); zrow['T1'][ed[0]*NF+1]=1; zrow['T2'][G.els['T2'].edge('W')[-1]*NF+1]=-1
            rs[nb+1]=sum(zrow[nm]@q[nm].ravel() for nm in ('T1','T2'))
        back={}
        gix=lambda nm,ix:(ix[:,None]*NF+np.arange(NF)).ravel()
        maxr=0
        for nm in G.names:
            e=G.els[nm]; ii=G.iidx[nm]; J=eom.jac(*G.jets(e,q[nm],ii)); m=len(ii)
            A=np.zeros((m,NF,e.n,NF))
            for r in range(NF):
                for f in range(NF):
                    for d in range(6):
                        Jv=J[r*36+6*f+d]
                        if np.isscalar(Jv) and Jv==0: continue
                        A[:,r,:,f]+=np.broadcast_to(Jv,(m,))[:,None]*e.Ds[d][ii]
            A=A.reshape(m*NF,e.n*NF); rv=ri[nm].ravel(); sc=np.abs(A).max(1); A/=sc[:,None]; rv=rv/sc; maxr=max(maxr,np.abs(rv).max())
            gi,gb=gix(nm,ii),gix(nm,G.bidx[nm])
            lu=sl.lu_factor(A[:,gi],check_finite=False); X=sl.lu_solve(lu,np.column_stack([A[:,gb],rv]),check_finite=False)
            back[nm]=(X,gi,gb)
            rw=G.rowsof[nm]; B=G.BM[nm].copy()
            for (n2,i,f,kk,*g) in G.nl:
                if n2==nm: gg=(g or [1])[0]; B[np.searchsorted(rw,kk),i*NF+gg]-=2*np.exp(2*q[nm][i,gg])/G.bsc[kk]
            c0,c1=bc[nm]
            S[np.ix_(rw,np.arange(c0,c1))]+=B[:,gb]-B[:,gi]@X[:,:-1]; rs[rw]-=B[:,gi]@X[:,-1]
            S[nb+1,c0:c1]+=zrow[nm][gb]-zrow[nm][gi]@X[:,:-1]; rs[nb+1]-=zrow[nm][gi]@X[:,-1]
            S[nb,c0:c1]+=frow[nm][gb]-frow[nm][gi]@X[:,:-1]; rs[nb]-=frow[nm][gi]@X[:,-1]
        d=np.linalg.solve(S,-rs); dq={}
        for nm in G.names:
            X,gi,gb=back[nm]; c0,c1=bc[nm]; v=np.zeros(G.els[nm].n*NF); v[gb]=d[c0:c1]; v[gi]=-X[:,-1]-X[:,:-1]@d[c0:c1]; dq[nm]=v.reshape(-1,NF)
        return dq,d[-2],d[-1],max(maxr,np.abs(rb).max())
    def xi(G,q):
        out={}
        for nm,e in G.els.items():
            ii=G.iidx[nm]; out[nm]=np.sqrt(np.abs(eom.aux(*G.jets(e,q[nm],ii))[0])).max()
        return out
mu8=lambda r:(1+r*r)**-4.
def newton(G,q,a,zh,tol=1e-9,maxit=25,verbose=1,fixz=False,cap=.3):
    R=G.R; Q=R*np.sqrt(1+3*R*R); t=time.time()
    for it in range(maxit):
        dq,da,dz,rm=G.step(q,a,zh,Q,fixz)
        nd=max(np.abs(v).max() for v in dq.values()); m=max(nd,abs(dz)*2/zh)
        lam=min(1.,cap/m)
        q={k:q[k]+lam*dq[k] for k in q}; a+=lam*da; zh+=lam*dz
        if verbose: print(f'  it{it} |d|={nd:.2e} da={da:.2e} dz={dz:.1e} a={a:.8f} zh={zh:.6f} r={rm:.1e} lam={lam:.2f} t={time.time()-t:.0f}',flush=True)
        if not np.isfinite(nd) or nd>1e6: return q,a,zh,False
        if nd<tol: return q,a,zh,True
    return q,a,zh,False
def transfer(G0,q0,G1):
    """interpolate in (s,psi)-like computational position: evaluate old solution at new nodes"""
    q={}
    for nm,e in G1.els.items():
        eo=G0.els[nm]
        if nm[0]=='T':
            # map by x
            s=e.Y1.reshape(e.nx,e.ny)[:,0]; xo=np.exp(G0.kap*(s-G0.s1)); xi=2*xo-1
        else: xi=e.x
        Ix=interp(eo.x,bary(eo.x)[1],np.clip(xi,-1,1)); Iy=interp(eo.y,bary(eo.y)[1],e.y)
        q[nm]=np.einsum('ij,kl,jlf->ikf',Ix,Iy,q0[nm].reshape(eo.nx,eo.ny,NF)).reshape(-1,NF)
    return q
import warnings; warnings.filterwarnings('ignore')
def muz(zh): return lambda r: zh*(1+(zh*r)**2)**-4.
def A0ext(r,z,muf):
    # harmonic extension by Poisson kernel; r,z arrays; polar about the foot point
    ph=(np.arange(32)+.5)*np.pi/32; t,w=np.polynomial.legendre.leggauss(80); t=(t+1)/2; w=w/2   # rho=z*tan-like: cumulative kernel u=1-1/sqrt(1+rho^2/z^2)
    rho=np.sqrt(1/(1-t)**2-1); out=np.zeros(len(r))
    for p in ph:
        rr=np.sqrt(np.maximum(r[:,None]**2+(z[:,None]*rho)**2+2*r[:,None]*z[:,None]*rho*np.cos(p),0)); out+=(muf(rr)*w).sum(1)/32
    return out
def guess(G,a,muf):
    q=G.init(); 
    for nm,e in G.els.items():
        Z=e.ref.Z; r=np.nan_to_num(np.abs(Z.real)); z=np.abs(Z.imag)
        q[nm][:,5]=a*A0ext(r,z,muf)/np.where(e.ref.w>0,e.ref.w,1)
        if nm[0]=='F': q[nm][e.edge('E'),5]=0
    return q
def save(G,q,a,zh,fn): pickle.dump(dict(par=G.par,q=q,a=a,zh=zh),open(fn,'wb'))
def load(fn):
    d=pickle.load(open(fn,'rb')); return build(**d['par']),d['q'],d['a'],d['zh']
def transfer(G0,q0,G1):
    q={}
    def ev(eo,uo,xi,y):
        Ix=interp(eo.x,bary(eo.x)[1],np.clip(xi,-1,1)); Iy=interp(eo.y,bary(eo.y)[1],y)
        return np.einsum('ij,kl,jlf->ikf',Ix,Iy,uo.reshape(eo.nx,eo.ny,NF))
    al=lambda R:np.sqrt((1+3*R*R)/(1+6*R*R))
    for nm,e in G1.els.items():
        if nm[0] in 'TANOBF':
            j=nm[-1]; s=e.Y1.reshape(e.nx,e.ny)[:,0]; out=np.zeros((e.nx,e.ny,NF)); inner=nm[0] in 'TAN'
            c,ch=(G0.ca,G0.ch(j)) if inner else (G0.cb,G0.ot(j))
            if inner: s=s+G0.par['s2']-G1.par['s2']
            for i,l in enumerate(ch):
                lo=-np.inf if l[0]=='T' else (c[i-1] if inner else c[i]); hi=np.inf if l[0]=='F' or l[0]=='N' else (c[i] if inner else c[i+1])
                m=(s>lo)&(s<=hi)|((s==lo)&(l[0]=='O'))
                if not inner and l[0]=='O': m|=s<=lo
                if not m.any(): continue
                if l[0]=='T': xi=2*np.exp(G0.kap*(s[m]-G0.s1))-1
                elif l[0]=='F': w=np.exp(-(s[m]-c[-1])/2); w[s[m]>59]=0; xi=1-2*w
                else: xi=2*(s[m]-lo)/((c[i] if inner else c[i+1])-lo)-1
                out[m]=ev(G0.els[l],q0[l],xi,e.y)
            if inner:
                f=al(G1.R)/al(G0.R); th=1/(1+np.exp(2*(s-G0.par['s2']+2))); out[:,:,5]*=(1+(f-1)*th)[:,None]
            q[nm]=out.reshape(-1,NF)
        else: q[nm]=ev(G0.els[nm],q0[nm],e.x,e.y).reshape(-1,NF)
    return q
def evalpts(G0,q0,e):
    """evaluate a solution on an element of another grid (log elements: by s,psi ; Z elements: same shape assumed, else inverse map by Newton)"""
    Y=e.ref.Z; V=1+Y*Y
    if e.kind=='L': s,ps=e.Y1,e.Y2
    else: s,ps=np.log(np.abs(V)+1e-300),np.abs(np.angle(V))
    out=np.zeros((e.n,NF))
    psm=G0.par['psm']; s2,s3=G0.par['s2'],G0.par['s3']
    for k in range(e.n):
        j='1' if ps[k]<=psm else '2'; sk=s[k]
        if sk<=s2:
            c=G0.ca; ch=G0.ch(j); i=min(int(np.searchsorted(c,sk)),len(ch)-1); l=ch[i]
            xi=2*np.exp(G0.kap*(sk-G0.s1))-1 if i==0 else 2*(sk-c[i-1])/(c[i]-c[i-1])-1
        elif sk>s3:
            c=G0.cb; ch=G0.ot(j); i=min(int(np.searchsorted(c,sk))-1,len(ch)-1); l=ch[i]
            xi=(1-2*(np.exp(-(sk-c[-1])/2) if sk<59 else 0)) if i==len(ch)-1 else 2*(sk-c[i])/(c[i+1]-c[i])-1
        elif j=='2': l='E1' if sk<=0 else 'E2'; xi=2*(sk-s2)/(-s2)-1 if sk<=0 else 2*sk/s3-1
        else: l=None
        if l:
            yy=2*ps[k]/psm-1 if j=='1' else 2*(ps[k]-psm)/(np.pi-psm)-1
        else:
            l='Qa' if sk<=0 else 'Qb'; eo=G0.els[l]; zt=Y[k]; ang=np.angle(zt); 
            if l=='Qa' and np.abs(zt)<1e-13: l='Qa'
            # inverse map through interpolation of node coordinates; choose element by trying both
            best=None
            for l2 in ('Qa','Qb'):
                eo=G0.els[l2]; zn=eo.ref.Z; g=np.abs(zn-zt).argmin(); X0=np.array([eo.x[g//eo.ny],eo.y[g%eo.ny]]); wx,wy=bary(eo.x)[1],bary(eo.y)[1]
                Dx,Dy=bary(eo.x)[0],bary(eo.y)[0]; ZZ=zn.reshape(eo.nx,eo.ny)
                for it in range(30):
                    a=interp(eo.x,wx,X0[:1])[0]; b=interp(eo.y,wy,X0[1:])[0]; F=a@ZZ@b-zt; Fx=a@Dx@ZZ@b; Fy=a@ZZ@(b@Dy)
                    J=np.array([[Fx.real,Fy.real],[Fx.imag,Fy.imag]]); d=np.linalg.solve(J,-np.array([F.real,F.imag])); X0=np.clip(X0+d,-1.02,1.02)
                    if np.abs(d).max()<1e-12: break
                viol=max(np.abs(X0).max()-1,0)+abs(F)*10
                if best is None or viol<best[0]: best=(viol,l2,X0)
            _,l,(xi,yy)=best
        eo=G0.els[l]; a=interp(eo.x,bary(eo.x)[1],np.clip([xi],-1,1)); b=interp(eo.y,bary(eo.y)[1],np.clip([yy],-1,1))
        u=np.einsum('ij,kl,jlf->f',a,b,q0[l].reshape(eo.nx,eo.ny,NF))
        if eo.kind!=e.kind:
            z=Y[k]; ch=np.angle((1+z*z)/(2*z)); c_,s_=np.cos(ch),np.sin(ch); Rm=np.array([[c_,-s_],[s_,c_]]); H=np.array([[u[2],u[3]],[u[3],u[4]]])
            H=Rm.T@H@Rm if e.kind=='L' else Rm@H@Rm.T; u=u.copy(); u[2],u[3],u[4]=H[0,0],H[0,1],H[1,1]
        out[k]=u
    out[~np.isfinite(out)]=0
    return out
def auto(R,N):
    p=np.sqrt(1+6*R*R); l1=max(2.5,6/p,-np.log(min(R,1))+2.)
    return dict(R=R,N=N,M=N,ka=int(np.ceil(l1/2.3)),**(dict(s4=4.7,kb=2) if R<1.2 else dict(s4=7.,kb=3)))
def reref(G,q,old,R_old=None):
    """convert ratio fields defined with reference el2=old into those for G's reference (same metric)"""
    new=EL2[0]; out={}
    for nm,e in G.els.items():
        EL2[0]=old; r=Ref(e.kind,e.Y1,e.Y2,G.R if R_old is None else R_old); EL2[0]=new; n=e.ref; u=q[nm].copy(); f=lambda J:np.nan_to_num(J.a[0])
        with np.errstate(all='ignore'):
            u[:,0]+=f(r.nb)-f(n.nb); u[:,1]+=np.nan_to_num(r.sb.a[0]-n.sb.a[0]); u[:,2:5]*=np.exp(2*(np.nan_to_num(r.c.a[0]-n.c.a[0])))[:,None]; u[:,5]*=np.exp(np.nan_to_num(r.a0.a[0]-n.a0.a[0]))
        out[nm]=u
    # boundary rows: exact values
    for nm,k in G.hor+G.bdy: out[nm][G.els[nm].edge(k),:5]=[0,0,1,0,1]
    return out
