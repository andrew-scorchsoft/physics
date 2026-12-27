# static zero mode of a test charged scalar: smallest q^2 with  -D^2 phi + m^2 phi = q^2 (A_t^2/N^2) phi , phi = (z w) f, f=0 at boundary, Dirichlet deep in the throat
import cold
from cold import *
QQ=[0.]
def assemble(G,q,m2,cut=True,nu=0.):
    names=G.names; off={}; k=0
    for nm in names: off[nm]=k; k+=G.els[nm].n
    n=k; K=np.zeros((n,n)); W=np.zeros((n,n)); done=set()
    def sl_(nm): return slice(off[nm],off[nm]+G.els[nm].n)
    def setrow(r,ent):
        K[r]=0; W[r]=0
        for nm,v in ent: K[r,sl_(nm)]+=v
    for nm,e in G.els.items():
        ii=np.arange(e.n); J=G.jets(e,q[nm]); v=dict(zip([a+b for a in ('n','t','H1','H2','H3','P') for b in ('','_1','_2','_11','_12','_22')],J)); r=e.ref
        H1,H2,H3=v['H1'],v['H2'],v['H3']; det=H1*H3-H2**2; I=[[H3/det,-H2/det],[-H2/det,H1/det]]
        dH=[[[v['H1_1'],v['H1_2']],[v['H2_1'],v['H2_2']]],[[v['H2_1'],v['H2_2']],[v['H3_1'],v['H3_2']]]]
        G1=[0,0]
        for A in (0,1):
            for B in (0,1):
                for C in (0,1):
                    for E in (0,1): G1[A]=G1[A]+I[B][C]*I[A][E]*(dH[E][B][C]+dH[E][C][B]-dH[B][C][E])/2
        psi=[v['n_1']+v['t_1']+r.nb.a[1]+r.sb.a[1],v['n_2']+v['t_2']+r.nb.a[2]+r.sb.a[2]]
        b=[I[A][0]*psi[0]+I[A][1]*psi[1]-G1[A] for A in (0,1)]
        # phi = exp(la) f
        p=np.sqrt(1+6*G.R**2)
        if e.kind=='L': S=Jt([e.Y1,1+0*e.Y1]+[0*e.Y1]*4)
        else:
            with np.errstate(all='ignore'): VV=1+r.Z**2; S=reJ(np.log(VV),2*r.Z/VV,2/VV-4*r.Z**2/VV**2)
        ex=np.exp(-2*np.maximum(S.a[0],-300)); fac=S.f(p/4*np.log1p(ex),-p/2*ex/(1+ex),p*ex/(1+ex)**2).scale(1-2*nu)
        l=(r.la+fac).a; cA=[I[0][0]*l[1]+I[0][1]*l[2],I[1][0]*l[1]+I[1][1]*l[2]]
        c0=I[0][0]*(l[3]+l[1]**2)+2*I[0][1]*(l[4]+l[1]*l[2])+I[1][1]*(l[5]+l[2]**2)+b[0]*l[1]+b[1]*l[2]
        z2=r.e2c
        M=-(I[0][0][:,None]*e.Ds[3]+2*I[0][1][:,None]*e.Ds[4]+I[1][1][:,None]*e.Ds[5]+(b[0]+2*cA[0])[:,None]*e.Ds[1]+(b[1]+2*cA[1])[:,None]*e.Ds[2]+np.diag(c0-m2*z2))
        s=sl_(nm); K[s,s]=M; s0=np.clip(S.a[0],-1e4,60); Xw=np.exp(2*G.kap*s0); W[s,s]=np.diag(z2*(r.Zf*v['P']*np.exp(-v['n']))**2*Xw/(1+Xw)); pot=z2*(r.Zf*v['P']*np.exp(-v['n']))**2; K[s,s]-=np.diag(QQ[0]*pot)
    eye=lambda e,i:np.eye(1,e.n,i)[0]
    cl=set()
    for nm,kk in G.bdy+G.hor+(G.hole if cut else []):
        for i in G.els[nm].edge(kk):
            if (nm,i) not in cl: cl.add((nm,i)); setrow(off[nm]+i,[(nm,eye(G.els[nm],i))])
    for nm,kk in G.axis:
        e=G.els[nm]
        for i in e.edge(kk):
            if (nm,i) not in cl: cl.add((nm,i)); setrow(off[nm]+i,[(nm,(e.D2 if e.kind=='L' else e.D1)[i])])
    par={}
    def find(x):
        while par.setdefault(x,x)!=x: x=par[x]
        return x
    L=[]
    for a,ka,b,kb,dr in G.inter:
        for i,j in zip(G.els[a].edge(ka),G.els[b].edge(kb)): L.append(((a,i),(b,j),dr)); par[find((a,i))]=find((b,j))
    gr={}
    for l in L: gr.setdefault(find(l[0]),[]).append(l)
    for g,ll in gr.items():
        mem=[]; 
        for l in ll:
            for x in l[:2]:
                if x not in mem: mem.append(x)
        nb=[x for x in mem if x in cl]
        if nb:
            isdir=any(x[1] in G.els[x[0]].edge(k2) for x in mem for (n2,k2) in G.bdy+G.hor+(G.hole if cut else []) if n2==x[0])
            if isdir: continue
            (a,i),(b,j),dr=ll[0]; setrow(off[b]+j,[(a,eye(G.els[a],i)),(b,-eye(G.els[b],j))]); continue
        rows=[off[x[0]]+x[1] for x in mem]; seen={mem[0]}; ch=[]
        while len(ch)<len(mem)-1:
            for l in ll:
                if (l[0] in seen)!=(l[1] in seen): ch.append(l); seen|={l[0],l[1]}
        for r,l in zip(rows,ch): (a,i),(b,j),dr=l; setrow(r,[(a,eye(G.els[a],i)),(b,-eye(G.els[b],j))])
        (a,i),(b,j),dr=ll[0]; ea,eb=G.els[a],G.els[b]
        def dm(e,i):
            if dr=='s': return e.Ds_s[i]
            if dr=='p': return e.Ds_p[i]
            d=1j*G.dline/abs(G.dline); return d.real*e.D1[i]+d.imag*e.D2[i]
        setrow(rows[-1],[(a,dm(ea,i)),(b,-dm(eb,j))])
    K[~np.isfinite(K)]=0; W[~np.isfinite(W)]=0
    sc=np.abs(K).max(1); return K/sc[:,None],W/sc[:,None]
def lowest(G,q,m2,cut=True,shift=0.,it=60):
    K,W=assemble(G,q,m2,cut); lu=sl.lu_factor(K-shift*W); x=np.random.default_rng(1).random(len(K)); mu=0
    for k in range(it):
        y=sl.lu_solve(lu,W@x); m=np.dot(x,y)/np.dot(x,x); x=y/np.linalg.norm(y)
        if abs(m-mu)<1e-11*abs(m): break
        mu=m
    return shift+1/m,x
def throatgrid(Gx,L,N=None):
    """grid with long explicit throat s in [s2-L,s2] in place of the compact patch"""
    P=Gx.par; N=N or P['N']; E0=EL2[0]
    G=buildT(P['R'],P['s2']-L,N,N,s2=P['s2'],s3=P['s3'],s4=P['s4'],psm=P['psm'])
    for nm,e in G.els.items(): e.ref=Ref(e.kind,e.Y1,e.Y2,P['R'])
    return G
def qBF(R,m2):
    x=R*R; return np.sqrt((m2*x/(1+6*x)+.25)*(1+6*x)**2/(x*(1+3*x)))
