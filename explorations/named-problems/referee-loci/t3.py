# Task 3: closure, level matching and the sign of c at a symmetric locus.
from central import *
def light(M,comp): return momenta(M.m,comp,-1)
def analyse_pair(gens,G,R1,R2,f,comp,M,levels=True):
    """R1,R2 candidates; f positive ambient vector on the locus; comp spans the generic left-moving part of I (constraints p.comp=0)"""
    r=phases(R1,R2,G,gens)
    if r is None: return None
    (x0,tors,con),(fn,a,b,tgt)=r
    fr5=[np.array([float(t) for t in v])/1.0 for v in ax]+rframe(f)
    gi=full_el(gens[0].M,gens[0].a,qi,q1,fr5); gj=full_el(gens[1].M,gens[1].a,qj,q1,fr5); fermions_quat(gi,gj)
    ps=light(M,comp); p0s=momenta(M.m,I0,0) if False else None
    sec=Sector(M.m,ps) if ps else None
    if sec: Pr,chk=sec.physical(gens[0],gens[1],ps); Q=sec.span(Pr)
    z=[0*X['i']]; vec=incoset(M.m,z[0]) and Sector(M.m,z)
    rows=[]
    for co in itertools.product(*[range(d) for d,_ in tors]):
        x=x0+sum((c*t for c,(_,t) in zip(co,tors)),0*x0); assert all(t==0 for t in fn(list(x)))
        n1,n2=(math.sqrt(R['den']) for R in (R1,R2)); fl_=lambda q,n:[float(t)/n for t in q]
        e1=full_el(R1['M'],list(x[:10]),fl_(R1['l'],n1),fl_(R1['r'],n1),fr5); e2=full_el(R2['M'],list(x[10:]),fl_(R2['l'],n2),fl_(R2['r'],n2),fr5)
        D=dict(co=co); 
        if levels:
            gr=gen_group([gi,gj,e1,e2],cap=300); D['order']=len(gr)
            if len(gr)==64:
                c=Counter(); ok=True
                for y in gr[1:]:
                    n,s=level(y,gr[0]); ok&=(s=={F(0)}); c[n]+=1
                D['level']=ok; D['orders']=dict(c)
                orb=gen_group([gi,gj]); k=lambda y:y.key()
                st=[(p,q) for p in [e1*u for u in orb] for q in [e2*v for v in orb] if k(p*p)==k(q*q) and k(p*q*p)==k(q)]; D['strict']=len(st)
                # translation part of c*(-1)_orb
                if st:
                    w=st[0][0]*st[0][0]; D['c of a strict section']='M=1: %s, translation %s, l=%+.0f r=%+.0f S=%+.0f'%(bool((w.e.M==Id).all()),[str(t) for t in w.e.a if t!=0],w.l[0],w.r[0],w.S.trace().real/4)
        if sec:
            T1,T2=sec.op(Lift(R1['M'],list(x[:10]))),sec.op(Lift(R2['M'],list(x[10:])))
            for T in (T1,T2): assert np.allclose(T@Pr,Pr@T),'does not preserve physical states'
            C=T1@T2@np.linalg.inv(T1)@np.linalg.inv(T2); c_=Q.conj().T@C@Q; ev=np.linalg.eigvals(c_)
            cs=-ev      # factor -1: commutator of the unit quaternions r1,r2 on the scalar doublet
            D['physical states']=Q.shape[1]; D['c on scalars']=dict(Counter(complex(np.round(t,6)) for t in cs))
            a1=Q.conj().T@(T1@T1)@Q; a2=Q.conj().T@(T2@T2)@Q; D['R1^2,R2^2 scalar?']=(np.allclose(a1,a1[0,0]*np.eye(len(a1))),np.allclose(a2,a2[0,0]*np.eye(len(a2))))
        if vec:
            T1,T2=vec.op(Lift(R1['M'],list(x[:10]))),vec.op(Lift(R2['M'],list(x[10:]))); C=T1@T2@np.linalg.inv(T1)@np.linalg.inv(T2)
            D['T commutator at p=0']=complex(np.round(C[0,0],6)); assert np.allclose(C,C[0,0]*np.eye(2))
        rows.append(D)
    return rows,len(con),[d for d,_ in tors]
def comp_of(hs):      # part of I fixed by all h : the possible left-moving directions
    A=np.vstack([h-np.eye(3,dtype=int) for h in hs]); A=np.array([[int(t) for t in r] for r in A],dtype=object); U,S,V=smith(A); rk=sum(S[k,k]!=0 for k in range(3))
    return [sum((int(V[a,c])*I0[a] for a in range(3)),0*I0[0]) for c in range(rk,3)]
def posvec(comp):
    g=np.array([[float(x.dot(et).dot(y)) for y in comp] for x in comp]); w,U=np.linalg.eigh(g); assert w[-1]>0
    for sc in range(1,400):
        v=sum((int(round(c*sc))*x for c,x in zip(U[:,-1]/max(abs(U[:,-1])),comp)),0*comp[0])
        if nrm(v)>0: return v
IdI=np.eye(3,dtype=int).astype(object)*F(1)
if __name__=='__main__':
    l=file21; G=group(*l); gens=[Lift(Mi,l[0]),Lift(Mj,l[1])]; M=Model(*l)
    e4=np.array([F(0)]*9+[F(1)],dtype=object); h=refl(e4); C1=[c for c in cands(IdI) if c['rn']=='k' and c['sg']==(1,1,1)]; C2=[c for c in cands(h) if c['rn']=='i+j' and c['ln']=='ij' and c['sg']==(-1,-1,1)]
    comp=comp_of([h]); f=posvec(comp); print('locus e4: fixed part of I',[[str(t) for t in v] for v in comp],'f',[str(t) for t in f],'light -1 momenta',len(light(M,comp)))
    r=analyse_pair(gens,G,C1[0],C2[0],f,comp,M); print('torsion',r[2],'connected directions',r[1])
    for D in r[0]: print(D)
