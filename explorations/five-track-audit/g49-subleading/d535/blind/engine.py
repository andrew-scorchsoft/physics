"""Free-field correlator engine for decorated PCO correlators.

Every closed operator O is used literally; antighost contour insertions B[v_k] are
fermionic letters in the literal operator string.  {B[v],c(z)} = v(z), {B[v],dc(z)} = v'(z).
bc block:  < b_1..b_M c_1..c_N > = det[ b_M(z_i),...,b_1(z_i), 1, z_i, z_i^2 ]
eta-xi block (small Hilbert space): det 1/(x_i-y_j)^2, with (-1)^{n(n-1)/2};
a difference of bare xi's gives the column sum_k w_k/(x_i-u_k), sum_k w_k=0.
Point = dict(z=array, v=[array per B], dv=[array per B] (only D)).
"""
import numpy as np, itertools
SM = -1.0   # sign of e^phi G(a) e^phi G(p) pair relative to 10/(a-p)^4; fixed by closure test
Q2 = {'V':1,'W':2,'Y':4,'mu':1,'D':0,'J':1,'O':2}   # exponents of e^{2phi}(a) with each field

def pt(z, v=(), dv=()):
    return dict(z=z, v=list(v), dv=list(dv))

def base_factor(ops):
    """two-body factors of external fields.  Y stands to the LEFT of the spin fields, like
    e^{2phi}(a) in X: (y-z)^-1 pairs with (a-z)^+1.  This is what makes X.Y -> +1/4 (fixtures.py);
    the opposite choice (z-y)^-1 would give -1/4."""
    g = {'V':'j','J':'j','W':'o','O':'o','Y':'y','mu':'m'}
    L = [(g[o[0]], o[1]['z']) for o in ops if o[0] in g]
    order = {'y':0,'j':1,'o':2,'m':3}
    L.sort(key=lambda t: order[t[0]])          
    e = {('j','o'):1,('y','j'):1,('y','o'):2,('j','m'):1,('o','m'):1,('y','y'):4,('y','m'):1}
    f = 1.0
    for (a,za),(b,zb) in itertools.combinations(L,2):
        f = f/(za-zb)**e[(a,b)]
    return f

def _parity(seq):
    """parity of permutation sorting seq of distinct keys"""
    s=1; seq=list(seq)
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s

def corr(ops, nB, parts=None):
    """ops: literal ordered list of ('B',k) ('xi',[(w,u),...]) ('V',pt) ... ('X',pt)."""
    Xs=[i for i,o in enumerate(ops) if o[0]=='X']
    ext=[o for o in ops if o[0] in Q2]
    charge={'V':-.5,'J':-.5,'W':-1,'O':-1,'Y':-2,'mu':-.5,'D':0}
    need=-2-sum(charge[o[0]] for o in ext)
    zj=[o[1]['z'] for o in ext if o[0] in 'VJ'][0]
    zo=[o[1]['z'] for o in ext if o[0] in 'WO'][0]
    zr=[o[1]['z'] for o in ext if o[0]=='mu'][0]
    zy=[o[1]['z'] for o in ext if o[0]=='Y']
    base=base_factor(ops)
    tot=0.0
    cache_bc={}; cache_xe={}
    def ext2(a):
        f=1.0; L=0.0
        for o in ext:
            q=Q2[o[0]]
            if q: f=f*(a-o[1]['z'])**q; L=L+q/(a-o[1]['z'])
        return f,L
    for al in itertools.product((0,1,2),repeat=len(Xs)):
        if sum(al)!=need: continue
        n1=[Xs[i] for i in range(len(Xs)) if al[i]==1]
        n2=[Xs[i] for i in range(len(Xs)) if al[i]==2]
        if len(n1) not in (0,2): continue
        alloc=dict(zip(Xs,al))
        # phi/matter factor
        Phi=base; L={}
        for i in n2:
            a=ops[i][1]['z']; f,l=ext2(a); Phi=Phi*f; L[i]=l
        for i,j in itertools.combinations(n2,2):
            a=ops[i][1]['z'];p=ops[j][1]['z']
            Phi=Phi/(a-p)**4; L[i]=L[i]-4/(a-p); L[j]=L[j]-4/(p-a)
        if n1:
            a=ops[n1[0]][1]['z'];p=ops[n1[1]][1]['z']
            A=(a-zj)*(p-zo)+(p-zj)*(a-zo); B=(a-zo)*(p-zr)+(p-zo)*(a-zr)
            C=(a-zj)*(p-zr)+(p-zj)*(a-zr)
            g=(A*B+3*C*(a-zo)*(p-zo))/(a-p)**4
            for y in zy: g=g*((a-y)*(p-y))**2
            Phi=Phi*g*SM*0.25
            for i in n2:
                b=ops[i][1]['z']
                Phi=Phi/((b-a)*(b-p))**2; L[i]=L[i]-2/(b-a)-2/(b-p)
        # enumerate the three pieces of each e^{2phi} term
        for var in itertools.product((0,1,2),repeat=len(n2)):
            vd=dict(zip(n2,var))    # 0: 2*(d eta) b ; 1: Phi' eta b ; 2: eta db
            co=1.0
            dphi=[i for i in n2 if vd[i]==1]
            for i in n2: co=co*(-0.25)*(2 if vd[i]==0 else 1)
            fac=Phi*co
            if len(dphi)==1: fac=fac*L[dphi[0]]
            elif len(dphi)==2:
                i,j=dphi; fac=fac*(L[i]*L[j]-4/(ops[i][1]['z']-ops[j][1]['z'])**2)
            # letters
            bl=[];cl=[];el=[];xl=[];seq=[]
            def add(kind,item):
                lst={'b':bl,'c':cl,'e':el,'x':xl}[kind]; rank={'b':0,'c':1,'e':2,'x':3}[kind]
                seq.append((rank,len(lst))); lst.append(item)
            for i,o in enumerate(ops):
                t=o[0]
                if t=='B': add('b',('B',o[1]))
                elif t=='xi': add('x',('diff',i))
                elif t=='D': add('c',('c',i));add('c',('dc',i));add('e',('e',i))
                elif t=='Y': add('c',('c',i));add('x',('dxi',i))
                elif t in('V','W','mu'): add('c',('c',i))
                elif t=='X':
                    if alloc[i]==0: add('c',('c',i));add('x',('dxi',i))
                    elif alloc[i]==2:
                        add('e',('de' if vd[i]==0 else 'e',i)); add('b',('db' if vd[i]==2 else 'b',i))
            assert len(cl)-len(bl)==3, (al,cl,bl)
            assert len(el)==len(xl)
            n=len(el)
            sg=_parity(seq)*(-1)**(n*(n-1)//2)
            kb=(tuple(bl),tuple(cl)); kx=(tuple(el),tuple(xl))
            if kb not in cache_bc: cache_bc[kb]=_bc(ops,bl,cl)
            if kx not in cache_xe: cache_xe[kx]=_xe(ops,el,xl)
            tot=tot+fac*sg*cache_bc[kb]*cache_xe[kx]
    return tot

def _det(rows):
    flat=[np.asarray(x,dtype=complex) for r in rows for x in r]
    sh=np.broadcast_shapes(*[f.shape for f in flat]); n=len(rows)
    M=np.empty(sh+(n,n),dtype=complex)
    k=0
    for i in range(n):
        for j in range(n): M[...,i,j]=flat[k];k+=1
    d=1.0
    for ax in (-2,-1,-2,-1):                       # equilibrate columns and rows
        s=np.abs(M).max(axis=ax,keepdims=True); s=np.where(s==0,1,s)
        M=M/s; d=d*s.prod(axis=(-1,-2))
    return np.linalg.det(M)*d

def _bc(ops,bl,cl):
    rows=[]
    for (k,i) in cl:
        P=ops[i][1]; z=P['z']; r=[]
        for (t,j) in reversed(bl):
            if t=='B': r.append((P['v'] if k=='c' else P['dv'])[j] )
            else:
                a=ops[j][1]['z']
                # <b(a) c(z)> = 1/(a-z)
                if k=='c': r.append(1/(a-z) if t=='b' else -1/(a-z)**2)
                else: r.append(1/(a-z)**2 if t=='b' else -2/(a-z)**3)
        r+= [1.0,z,z*z] if k=='c' else [0.0,1.0,2*z]
        rows.append(r)
    return _det(rows)

def _xe(ops,el,xl):
    rows=[]
    for (k,i) in el:
        x=ops[i][1]['z']; r=[]
        for (t,j) in xl:
            if t=='dxi':
                y=ops[j][1]['z']; r.append(1/(x-y)**2 if k=='e' else -2/(x-y)**3)
            else:
                r.append(sum(w/(x-u) if k=='e' else -w/(x-u)**2 for w,u in ops[j][1]))
        rows.append(r)
    return _det(rows)
