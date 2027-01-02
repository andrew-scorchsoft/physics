"""Is the bosonic theta^4 component of each analytic class a combination of covariant redefinitions V.dS0 (flux zero)?  k, N from argv."""
from ideal import *
k=int(sys.argv[1]);N=int(sys.argv[2]); npt=int(sys.argv[3]); cap=int(sys.argv[4])
rng=np.random.default_rng(7); p=points(npt,k,N,rng); 
ee=np.einsum
def normalise(p):
    return p
E=eom(p)
# letters: array [n, su2R..., su2L..., so6..., i, j], and type strings
L={}
low=lambda M,ax: np.moveaxis(np.tensordot(M,e,axes=([ax],[1])),-1,ax)
L['X']=(p['X'],'I'); L['D']=(p['D'],'aa'); L['v']=(p['v'],'al'); L['P']=(ee('naif,nbfj->nabij',p['w'],p['wb']),'aa')
L['EX']=(ee('IJ,nJij->nIij',g6,E['X']),'I'); L['ED']=(low(low(E['D'],1),2),'aa'); L['Ev']=(low(low(E['v'],1),2),'al')
L['PE']=(ee('naif,nbfj->nabij',p['w'],low(E['w'],1)),'aa'); L['PF']=(ee('naif,nbfj->nabij',low(E['wb'],1),p['wb']),'aa')
words=[['EX','X','X','X'],['EX','X','P'],['EX','X','v','v'],['ED','D','D'],['ED','D','X','X'],['ED','D','P'],['ED','D','v','v'],['ED','X','X','P'],['ED','X','X','v','v'],['ED','P','P'],['ED','P','v','v'],['ED','v','v','v','v']]
for q in('PE','PF'): words+=[[q,'X','X'],[q,'D'],[q,'P'],[q,'v','v']]
words+=[['Ev','v','X','X'],['Ev','v','D'],['Ev','v','P'],['Ev','v','v','v']]
def pairings(s):
    if not s: yield []; return
    a=s[0]
    for i in range(1,len(s)):
        for r in pairings(s[1:i]+s[i+1:]): yield [(a,s[i])]+r
def invariants(ws,maxn=100000):
    """all colour permutations x index pairings"""
    n=len(ws); slots={'a':[],'l':[],'I':[]}; lab=[]; c=0
    al='abcdefghopqrstuvwxyzABCDEFGH'
    for w in ws:
        l=''
        for t in L[w][1]:
            ch=al[c]; c+=1; slots[t].append(ch); l+=ch
        lab.append(l)
    out=[];seen=set()
    PR=[list(pairings(slots[t])) for t in('a','l','I')]
    combos=[(A,B,C) for A in PR[0] for B in PR[1] for C in PR[2]]
    perms=list(itertools.permutations(range(n)))
    full=[(s,c) for s in perms for c in combos]
    if len(full)>maxn: 
        idx=rng.permutation(len(full))[:maxn]; full=[full[i] for i in idx]
    for s,(A,B,C) in full:
        ren={}
        # contraction via metrics inserted as operands
        ops=[];sub=[]
        for m,w in enumerate(ws):
            ops.append(L[w][0]); sub.append('n'+lab[m]+'ijklmJKLMN'[m]+'#')
        # colour: letter m has (row m, col = row of s(m))
        r='ijklm'
        sub=['n'+lab[m]+r[m]+r[s[m]] for m in range(n)]
        for (x,y) in A+B: ops.append(e); sub.append(x+y)
        for (x,y) in C: ops.append(g6); sub.append(x+y)
        out.append((','.join(sub)+'->n',ops))
    return out
cols=[];basis=None;rank=0
def addcols(vs):
    global cols
    cols+=vs
import time; t0=time.time()
Q=np.zeros((npt,0))
for ws in words:
    inv_=invariants(ws,cap)
    new=[]
    for s,ops in inv_:
        v=ee(s,*ops,optimize='greedy'); 
        if np.linalg.norm(v)==0: continue
        v=v/np.linalg.norm(v)
        for _ in range(2): v=v-Q@(Q.T@v)
        nr=np.linalg.norm(v)
        if nr>1e-8: Q=np.concatenate([Q,(v/nr)[:,None]],1)
    print(ws,len(inv_),'rank',Q.shape[1],'%.0fs'%(time.time()-t0),flush=True)
# targets
def even(a0,a2,a4): return (a0,a2,a4)
def mul(a,b):
    return (a[0]@b[0], ee('nij,nIjk->nIik',a[0],b[1])+ee('nIij,njk->nIik',a[1],b[0]), a[0]@b[2]+a[2]@b[0]+ee('IJ,nIij,nJjk->nik',g6,a[1],b[1]))
def sub_(a,b): return tuple(x-y for x,y in zip(a,b))
def trc(a): return tuple(ee('...ii->...',x)[...,None,None] for x in a)
def targets():
    gl,wl=np.polynomial.legendre.leggauss(5); R={}
    for c,wt in zip(gl,wl):
        for m in range(9):
            ph=2*np.pi*m/9; th=np.arccos(c); u=np.array([np.cos(th/2),np.sin(th/2)*np.exp(1j*ph)]); y=np.conj(u); ym=np.array([-y[1],y[0]])
            up=e.T@y; Dm=ee('a,b,nabij->nij',up,up,p['D']); X=p['X']
            w0=ee('a,naif->nif',u,p['w']);wm=ee('a,naif->nif',ym,p['w']);b0=ee('a,nafi->nfi',u,p['wb']);bm=ee('a,nafi->nfi',ym,p['wb'])
            w=(w0,ee('nIij,njf->nIif',X,wm),-Dm@wm); b=(b0,-ee('nfi,nIij->nIfj',bm,X),bm@Dm)
            vv=[]
            for l in(0,1):
                v0=ee('a,naij->nij',u,p['v'][:,:,l]);vm=ee('a,naij->nij',ym,p['v'][:,:,l])
                vv.append((v0,ee('nIij,njk->nIik',X,vm)-ee('nij,nIjk->nIik',vm,X),-(Dm@vm-vm@Dm)))
            j=mul(w,b);c_=sub_(mul(vv[0],vv[1]),mul(vv[1],vv[0]))
            t={'jj':trc(mul(j,j)),'jm':trc(mul(j,c_)),'mm':trc(mul(c_,c_)),'trjtrj':mul(trc(j),trc(j))}
            # E-type check: tr(D++ (2D - j - m)) must be trivial -> use D superfield through targets DD? not needed
            for n_,x in t.items(): R[n_]=R.get(n_,0)+wt/2/9*x[2][:,0,0]
    return R
Tt=targets(); D0=ee('ab,cd,nacij,nbdji,nIJx->n',e,e,p['D'],p['D'],ee('IJ,nIij,nJji->nIJi',g6,p['X'],p['X'])) if False else None
bad=0
for n_,x in Tt.items():
    im=abs(x.imag).max()
    if np.linalg.norm(x)<1e-9: print('class',n_,'vanishes identically'); continue
    x=x.real/np.linalg.norm(x.real); r=x-Q@(Q.T@x); r=r-Q@(Q.T@r)
    print(f'k={k} N={N} class {n_}: relative distance from image of redefinitions {np.linalg.norm(r):.3e}   (imag {im:.1e})')
ctrl=rng.normal(size=npt); ctrl=ee('ab,cd,nacij,nbdji->n',e,e,p['D'],p['D'])*ee('IJ,nIij,nJji->n',g6,p['X'],p['X']); ctrl/=np.linalg.norm(ctrl); print('control trD^2 tr chi^2:',np.linalg.norm(ctrl-Q@(Q.T@ctrl)))
xs=[x.real/np.linalg.norm(x.real) for x in Tt.values() if np.linalg.norm(x)>1e-9]; M=np.array([x-Q@(Q.T@x) for x in xs]); print('singular values of the class span:',np.linalg.svd(M)[1],list(Tt)); sv=np.linalg.svd(M)[1]; nz=int((sv>1e-6).sum()); print('NONTRIVIAL CLASSES',nz)
want={(1,1):0,(2,1):2,(2,2):3,(3,1):2}
if (k,N) in want and nz!=want[k,N]: sys.exit(1)
