"""k=1: quantum BV cohomology at total weight 4 and 8 with the repository engine (read-only import), and its representatives."""
import sys,time; sys.path.append(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..')); sys.dont_write_bytecode=True
from cohomology import *
t0=time.time()
def sing(p,q):
    r={}
    for a in range(2):
     for b in range(2):
      for d1 in range(2):
       for f in range(2):
        k=eps2[a][b]*eps2[d1][f]
        if k: r=add_(r,mul(sym(p,a,d1),sym(q,b,f)),k)
    return r
DD,DF,FF=sing('D','D'),sing('D','F'),sing('F','F'); gs=V('gs')
w2=int(sys.argv[1])
import random
NB=int(sys.argv[2]) if len(sys.argv)>2 else 400
RR=random.Random(17); hs={}
def proj(x):
    '''sparse random projection of a polynomial to F_P^NB (rank can only drop, generically does not)'''
    v=[0]*NB
    for k,c in x.items():
        for j in range(5):
            h=hash((k,j,91)); i=h%NB; r=(h//NB)%(P-1)+1; v[i]=(v[i]+c*r)%P
    return v
def rank(vs):
    return flint.nmod_mat(len(vs),NB,[t for v in vs for t in v],P).rank() if vs else 0
A,_=space(w2,-1);print('C-1',len(A),'%.0fs'%(time.time()-t0),flush=True)
if '--relations' in sys.argv:
    names=['DD.DD','DD.DF','DD.FF','DF.DF','DF.FF','FF.FF','g DD','g DF','g FF','g^2']; q=[DD,DF,FF]
    cand=[mul(q[i],q[j]) for i in range(3) for j in range(i,3)]+[mul(gs,x) for x in q]+[mul(gs,gs)]
    M=[proj(delta(x)) for x in A]+[proj(x) for x in cand]; n=len(M)
    T=flint.nmod_mat(NB,n,[M[j][i] for i in range(NB) for j in range(n)],P); N,r=T.nullspace()
    R=flint.nmod_mat(r,len(cand),[int(N[len(A)+i,j]) for j in range(r) for i in range(len(cand))],P).rref()
    def rt(x):
        for q_ in range(1,400):
            p=x*q_%P; p=p-P if p>P//2 else p
            if abs(p)<4000: return f'{p}/{q_}'
    for i in range(R[1]): print('relation:',{names[j]:rt(int(R[0][i,j])) for j in range(len(cand)) if int(R[0][i,j])})
    sys.exit(0)
Bv,_=space(w2,0);print('C0',len(Bv),'%.0fs'%(time.time()-t0),flush=True)
dA=[proj(delta(x)) for x in A];rA=rank(dA);print('rank',rA,'%.0fs'%(time.time()-t0),flush=True)
dB=[proj(delta(x)) for x in Bv];rB=rank(dB);h=len(Bv)-rA-rB
print('weight',w2//2,'dims',len(A),len(Bv),'ranks',rA,rB,'H^0 =',h,'%.0fs'%(time.time()-t0),flush=True)
q=[DD,DF,FF]
cand=q+[gs] if w2==8 else [mul(q[i],q[j]) for i in range(3) for j in range(i,3)]+[mul(gs,x) for x in q]+[mul(gs,gs)]
for x in cand: assert not delta(x),'candidate not closed'
r=rank(dA+[proj(x) for x in cand])-rA; print('independent classes among functions of the inert D and F:',r,'of',len(cand))
sys.exit(0 if r==h=={8:4,16:8}[w2] else 1)
