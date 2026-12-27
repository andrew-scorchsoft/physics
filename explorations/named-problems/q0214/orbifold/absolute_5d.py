"""Absolute last anomaly bit of each frame-111p lift. Each lift is matched, through a symmetric simple interface, to lifts of the
D4 frame 111, whose bit is fixed by the Lie count (1+3-2-2=0 mod 8), the representation test and the 6d anomaly.
Many rational isometries of the invariant plane I are used, so the frame-111p cocycle is tested and not assumed."""
from interface import *; from test_frames import *
import random
s1=Setup(*FR['5d-111']); s2=Setup(*FR['5d-111p']); L1=list(s1.lifts()); L2=list(s2.lifts())
def table(s,L):
    G0=Group([L[0][1],L[0][2]]); Z=cycles(G0.tab); T=[]
    for k,i,j in L:
        al=alpha(s.L,G0,Group([i,j])); T.append([sum(c*al(*x) for x,c in z.items())%1 for z in Z])
    g=next(a for a in range(len(Z)) if max(v[a].denominator for v in T)==4); return [t[g] for t in T],g
A1,g1=table(s1,L1); A2,g2=table(s2,L2); print('same cycle used',g1==g2)
def emb(v): return sp.Matrix(list(v[:2])+[0]*4+list(v[2:]))
f1=sp.Matrix([1,1,0,0,1,0]);f2=sp.Matrix([1,1,1,-1,0,0]); e4=sp.Matrix([0,0,0,0,0,1]); Q=sp.Matrix(s1.Q.tolist())
base=[f2*H,(f1-f2/4),sp.Matrix([H,-H,H,H,0,0]),sp.Matrix([-H,H,H,H,0,0]),sp.Matrix([H,H,H,-H,1,0]),e4]
S0=sp.zeros(10,10)
for c,v in zip([0,1,6,7,8,9],base): S0[:,c]=emb(v)
for c in range(2,6): S0[c,c]=1
random.seed(1); hits={b:set() for b in range(len(L2))}; done=0
sig=[(0,1),(1,1),(1,0),(1,2),(2,1),(1,3),(1,-1)]
for trial in range(400):
    R=sp.eye(10)
    for _ in range(random.randint(0,2)):   # reflections in rational vectors of I1=<u,w,e4>
        v=sp.zeros(10,1); v[0],v[1],v[9]=[random.randint(-2,2) for _ in range(3)]
        n=(v.T*Q*v)[0]
        if n: R=(sp.eye(10)-2*v*(v.T*Q)/n)*R
    t=random.choice([sp.Integer(1),sp.Integer(2),H]); D=sp.eye(10); D[0,0]=t; D[1,1]=1/t
    S=S0*D*R; assert S.T*Q*S==Q
    idx,test=matches(s1,s2,S)
    if idx>16: continue
    done+=1
    for a,x in enumerate(L1):
        for b,y in enumerate(L2):
            if test(x[1:],y[1:]): hits[b].add((A1[a]-A2[b])%1)
    if done>=25: break
print('interfaces used',done)
for b in range(len(L2)):
    r=s2.spectrum(*L2[b][1:]) if A2[b].denominator<=2 else None
    print(b,'cocycle class',A2[b],'offsets seen via frame 111',sorted(hits[b]),'' if r is None else 'n_V=%d n_H=%.1f'%(5+round(sum(r[x][1].real for x in ('-1','i','j','k'))/4),sum(r[x][0].real for x in ('-1','i','j','k'))/4))
