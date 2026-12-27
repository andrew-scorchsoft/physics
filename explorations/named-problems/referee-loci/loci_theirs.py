# Recount on the loci named in ../q0214/anomaly (only the vectors f and the lift phases were taken from there; no counting code).
from walls import *
P0='../q0214/orbifold'
def their_lifts(ts):   # phases only: their enumeration order defines the lift numbers
    import subprocess,json
    src='''import sys,json;sys.path.insert(0,%r)
from test_frames import *
s=Setup(*FR['5d-111p']);L=dict(enumerate(s.lifts()))
print(json.dumps({'P':[[str(x) for x in r] for r in s.P.tolist()],'Mi':s.Mi.tolist(),'L':{t:[[str(x) for x in L[t][1].a],[str(x) for x in L[t][2].a]] for t in %r}}))'''%(os.path.abspath(P0),ts)
    out=subprocess.run([sys.executable,'-c',src],capture_output=True,text=True); assert out.returncode==0,out.stderr[-500:]
    d=json.loads(out.stdout.strip().split('\n')[-1])
    assert [[F(x) for x in r] for r in d['P']]==Bf.tolist() and d['Mi']==[[int(x) for x in r] for r in Mi.tolist()],'different basis'
    return {int(t):[[F(x) for x in a] for a in v] for t,v in d['L'].items()}
def amb6(v): return np.array([F(v[0]),F(v[1])]+[F(0)]*4+[F(x) for x in v[2:]],dtype=object)
def perp_all(fs):      # rational basis of the part of I orthogonal to all fs
    A=[]
    for f in fs:
        w=[f.dot(et).dot(v) for v in I0]; D=math.lcm(*[t.denominator for t in w]); A.append([int(t*D) for t in w])
    U,S,W=smith(np.array(A,dtype=object)); rk=sum(S[k,k]!=0 for k in range(len(A)))
    return [sum((int(W[a,c])*I0[a] for a in range(3)),0*I0[0]) for c in range(rk,3)]
def show(M,fs):
    g=perp_all(fs); V,H,v,h=M.count(g); return V,H,v,{x:F(sum(h[x].values()),2) for x in ('-1','i','j','k')},len(g),[str(nrm(x)) for x in g]
LOC={'e4':[(0,0,0,0,0,1)],'a':[(0,0,1,-1,-1,1)],'b':[(0,0,-1,1,1,1)],'P1':[(-1,-1,-3,3,2,0),(-2,-2,-1,1,-1,5)],'P2':[(-1,-1,-3,3,2,0),(2,2,1,-1,1,5)]}
if __name__=='__main__':
    TL=their_lifts([21,22,25,27,30,31]); assert [[x%1 for x in a] for a in TL[21]]==[[x%1 for x in a] for a in file21]
    for t in sorted(TL):
        M=Model(*TL[t]); print('lift',t,'generic',M.count(I0)[:2])
        for nm,fs in LOC.items():
            V,H,v,h,d,n=show(M,[amb6(f) for f in fs]); print('   ',nm,'(n_V,n_H)=',(V,H),{x:str(y) for x,y in h.items()},'| left-moving direction(s) in I:',d,'norm',n)
    # their control: first 14 vectors f with entries<=2 in their I basis, |f^2| smallest, made right-moving
    IB=[(-1,-1,-1,1,0,0),(1,1,0,0,1,0),(0,0,0,0,0,1)]; IB=[amb6(v) for v in IB]; fs=[]
    for w in itertools.product(range(-2,3),repeat=3):
        if any(w) and next(x for x in w if x)>0 and math.gcd(*w)==1:
            f=sum((a*b for a,b in zip(w,IB)),0*IB[0])
            if nrm(f)<0: fs.append((nrm(f),w,f))
    fs.sort(key=lambda x:(-x[0],x[1])); M=Model(*TL[21]); c=Counter()
    for n,w,f in fs[:14]:
        V,H=show(M,[f])[:2]; c[int(n),V,H]+=1
    print('control loci (norm,n_V,n_H):',dict(c))
