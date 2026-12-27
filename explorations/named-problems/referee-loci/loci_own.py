# n_H on every elementary wall type and on control loci, before reading the other folder.
from walls import *
M=Model(*file21)
def prim(q):   # primitive ray vector in dual of I
    w=[q.dot(et).dot(v) for v in I0]; D=math.lcm(*[t.denominator for t in w]); g=math.gcd(*[int(t*D) for t in w]); return q*F(D,g)
def summ(r): 
    out={}
    for h,x in r[3].items():
        if h!='raw':
            for q,c in x.items(): out[(h,str(nrm(np.array(q,dtype=object))))]=out.get((h,str(nrm(np.array(q,dtype=object)))),0)+c
    return out
if __name__=='__main__':
    s,Gk=table(file21,name='lift21',N=5); rays={}
    amb1=None; types=Counter(); ex={}
    for n in itertools.product(range(-4,5),repeat=3):
        if n<=(0,0,0) or math.gcd(*n)!=1: continue
        q=sum((a*b for a,b in zip(GIi.dot(np.array(n,dtype=object)),I0)),0*I0[0])   # primitive vector of I*
        if nrm(q)>=0: continue
        r=M.count(perp2(q)); w=str(sorted(summ(r).items())); types[(r[0],r[1],w)]+=1; ex.setdefault((r[0],r[1],w),(str(nrm(q)),[str(t) for t in q]))
    print('WALLS (codim 1): rays of I* with entries |n|<=4')
    for k,v in types.items(): print(' ',k,'x',v,'e.g. primitive I* vector norm/vec',ex[k])
    print('POINTS (codim 2): f in I, f^2>0, primitive, entries<=3'); types=Counter(); ex={}
    for n in itertools.product(range(-3,4),repeat=3):
        if n<=(0,0,0) or math.gcd(*n)!=1: continue
        f=sum((a*b for a,b in zip(n,I0)),0*I0[0])
        if nrm(f)<=0: continue
        r=M.count([f]); w=(r[0],r[1],len([1 for h in r[3] if h!='raw' for q in r[3][h]])//2); types[(str(nrm(f)),)+w]+=1; ex.setdefault((str(nrm(f)),)+w,n)
    for k in sorted(types,key=lambda k:(F(k[0]),k[1:])): print('  f^2=%s (n_V,n_H)=(%d,%d), charge pairs %d'%k,'x',types[k],'e.g. f coords',ex[k])
