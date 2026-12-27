# Which reflections of I exist, and what is (n_V,n_H) on their walls?
from symm import *
if __name__=='__main__':
    M=Model(*file21); D=Counter(); ex={}; N=12
    for n in itertools.product(range(-N,N+1),repeat=3):
        if n<=(0,0,0) or math.gcd(*n)!=1: continue
        a=sum((x*v for x,v in zip(n,I0)),0*I0[0]); q=nrm(a)
        if not -32<=q<0: continue
        h=refl(a)
        if h is None: continue
        w=[a.dot(et).dot(v) for v in I0]; div=math.gcd(*[int(t) for t in w])
        V,H=M.count(perp2(a))[:2]; k=(int(q),div,V,H); D[k]+=1; ex.setdefault(k,[]).append(n)
    for k in sorted(D): print('root norm %d divisor %d (n_V,n_H)=(%d,%d)'%k,'number in box',D[k],'e.g.',ex[k][:3])
