from modscan import *
D=int(sys.argv[1]); nmax=int(sys.argv[2])
L=len(monlist(D,1)); pts=Pts(L+15); print("rows",L)
s=sm(1,1,0); R=[('1',s),('5',F5),('5b',F5b),('10',F10),('10b',neg(F10))]
cnt=0;t=time.time()
for m in itertools.product(range(3),repeat=10):
    n=2*sum(k*len(R[i%5][1]) for i,k in enumerate(m))
    if n<10 or n>nmax: continue
    if sum(m[1:5])+sum(m[6:])==0: continue
    # swap L<->R and conj equivalences
    c=m[5:]+m[:5]; f=lambda q:(q[0],q[2],q[1],q[4],q[3],q[5],q[7],q[6],q[9],q[8])
    if m<max(c,f(m),f(c)): continue
    X=sum((R[i][1]*m[i] for i in range(5)),[]); Y=sum((R[i][1]*m[i+5] for i in range(5)),[])
    V=(lor(1,0,X) if X else [])+(lor(0,1,Y) if Y else [])
    ok,r,l=test(V,D,pts); cnt+=1
    if ok: print("HIT D",D,"n",n,"X",{R[i][0]:m[i] for i in range(5) if m[i]},"Y",{R[i][0]:m[i+5] for i in range(5) if m[i+5]},flush=True)
    if time.time()-t>float(sys.argv[3]): print("stopped at",m); break
print("tested",cnt,round(time.time()-t))
