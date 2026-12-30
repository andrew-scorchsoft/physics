"""Largest form factor for which minimal classical (Diosi-Penrose) gravity cannot entangle: scan combs, keep G_geo>=sqrt2.
Claimed supremum 4 pi (sqrt2 - 1) = 5.205, against 2 pi for no restriction. Also a random-shape attack on both inequalities."""
from shape import *
for t,L,ps in [(32,512,(16,24,32,40,48,64)),(32,1024,(32,40,48,52,56,64)),(32,2048,(48,52,56,64,72)),(16,2048,(28,30,32,36))]:
    r=[]
    for p in ps:
        A,B=combs(t,L,p,1); aa,bb,ab=run(A,B,1,4); r.append((p/t,4*np.pi*abs(ab),np.sqrt(aa*bb)/abs(ab)))
    ok=[x for x in r if x[2]>=2**.5]
    print("L/t=%d"%(L//t)," ".join("[p/t %.2f L %.3f G %.3f]"%x for x in r)," best safe:",("%.3f"%max(x[1] for x in ok)) if ok else "-")
rng=np.random.default_rng(0); worst=(0,0); viol=0
for k in range(4000):
    n0,n1=rng.integers(2,14,2); m=rng.integers(0,3,(n0,n1)); 
    if rng.random()<.5: m=np.repeat(rng.integers(0,3,(1,n1)),n0,0)
    A=(m==1)*1.;B=(m==2)*1.
    if A.sum()==0 or B.sum()==0: continue
    aa,bb,ab=run(A,B,1,6); L=4*np.pi*abs(ab); G=np.sqrt(aa*bb)/max(abs(ab),1e-12)
    worst=max(worst,(L,G)); viol+= (L>2*np.pi) or (L>4*np.pi*(2**.5-1) and G>=2**.5)
print("random shapes: largest Lambda, its G:",worst," violations:",viol)
