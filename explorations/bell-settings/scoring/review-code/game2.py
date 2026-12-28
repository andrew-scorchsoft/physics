from pauli import *
import itertools, time, sys, pickle
n=2
L=lagrangians(n); NL=len(L)
sign={}  # sign[(xi,alpha,P)]
for xi,sp in enumerate(L):
    st=eigenstates(sp,n)
    for a,s in enumerate(st):
        for P in sp:
            if P: sign[(xi,a,P)]=int(round(np.real(s.conj()@pmat(P,n)@s)))
pairs=[(i,j,next(iter(L[i]&L[j]-{0}))) for i in range(NL) for j in range(NL) if len(L[i]&L[j])==2]
print("Lagrangians",NL,"pairs",len(pairs))
pickle.dump((L,sign,pairs),open("b2.pkl","wb"))
