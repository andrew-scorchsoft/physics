import numpy as np, itertools
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex)
q=[I,-1j*X,-1j*Y,-1j*Z]
Q8=[s*a for s in(1,-1) for a in q]
T=Q8+[sum(s*a for s,a in zip(S,q))/2 for S in itertools.product((1,-1),repeat=4)]
sw=np.eye(4)[[0,2,1,3]]
for n,G in(("Q8",Q8),("T'",T)):
    P=sum(np.kron(g,g) for g in G)/len(G)
    print(n,len(G),"invariants in 2x2:",np.trace(P).real.round(6)," symmetric ones:",np.trace(P@(np.eye(4)+sw)/2).real.round(6))
