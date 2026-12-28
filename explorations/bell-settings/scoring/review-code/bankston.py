from pauli import *
# G_P for b qubits  ~ Lagrangians on b-1 qubits, adjacent iff |x cap y| = 2^{(b/2)-1}
for b in [2,4,6]:
    nq=b-1
    if nq>3: break
    L=lagrangians(nq); N=len(L)
    target=2**(b//2-1)
    A=np.array([[1.0 if len(L[i]&L[j])==target else 0 for j in range(N)] for i in range(N)])
    ev=np.sort(np.linalg.eigvalsh(A))[::-1]
    deg=ev[0]
    print(b,N,"deg",deg,"second",ev[1]/deg,"min",ev[-1]/deg,"max|nontriv|",max(abs(ev[1]),abs(ev[-1]))/deg,"2^-mb",2**(-b//2))
    print(" distinct eig ratios", sorted(set(np.round(ev/deg,6))))
