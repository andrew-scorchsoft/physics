"""Magic square bases: joint eigenvectors (rows of each 4x4 matrix) of the rows and columns of the Pauli square."""
import numpy as np
I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=np.array([[0,-1j],[1j,0]]);k=np.kron
S=[[k(X,I),k(I,X),k(X,X)],[k(I,Z),k(Z,I),k(Z,Z)],[k(X,Z),k(Z,X),k(Y,Y)]]
def basis(A,B): return np.linalg.eigh(A+2*B)[1].conj().T
RA=[basis(S[i][0],S[i][1]) for i in range(3)]; RB=[basis(S[0][j],S[1][j]).conj() for j in range(3)]
