import numpy as np
def gen(H,Ls):
    d=len(H);I=np.eye(d);M=-1j*(np.kron(H,I)-np.kron(I,H.T))
    for L in Ls:
        K=L.conj().T@L
        M=M+np.kron(L,L.conj())-.5*(np.kron(K,I)+np.kron(I,K.T))
    return M
