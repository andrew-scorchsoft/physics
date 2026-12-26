import numpy as np
def M(types,c,z,fl):
    A=np.zeros((5,)*c,complex); A[(0,)*c]=1
    for T in types:
        B=A
        for y in range(c):
            if T>>y&1:
                B=np.moveaxis(B,y,0); C=np.zeros_like(B); C[1:]=B[:-1]; C[4]+=B[4]; B=np.moveaxis(C,0,y)
        A=A+z*B
    for y in range(c): A=np.tensordot(A,fl[y],axes=([0],[0]))
    return complex(A)
