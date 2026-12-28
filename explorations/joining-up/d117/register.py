"""Numerical test: can a three-level memory collect 0 or 2 via linear couplings?"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import expm


def trial(n):
    a = np.diag(np.sqrt(np.arange(1,n)),1)
    b = np.diag(np.sqrt(np.arange(1,3)),1)
    q,p = (a+a.T)/np.sqrt(2), (a-a.T)/(1j*np.sqrt(2))
    x,y = (b+b.T)/np.sqrt(2), (b-b.T)/(1j*np.sqrt(2))
    A,B = np.kron(q,y), -np.kron(p,x)
    code = np.eye(3*n)[:,[0,6]]
    target = np.eye(3*n)[:,[0,2]]
    assert np.linalg.norm(expm(-.5j*np.pi*(A+B))@code-target)<1e-12
    count = np.diag(np.repeat(np.arange(n),3))
    for steps in (2,8,32,128,512):
        a1,b1 = [expm(-.5j*np.pi*H/steps) for H in (A,B)]
        v = code
        peak = 0
        for i in range(steps):
            for gate in (a1,b1):
                v = gate@v
                peak = max(peak, np.linalg.norm(v.conj().T@count@v,2))
        print(n, steps, 'error',round(np.linalg.norm(v-target,2),8),'peak field occupation',round(peak,8))


if __name__ == '__main__':
    trial(8)
    trial(32)
