"""Independent finite checks of CURRENT, WINDOW and SENSOR-BLIND."""
import numpy as np
from scipy.linalg import expm
from scipy.special import jv
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import linprog


def check_density(d, k, x):
    # Product of two ladders and a neutral spin, including unmatched sectors.
    m, L = d // 2, d * k
    a, b, s = np.indices((d+1, L+1, 2)).reshape(3, -1)
    weight = np.sin(np.pi * (1 + np.arange(k+1)) / (k+2))
    weight /= np.linalg.norm(weight)
    ref = np.zeros(L+1)
    ref[::d] = weight
    u = ref[b] * (a == 0) * (s == 0)
    v = ref[b] * (a == d) * (s == 1)   # coherent label has been copied
    delta = (np.outer(u, v) + np.outer(v, u))/2
    dq = a[:, None] - a
    dn = b[:, None] - b
    H = .5 * ((np.abs(dq) == 1) & (dq+dn == 0) & (s[:, None] == s)
              & (a+b >= d) & (a+b <= L) & ((a+b) % d == 0))
    M = ((a == m) & (dq == 0) & (dn == 0) & (s[:, None] != s)).astype(float)
    E = (np.eye(len(a))+M)/2
    U = expm(-1j*m*x*H)
    gap = np.trace(E @ U @ delta @ U.conj().T).real
    assert np.linalg.norm(1j*H*dq, ord=2) <= 1+1e-12
    path = .5*(np.eye(d+1, k=1) + np.eye(d+1, k=-1))
    arrival = abs(expm(-1j*x*m*path)[m,0])**2
    assert abs(2*gap-arrival*np.cos(np.pi/(k+2))) < 2e-13
    return gap


def image_check(m):
    # Spectrum of the path and the reflected Bessel series.
    r = np.arange(1, 2*m+2)
    a = np.pi*r/(2*m+2)
    t = .8*m
    spec = (np.sin(a)*np.sin((m+1)*a) @ np.exp(-1j*t*np.cos(a)))/(m+1)
    def kernel(i):
        return (-1j)**abs(i)*jv(abs(i), t)
    images = sum(kernel(m+n*(4*m+4))-kernel(m+2+n*(4*m+4))
                 for n in range(-5,6))
    assert abs(spec-images) < 1e-13
    return abs(spec-images)

def packet_check(m):
    # Sparse propagation vs translating smooth envelope.
    w = int(np.ceil(np.sqrt(m)))
    idx = np.arange(2*m+1)
    def packet(c):
        r = (idx-c)/w
        a = np.zeros(len(idx))
        inside = abs(r)<1
        a[inside] = np.exp(-1/(1-r[inside]**2))
        return (-1j)**(idx % 4)*a/np.linalg.norm(a)
    H = diags([.5, .5], [-1, 1], shape=(len(idx),len(idx)))
    a = expm_multiply(-1j*(m-2*w)*H, packet(2*w))
    return abs(np.vdot(packet(m),a))**2


def plateau_check(m):
    # Discretise the extremal polynomial optimisation as a separate LP.
    t = np.linspace(0,np.pi,12001)
    V = np.cos(np.outer(t,np.arange(1,m+1,2)))
    c = np.zeros(V.shape[1])
    c[0] = -.5
    sol = linprog(c, A_ub=V, b_ub=np.ones(len(t)),bounds=(None,None))
    assert sol.success
    exact = 2/(m+3)/np.tan(np.pi/(m+3))
    assert abs(sol.fun+exact) < 2e-6
    return exact, -sol.fun


if __name__ == "__main__":
    for d in (2,4,6):
        for k in (1,2,3):
            print("density", d, k, check_density(d,k,.8))
    print("max image discrepancy", max(image_check(m) for m in range(1,81)))
    for m in (64,256,1024):
        print("packet",m,packet_check(m))
    for m in (1,3,5,7,9,11):
        print("plateau",m,plateau_check(m))
