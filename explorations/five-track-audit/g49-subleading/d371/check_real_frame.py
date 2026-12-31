"""Numerical cross-check against the Hermitian sampler frame, separate from the proof."""
from itertools import product, permutations
import numpy as np
import check_descent as d

tau = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
e = 1j * tau[1]
sig = np.array([*list(1j * tau), np.eye(2)])
kr = np.kron
S = np.array([kr(e,np.eye(2)),kr(tau[2],e),kr(tau[0],e),
              1j*kr(e,tau[0]),1j*kr(np.eye(2),e),1j*kr(e,tau[2])])
rng = np.random.default_rng(20261231)
alpha = np.exp(1j*np.pi/4) * 32**(-.25)
beta = alpha / np.sqrt(2)
r = np.sqrt(-1/alpha)
def random(*shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)

def comm(x,y):
    return x@y-y@x

def norm(x):
    return np.vdot(x,x).real

def check(k,g,g0):
    def hermitian(traceless):
        z = random(k,k)
        z = (z+z.conj().T)/2
        return z - np.eye(k)*np.trace(z)/k if traceless else z
    a = np.array([hermitian(True) for _ in range(4)])
    chi = np.array([hermitian(False) for _ in range(6)])
    w = random(2,k,1)
    h = random(2,2,4,k,k)
    h -= np.trace(h,axis1=-2,axis2=-1)[...,None,None]*np.eye(k)/k
    ell = random(2,2,4,k,k)
    m = random(2,4,1,k)
    n = random(2,4,k,1)

    # Direct Hermitian frame. Use two Grassmann generators in each random test.
    z = np.einsum('md,mij->dij',sig[:,0,:],a)
    M = sum(tau[:,i,j,None,None]*(w[j]@w[i].conj().T - comm(z[i].conj().T,z[j]))
            for i,j in product(range(2),repeat=2))
    Mc = np.trace(M,axis1=-2,axis2=-1)[:,None,None]*np.eye(k)/k
    bos = (norm(M-Mc)/(16*g)+norm(Mc)/(16*g0)
           +2*g*sum(norm(comm(x,y)) for x in chi for y in chi)
           +sum(norm(comm(x,y)) for x in chi for y in a)
           +sum(norm(x@y) for x in chi for y in w))
    def ferm(x,y):
        ans = 0j
        for u,v in permutations(range(2),2):
            for A,B in permutations(range(4),2):
                for i in range(6):
                    F = S[i,A,B]*e[u,v]
                    if F:
                        ans -= F*np.trace(h[x,u,A]@comm(chi[i],h[y,v,B]))
                        ans += g*F.conjugate()*np.trace(ell[x,u,A]@comm(chi[i],ell[y,v,B]))
        for A,B in permutations(range(4),2):
            for i in range(6):
                ans -= 2*S[i,A,B]*(m[x,A]@chi[i]@n[y,B]).item()
        for u,v,A in product(range(2),range(2),range(4)):
            for i in range(4):
                ans -= sig[i,u,v]*np.trace(h[x,u,A]@comm(a[i],ell[y,v,A]))
        for u,A in product(range(2),range(4)):
            ans += (m[y,A]@ell[x,u,A]@w[u]).item()
            ans += (e[u,1-u]*w[1-u].conj().T@ell[x,u,A]@n[y,A]).item()
        return ans

    # Substitute the complex coordinates in the cyclic words.
    X = a[3]+1j*a[2]
    Y = a[1]-1j*a[0]
    I,J = w[0],w[1].conj().T
    G = comm(X,Y)+I@J
    env = {}
    ast = alpha*np.array([[-X.conj().T,-Y],[Y.conj().T,-X]])
    for s,t in product(range(2),repeat=2):
        env["a",s,t] = ast[s,t]
    for s in range(2):
        env["w",s] = -beta*w[s].conj().T
        env["b",s] = (-1)**s*beta*w[1-s]
        for A in range(4):
            env["h",s,A] = r*h[:,s,A]
            env["l",s,A] = r*ell[:,s,A]
    for A in range(4):
        env["m",A] = -np.sqrt(2)*r*m[:,A]
        env["n",A] = -np.sqrt(2)*r*n[:,A]
    for A,B in d.pairs:
        env["X",A,B] = alpha*np.einsum("i,ijk->jk",S[:,A,B],chi)

    def evalword(word,x,y):
        a = None
        stream = iter((x,y))
        for var in word:
            b = env[var][next(stream)] if d.odd(var) else env[var]
            a = b if a is None else a@b
        return a
    def val(poly):
        b,f = 0j,0j
        for word,coef in poly.items():
            if any(map(d.odd,word)):
                f += float(coef)*np.trace(evalword(word,0,1)-evalword(word,1,0))
            else:
                b += float(coef)*np.trace(evalword(word,0,1))
        return b,f
    def N(i,j):
        return sum(c*evalword(word,0,1) for word,c in d.N(i,j).items())
    central = {}
    for i,j in [(0,0),(0,1),(1,1)]:
        Z = N(i,j)
        central[i,j] = np.trace(Z)*np.eye(k)/(k*g0)
        env["D",i,j] = (Z-np.trace(Z)*np.eye(k)/k)/g+central[i,j]
    v,vf = val(d.V)
    sh,shf = val(d.Sh)
    vc = -2*np.trace(central[0,0]@central[1,1]-central[0,1]@central[0,1])
    H = val(d.H)[0]
    O = sum((-1)**s*val(d.L(s,0))[0]*val(d.L(1-s,1))[0] for s in range(2))
    point = (H+g*O)/beta**2-norm(a)
    target = norm(w)+sum(abs((J@P@I).item())**2 for P in (X,Y))/(4*g)
    for actual,expected in [(N(0,0),2*alpha**2*G.conj().T),(N(1,1),-2*alpha**2*G),
                            (N(0,1),-alpha**2*M[2]),
                            ((M[0]-1j*M[1])/2,G),(g*(v-vc)+g0*vc+sh,bos),
                            (g*vf+shf,ferm(0,1)-ferm(1,0)),(point,target)]:
        np.testing.assert_allclose(actual,expected,rtol=2e-11,atol=2e-11)

for k in (1,2,3,5):
    for g,g0 in [(1,1),(.4,1.7),(3.5,.23)]:
        check(k,g,g0)
print("Hermitian frame, both action parities and insertion match for k=1,2,3,5 at three width pairs.")
