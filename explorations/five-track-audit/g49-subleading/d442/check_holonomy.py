"""D442 finite-band angular trace hierarchy arithmetic check.

Tests the diagonal generators' gap support and orthogonality, not a string
amplitude or the convergence of the worldline functional integral.
"""
import math

seed = 123

def rand():
    global seed
    seed = (1664525 * seed + 1013904223) % (2**32)
    return seed / 2**32

def check_case(k):
    theta = [0.] + [2*math.pi*rand()-math.pi for _ in range(k)]
    rank = [0] + [1+int(rand()*4) for _ in range(k)]
    s = 10**(-3+3*rand())

    def dist(i, j):
        a = theta[i] - theta[j]
        return abs(math.atan2(math.sin(a), math.cos(a)))

    components = [[i] for i in range(k+1)]
    rows = []

    def closest():
        return min((dist(i,j), A, B, i, j)
                   for A,a in enumerate(components)
                   for B,b in enumerate(components) if A < B
                   for i in a for j in b)

    def merge(A, B):
        union = components[A] + components[B]
        components[:] = [c for i,c in enumerate(components) if i not in (A,B)]
        components.append(union)

    while len(components)>1:
        d,A,B,_,_ = closest()
        if d>s:
            break
        merge(A,B)

    free = len(components)-1

    def dot(x, y):
        return sum(r*p*q for r,p,q in zip(rank,x,y))

    while len(components)>1:
        d,A,B,_,_ = closest()
        a,b = components[A],components[B]
        ra,rb = sum(rank[j] for j in a),sum(rank[j] for j in b)
        t=[0.]*(k+1)
        if 0 in a:
            for i in b:
                t[i]=1/math.sqrt(rb)
        elif 0 in b:
            for i in a:
                t[i]=1/math.sqrt(ra)
        else:
            for i in a:
                t[i]=math.sqrt(rb/(ra*(ra+rb)))
            for i in b:
                t[i]=-math.sqrt(ra/(rb*(ra+rb)))
        for i in range(1,k+1):
            if abs(t[i])>1e-9:
                assert dist(i,0)+1e-9 >= d, "flavor gap"
            for j in range(1,k+1):
                if abs(t[i]-t[j])>1e-9:
                    assert dist(i,j)+1e-9 >= d, "root gap"
        assert abs(dot(t,t)-1)<1e-9, "norm"
        assert all(abs(dot(t,u))<1e-9 for u in rows), "orthogonality"
        rows.append(t)
        merge(A,B)
    assert len(rows)==free, "row count"

def main():
    for k in range(1,16):
        for _ in range(100):
            check_case(k)
    # Per real broken generator, 9 bosons and 16 odd coordinates.
    assert 9 - 16/2 == 1
    # One root pair, with the Haar factor, removes its two inverse gap powers.
    assert 2*(9 - 16/2) == 2
    assert 4 - 8/2 == 0  # fundamental
    assert 8*(1 + 1/2) == 12  # eight separate trace rows
    assert 12-1 == 11  # integrate one free angular variable
    print("1500 hierarchy checks; no failures. Saturation exponent 12; angular tail 11.")
if __name__ == '__main__':
    main()
