"""Condition of the local pair-symbol fit on an interior lens of the cutoff."""
import numpy as np

def design(z, mass):
    n = len(z)
    x,y,w = z.T
    l = np.array([0.,0.,1.])-z
    a,b = np.sqrt((z*z).sum(1)+mass**2), np.sqrt((l*l).sum(1)+mass**2)
    return np.column_stack([np.ones(n), z, x*x,y*y,w*w,x*y,x*w,y*w,
                            a,a[:,None]*z,b,b[:,None]*z,a*b])

def matrix(samples, mass):
    d = design(samples,mass)
    s = np.linalg.svd(d/np.sqrt(len(d)),compute_uv=False)
    return s[0],s[-1],s[0]/s[-1]

if __name__ == '__main__':
    rng = np.random.default_rng(141)
    for points in (rng.uniform(-.19,.19,(5000,3)),
                   np.indices((11,)*3).reshape(3,-1).T*.038-.19):
        for m in (0.,.02,.1,1.):
            print(m, matrix(points+[0.,0.,.5],m))
