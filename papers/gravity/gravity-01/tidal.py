"""Independent forward and inverse checks for the small-sphere tidal reconstruction.

Convention (-+++), E_ij=C_i0j0 and B_ij=epsilon_ikl C_klj0 / 2.
The forward map contracts full curvature on angular nodes of each sphere.
The inverse receives angular integrals and Ricci data, never the input E,B.
"""
import csv
from pathlib import Path
from itertools import combinations
import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
eta = np.diag([-1., 1., 1., 1.])
eps = np.zeros((3,3,3))
eps[0,1,2] = eps[1,2,0] = eps[2,0,1] = 1.
eps -= eps.transpose(1,0,2).copy()
pairs = list(combinations(range(3),2))
def tf(T):
    return T - np.eye(3)*np.trace(T)/3
def build(Ric,E,B):
    """Synthesize the Riemann tensor in one orthonormal tetrad."""
    W = np.zeros((4,4,4,4))
    W[1:,0,1:,0] = E
    W[1:,0,0,1:] = -E
    W[0,1:,1:,0] = -E
    W[0,1:,0,1:] = E
    W[1:,1:,1:,0] = X = np.einsum('ijm,mk->ijk',eps,B)
    W[1:,1:,0,1:] = -X
    W[1:,0,1:,1:] = X.transpose(2,0,1)
    W[0,1:,1:,1:] = -X.transpose(2,0,1)
    W[1:,1:,1:,1:] = -np.einsum('ijm,kln,mn->ijkl',eps,eps,E)
    P = (Ric-eta*np.trace(eta@Ric)/6)/2
    Y = np.einsum('ac,bd->abcd',eta,P)
    R = W+Y-Y.swapaxes(0,1)-Y.swapaxes(2,3)+Y.transpose(1,0,3,2)
    np.testing.assert_allclose(np.einsum('ac,abcd->bd',eta,R),Ric,atol=1e-12)
    assert np.max(abs(R+R.transpose(0,2,3,1)+R.transpose(0,3,1,2))) < 1e-12
    return R

def frame(axis,v):
    L=np.eye(4)
    if axis is not None:
        g=1/np.sqrt(1-v*v)
        L[0,0]=L[axis+1,axis+1]=g
        L[0,axis+1]=L[axis+1,0]=g*v
    np.testing.assert_allclose(L.T@eta@L,eta,atol=1e-12)
    return L

def angular(R,Ric,L):
    # The three rows of F are the spatial legs of the moving observer.
    F=L[:,1:].T
    S=np.einsum('ka,ib,kc,jd,abcd->ij',F,F,F,F,R,optimize=True)
    mu,w=leggauss(5)
    phi=np.arange(12)*2*np.pi/12
    z,p=np.meshgrid(mu,phi,indexing='ij')
    n=np.array([np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]).reshape(3,-1).T
    # Per-solid-angle area coefficient at fixed volume. Isotropic shift included.
    density=-np.einsum('ni,ij,nj->n',n,S,n)/6+np.trace(S)/45
    wt=np.repeat(w,12)*(2*np.pi/12)
    scalar=wt@density
    G=Ric-eta*np.trace(eta@Ric)/2
    np.testing.assert_allclose(scalar,-4*np.pi/15*(L[:,0]@G@L[:,0]),atol=1e-11)
    Q=tf(np.einsum('n,ni,nj->ij',wt*density,n,n))
    return -45/(4*np.pi)*Q-tf(F@Ric@F.T)/2

def invert(e,ex,ey,v):
    beta=1/np.sqrt(1-v*v)
    b=np.zeros((3,3))
    diffs=[]
    for k,x in enumerate([ex,ey]):
        i,j=(k+1)%3,(k+2)%3
        # Right-handed cyclic (k,i,j). E'_ki = gamma (E_ki - v B_jk).
        b[j,k]=b[k,j]=-(x[k,i]/beta-e[k,i])/v
        b[i,k]=b[k,i]=(x[k,j]/beta-e[k,j])/v
        # C_ikjk=E_ij for distinct k,i,j.
        diffs.append((x[i,j]/beta**2-(1+v*v)*e[i,j])/v)
    # d0 = B_yy - B_zz, d1 = B_zz - B_xx.
    b[2,2]=(diffs[1]-diffs[0])/3
    b[0,0]=b[2,2]-diffs[1]
    b[1,1]=b[2,2]+diffs[0]
    return b

def project(Ric,E,B,v):
    R=build(Ric,E,B)
    return [angular(R,Ric,frame(k,v)) for k in [None,0,1]]

def basis(i):
    T=np.zeros((3,3))
    if i<2:
        T[i,i]=1
        T[2,2]=-1
    else:
        a,b=pairs[i-2]
        T[a,b]=T[b,a]=1
    return T
def main():
    rng=np.random.default_rng(20261225)
    rows=[]
    for v in [.2,.6,.9]:
        zero=np.zeros((3,3))
        columns=[project(np.zeros((4,4)),basis(i) if i<5 else zero,
                         zero if i<5 else basis(i-5),v) for i in range(10)]
        ranks=[int(np.linalg.matrix_rank(np.array(columns)[:,:k].reshape(10,-1),tol=1e-10))
               for k in range(1,4)]
        assert ranks==[5,9,10]
        errors=[]
        heldout=[]
        def sym(n):
            a=rng.normal(size=(n,n))
            return (a+a.T)/2
        for _ in range(100):
            Ric,E,B=sym(4),tf(sym(3)),tf(sym(3))
            obs=project(Ric,E,B,v)
            recovered=invert(*obs,v)
            pred=build(Ric,obs[0],recovered)
            truth=build(Ric,E,B)
            errors.append(np.max(abs(pred-truth)))
            # Withhold a fourth frame moving along z at the opposite speed.
            extra=frame(2,-v)
            heldout.append(np.max(abs(angular(pred,Ric,extra)-angular(truth,Ric,extra))))
        assert max(errors)<1e-11
        assert max(heldout)<1e-11
        rows.append([v,*ranks,len(errors),f'{max(errors):.6g}',f'{max(heldout):.6g}'])
    with (HERE/'tidal.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['speed','rest_rank','rest_x_rank','rest_x_y_rank','trials','max_curvature_error','fourth_frame_electric_error'])
        out.writerows(rows)
    print(rows)
if __name__=='__main__':
    main()
