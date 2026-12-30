"""Supporting checks: (1) d^J_{ll}(theta) vs J0, uniform in J; (2) s-u crossing of helicity amplitudes on the dRGT tree;
(3) exact rational certificate at |t|=64; (4) how much accuracy an argument confined to -Q^2<t<=0 would need (two-constants estimate)."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, sympy as sp; from scipy.special import eval_jacobi,j0
print("(1) max over J of |d^J_{ll}-J0((J+1/2)theta)| * s0/q^2, q=8")
for s0 in(1e3,1e4,1e5):
    q=8.;z=1-2*q*q/(s0-4);th=np.arccos(z);out=[]
    for l in range(5):
        J=np.arange(l,int(60/th));d=((1+z)/2)**l*eval_jacobi(J-l,0,2*l,z);out.append(np.abs(d-j0((J+.5)*th)).max()*s0/q**2)
    print("  s0=%g:"%s0,"l=0..4:",np.round(out,3))
import ref_amp as R
print("(2) M_{l1 l2}(u,t)/M_{l1,-l2}(s,t)-1 at t=-64, times s/8, c3=.19,d5=-.025")
a3,a4=3-6*.19,-24*.19+48*.025+6
for s in(1e4,1e5,1e6):
    s=s*np.exp(.3j);print("  |s|=%g"%abs(s),{h:round(abs(R.amp(4-s+64,-64.,h[0],h[1],a3,a4)/R.amp(s,-64.,h[0],-h[1],a3,a4)-1)*abs(s)/8,2) for h in((0,0),(0,1),(1,1),(0,2),(2,2))})
print("(3) |t|=64, J0>=-k with k=.4028: U00+w2*L0+ +(5/2)L++ , w2 fixed by d5 cancelling")
c,d=sp.symbols('c d');r=sp.Rational;T=64;k=r(4028,10000)
A={'00':lambda t:4*(1-3*c)**2/(1-t)+(-r(22,9)+r(68,3)*c-40*c**2+r(32,3)*d)+t*(1-4*c+36*c**2+64*d)/6,
   '0+':lambda t:(r(5,2)-r(27,2)*c+18*c**2)/(1-t)+(-r(29,48)+7*c-9*c**2+8*d)+t*(1+24*c+144*c**2+384*d)/96,
   '++':lambda t:(r(5,4)-3*c)**2/(1-t)+(-r(11,16)+r(15,2)*c-12*c**2+6*d)+t*r(9,64)*(1-4*c)**2}
U=sp.expand(A['00'](0)-A['00'](-T));L1=sp.expand(k*A['0+'](0)+A['0+'](-T));L2=sp.expand(k*A['++'](0)+A['++'](-T))
w2=-(U.coeff(d)+r(5,2)*L2.coeff(d))/L1.coeff(d);S=sp.expand(U+w2*L1+r(5,2)*L2)
print("  w2 = %.5f, sum = %.4f %+.4f c3 %+.4f c3^2, d5 coefficient %s, maximum over c3 = %.4f"%(w2,S.subs({c:0,d:0}),S.coeff(c,1).subs(d,0),S.coeff(c,2),S.coeff(d),S.coeff(c,0).subs(d,0)-S.coeff(c,1).subs(d,0)**2/4/S.coeff(c,2)))
print("(4) harmonic measure w(q) of the known interval |Re q|<Q in the strip |Im q|<2; needed accuracy ~ (v/3)^(1/w), v=.003 at q=6.32, .22 at q=8")
import scipy.sparse as ss; from scipy.sparse.linalg import spsolve
def omega(Q,xs,h=.05,X=16.):
    nx=int(X/h)+1;ny=int(2/h)+1;I=lambda i,j:i*ny+j;rows=[];rhs=np.zeros(nx*ny)
    for i in range(nx):
        for j in range(ny):
            n=I(i,j)
            if j==ny-1 or i==nx-1: rows.append((n,n,1.));continue
            if j==0 and i*h<=Q+1e-9: rows.append((n,n,1.));rhs[n]=1;continue
            rows.append((n,n,-4.));rows+=[(n,I(i+1,j),1.),(n,I(abs(i-1),j),1.),(n,I(i,j+1),1.),(n,I(i,abs(j-1)),1.)]
    a=np.array(rows);u=spsolve(ss.csr_matrix((a[:,2],(a[:,0].astype(int),a[:,1].astype(int)))),rhs);return [u[I(int(round(x/h)),0)] for x in xs]
for T0 in(4,8,28):
    w=omega(T0**.5,(6.3,8.));print("  window |t|<%d: w=%.4f,%.4f -> log10(accuracy) ~ %.0f or %.0f"%(T0,w[0],w[1],np.log10(.001)/w[0],np.log10(.073)/w[1]))
