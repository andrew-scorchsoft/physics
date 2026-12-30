"""Are the modes (found from the 11D equations alone) orthogonal in N = h.h + (tr h)^2/3 + c.c/3, the claimed kinetic form? """
import sys,flag; from flag import *
s1,s2={'p1':(2.8773649848,6.6533141223),'worst':(3.2017,1.3986)}[sys.argv[1]]; flag.GUESS=s2
p,cost,(met,L,G)=solve(s1); bg=background(sp,met,L,G); f=lambda x: linear(matrix(sp,bg,md,L,2+(4+x+0j)**.5),2+(4+x+0j)**.5)
P,Q=f(1.),f(3.); R1=(Q-P)/2; R0=P-R1; w,_=spectrum(sp,bg,md,L)
gi=np.linalg.inv(met); V=[]; phi=[]
for x in w.real:
    v=svd(R0+x*R1,full_matrices=False)[2][-1].conj(); v=v*np.exp(-1j*np.angle(v[np.argmax(abs(v))])); assert abs(v.imag).max()<1e-7; V.append(v.real)
V=np.array(V).T; Hs=np.array(md['h']);Cs=np.array(md['c']);Ys=np.array(md['Y'])
def N(a3,c3):
    h=np.tensordot(V[:12],Hs,axes=(0,0)); t=np.einsum('iabA,ab->iA',h,gi); c=np.tensordot(V[12:28],Cs,axes=(0,0))
    s=np.tensordot(V[28:],Ys,axes=(0,0)); print('h_munu = -(1/3) g tr h: residual',abs(s/L**2+t/3).max())
    return np.einsum('iabA,jcdA,ac,bd->ij',h,h,gi,gi)+a3*t@t.T+c3*np.einsum('iabcA,jdefA,ad,be,cf->ij',c,c,gi,gi,gi,optimize=True)
for a3,c3 in ((1/3,1/3),(1/3,1/6),(0,1/3)):
    K=N(a3,c3); d=np.sqrt(abs(np.diag(K))); O=K/np.outer(d,d)-np.eye(len(d)); gap=abs(np.subtract.outer(w.real,w.real))>1e-4
    print(sys.argv[1],f'coefficients of (tr h)^2, c^2 = {a3:.3f},{c3:.3f}: largest overlap of different modes {abs(O*gap).max():.1e}; norms positive {np.all(np.diag(K)>0)}')
