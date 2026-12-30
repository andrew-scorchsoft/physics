"""Singlet sector from the same code (trivial rep) versus reduction potentials:
 V3: dark.tex's 3 metric scalars; V4: the same plus the invariant axion c_3 = chi*psitilde (dark.tex omits it)."""
from analyse import *
def pot(a):
    b=BG(*a); A0=b.A
    p=[b.fl[0]*A0[1]*A0[2]/A0[0],b.fl[1]*A0[0]*A0[2]/A0[1],b.fl[2]*A0[0]*A0[1]/A0[2]]   # flux along e_bbcc planes, closed combination; sum below
    # d psitilde = 4(j1j2+j1j3+j2j3); *_6 j1=-(..)j2j3 with j2=-l34 -> signs: G = sum_a sgn*p_a j_b j_c ; all three signs equal, so chi shifts p_a uniformly
    def V(s1,s2,R,ch):
        s1,s2,R=[mp.e**t for t in (s1,s2,R)]; A=[R*R/s1,R*R/s2,R*R]; q=[pp+4*ch for pp in p]
        R6=2*sum(x2(A)[1]); G2=(q[0]/A[1]/A[2])**2+(q[1]/A[0]/A[2])**2+(q[2]/A[0]/A[1])**2
        return (-R6+G2/2)*(A[0]*A[1]*A[2])**(-mp.mpf(2)/3)
    x0=[mp.log(a[0]),mp.log(a[1]),mp.mpf(0),mp.mpf(0)]; n=4
    gr=max(abs(mp.diff(V,x0,tuple(int(i==k) for i in range(n)))) for k in range(n))
    H=mp.matrix(n,n)
    for i in range(n):
        for j in range(n):
            o=[0]*n;o[i]+=1;o[j]+=1; H[i,j]=mp.diff(V,x0,tuple(o))
    LE2=-12/V(*x0); vol=mp.mpf(A0[0]*A0[1]*A0[2])
    g=mp.zeros(4); g3=mp.matrix([[5,2,-18],[2,5,-18],[-18,-18,108]])/3
    for i in range(3):
        for j in range(3): g[i,j]=g3[i,j]
    g[3,3]=4/vol                        # |psitilde|^2 = 4/(a1 a2 a3)^2 ; L=-1/2 |psitilde|^2 (d chi)^2
    M4=np.linalg.eigvals(np.array((mp.inverse(g)*H*LE2).tolist(),dtype=float)); M3=np.linalg.eigvals(np.array((mp.inverse(g3)*H[:3,:3]*LE2).tolist(),dtype=float))
    return gr,np.sort(M3.real),np.sort(M4.real)
if __name__=="__main__":
  np.set_printoptions(linewidth=150,precision=8,suppress=True)
  f=lambda s2,g:(mp.findroot(lambda x:S(x,s2),g),mp.mpf(s2))
  P={'ke':(2,2),'im':(4,4),'p1':(mp.mpf('2.87736'),mp.findroot(lambda y:S(mp.mpf('2.87736'),y),6.65334)),'p2':(mp.mpf('3.55091'),mp.findroot(lambda y:S(mp.mpf('3.55091'),y),6.345682)),'tri':f(1.5,2.848),'boo':f(3,8.348)}
  for nm in P:
    gr,w3,w4=pot(P[nm]); b=BG(*P[nm],rho=np.zeros((8,1,1))); m=Modes(b); sp=m.spectrum(); m.coE=m.fit(trrev=False)
    # 11D restricted by hand to c=0 metric scalars (drop c equations) -> should give V3
    print(nm,'grad %.1e'%gr,'\n   V3 (dark.tex):',w3,'\n   V4 (with chi):',w4,'\n   11D singlets  :',np.array(sorted({round(z.real,8) for z,_,_ in sp})),'N=%d gauge=%d'%(m.N,m.Gau.shape[1]))
