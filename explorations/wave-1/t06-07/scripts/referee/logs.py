"""Coefficient of rho^(l+1) log(rho) in a tide that starts as rho^(l-1), over the FULL extremal RN
background (needs two orders of the near-horizon expansion), for every operator whose exponent
shifts can cancel.  Then: which coupling combinations survive both tests?"""
import sys, numpy as np, pickle
from lin import *
from shifts import frame, shift
def svdnull(A,tol=1e-7):
    U,s,V=np.linalg.svd(A); r=(s>tol*max(1,s[0])).sum(); return V[r:].conj().T,s
def logs(l,al,want,bg):
    g=l-1; NR,NL,B=frame(l,al,g); NR2,NL2,B2=frame(l,al,g+2)
    V=np.linalg.svd(B)[2]; R=NR@V[:2].T; U2=np.linalg.svd(B2)[0]; L=NL2@U2[:,:2]
    m={(k,n):M0(l,al,g+k,n-k) for n in range(3) for k in range(n+1)}
    chk=0; h=[R]
    for n in (1,2):
        x,r=solve(m[(n,n)],-sum(m[(k,n)]@h[k] for k in range(n)),''); chk=max(chk,r); h.append(x)
    ob={}; e1=0
    mm={(k,n):M1op(l,al,g+k,n-k,want) for n in range(3) for k in range(n+1)}
    for op in want:
        u=bg[op][0]; m1={}
        for (k,n) in m:
            uu=u[:n-k+1]; a=M1back(l,al,g+k,n-k,[q.real for q in uu]); b=M1back(l,al,g+k,n-k,[q.imag for q in uu])
            m1[(k,n)]=mm[(k,n)][op]+a+1j*b
        src=lambda n,hp: -sum(m1[(k,n)]@h[k] for k in range(n+1))-sum(m[(k,n)]@hp[k] for k in range(n))
        p=np.linalg.pinv
        h0=p(m[(0,0)],rcond=1e-9)@src(0,[]); rh=src(1,[h0]); h1=p(m[(1,1)],rcond=1e-9)@rh
        ob[op]=L.T@src(2,[h0,h1])
    return ob,chk
if __name__=='__main__':
    np.set_printoptions(precision=6,suppress=True,linewidth=170)
    fam={4:['S2'],0:['SSb'],2:['FWF'],6:['S3'],12:['S2Sb','SWW','FWWF','SWbWb','N'],10:['W3','SbFWF','dSdSb'],14:['SFWF','dS2F4']}
    names={4:'4-der weight 4',0:'4-der weight 0',2:'4-der weight 2',6:'6-der weight 6',12:'6-der weight 2',10:'6-der weight 0',14:'6-der weight 4'}
    want=sum(fam.values(),[]); al=0.; bg=corrected_background(al,want)
    LS=(2,3,4,5); G={}; O={}
    for l in LS:
        O[l],c=logs(l,al,want,bg); print('l',l,'RN itself has no log: residual %.1e'%c)
        G[l]=[shift(l,al,g,want,bg) for g in (l-1,l+1)]
    G[1]=[shift(1,al,2,want,bg)]
    for op in want: print(op,'log matrix l=2:',np.round(O[2][op],6).tolist())
    for w,f in fam.items():
        def rows(which):
            r=[]
            cols=[]
            for op in f:
                v=[]
                for l in which:
                    for s in G[l]: v+=list(s[op][0].ravel())
                for l in which:
                    if l>1: v+=list(O[l][op].ravel())
                cols.append(np.array(v))
            return np.array(cols).T
        # split exponent rows / log rows
        ex=np.array([np.concatenate([s[op][0].ravel() for l in G for s in G[l]]) for op in f]).T
        lo=np.array([np.concatenate([O[l][op].ravel() for l in LS]) for op in f]).T
        if w in(0,10):   # weight 0: only the real part need vanish; real couplings (Re c, Im c)
            R=lambda A: np.hstack([A.real,-A.imag]); ex,lo=R(ex),R(lo)
        N,s=svdnull(ex); 
        if N.shape[1]:
            q,s2=svdnull(lo@N,1e-6); K=N@q
        else: q=N;s2=[];K=N
        print('\n',names[w],f,'| exponent kernel dim',N.shape[1],'| after logs',K.shape[1],'sv',np.array(s2))
        for k in K.T: print('   kernel:',np.round(k/k[np.argmax(abs(k)>1e-6)],8))
