from track import *
def qcrit(g,U,De=8.,nev=3):
    """charges q for which a static normalisable scalar perturbation exists on the bare hovering hole (regular at the hole, zero at the boundary)"""
    sv=(g.q,g.De); g.De=De; g.setP(); V=U.copy(); V[...,6]=0; ny,nt=g.ny,g.nt; J=g.jets2(V); v=np.moveaxis(J[:,:-1],3,1).reshape(6,nf,-1).astype(complex)
    def blk(q):
        out=np.zeros((6,v.shape[2]))
        for k in range(6): v[k,6]+=1e-30j; out[k]=eqsG(g.P,v,q,De,g.ref)[0][6].imag/1e-30; v[k,6]-=1e-30j
        return out.reshape(6,ny-1,nt)
    g.F(V); c0=blk(0.); M=-(blk(1.)-c0)[0]; N=(ny-1)*nt; A=np.zeros((N,N)); E=np.eye(nt)
    for i in range(ny-1):
        lo,hi,w1,w2=g.st[i]; C=c0[:,i]
        for b in range(lo,min(hi,ny-2)+1):
            B=w1[b-lo]*(C[1][:,None]*E+C[4][:,None]*g.DC)+w2[b-lo]*C[3][:,None]*E
            if b==i: B=B+C[0][:,None]*E+C[2][:,None]*g.DC+C[5][:,None]*g.DCC
            A[i*nt:i*nt+nt,b*nt:b*nt+nt]=B
    X=np.linalg.solve(A,np.diag(M.ravel())); g.q,g.De=sv; g.setP()
    w,vec=np.linalg.eig(X); o=np.argsort(-w.real); q=1/np.sqrt(np.maximum(w.real[o[:nev]],1e-12)); m=vec[:,o[0]].real.reshape(ny-1,nt); return q,m/m.flat[np.abs(m).argmax()]
if __name__=='__main__':
    for f in sys.argv[1:]:
        g,U=load(f); d=g.info(U); r=[]
        for De in (6.,8.,10.):
            q,m=qcrit(g,U,De); r.append('D%g: %s'%(De,np.array2string(q/De,precision=4)))
            if De==8: pk=(m[0].mean(),)
        print(f,'a %.4f T %.5f rp %.4f Q %.4f'%(d['a'],d['T'],d['rp'],d['Q']),' q_crit/q_W ',' '.join(r),' mode at horizon/peak %.3f'%pk,flush=True)
