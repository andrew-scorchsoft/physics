"""Independent numerical check of P39. OpenAI Codex, 29 December 2026.
The first pass used FREEZE.md alone. The sign-grouped check was added after
comparison to make the hidden-record convention explicit. All cycles wrap."""
import numpy as np
from itertools import product
from scipy.linalg import polar
from collections import defaultdict

err=defaultdict(float)
tol=1e-9
def record(label,value):
    assert np.isfinite(value)
    err[label]=max(err[label],float(value))
    if value>tol:
        print('FAIL',label,value)
def match(label,a,b):
    record(label,np.max(abs(a-b)))
def dag(v):
    return v.conj().swapaxes(-1,-2)
def trnorm(a):
    return np.linalg.svdvals(a).sum()
def cycle(d):
    return [(i,(i+1)%d) for i in range(d)]

# Resolve the Hermitian part of a twisted permutation in the path basis.
def spec(d,t,alpha):
    shift=np.roll(np.eye(d),1,axis=1)*np.exp(1j*alpha/d)
    C=(shift+dag(shift))/2
    c,U=np.linalg.eigh(C)
    y=np.sqrt(c*c + t/2 + np.sqrt(t*t/4+2*t*c*c))
    b=np.mean((1/(y-c)+1/(y+c))/2)
    Y=(U*y)@dag(U)
    return C,Y,b,y.mean()+t*b
def binary(d,t):
    C,Y,b,dual=spec(d,t,np.pi*(d%4==0))
    E=np.eye(d)
    effects=[]
    for s in [-1,1]:
        D=Y-s*C
        vectors=np.linalg.solve(D,E)
        effects.append([])
        for g in range(d):
            v=vectors[:,g]
            effect=(t/2)*np.outer(v,v.conj())
            effects[-1].append(effect)
            record('binary primal PSD',-np.linalg.eigvalsh(effect).min())
            slack=D-np.outer(E[g],E[g])/b
            record('binary dual PSD',-np.linalg.eigvalsh(slack).min())
    effects=np.array(effects)
    match('binary completeness',effects.sum((0,1)),E)
    scores=effects.sum(axis=0)[np.arange(d),np.arange(d),np.arange(d)].real
    match('binary success',scores,t*b*b)
    v=np.array([np.abs(effects.sum(axis=1)[:,i,j]).sum() for i,j in cycle(d)])
    match('binary visibility',v,np.trace(Y)/d-t*b)
    for j in range(31):
        record('binary twist',spec(d,t,2*np.pi*j/31)[-1]-dual)
    print('binary',d,t,scores.min(),v.min())

# Construct the returned joint message and memory explicitly. Use FFT
# for the scalar circular convolution. Retain m, trace a and g.
def hybrid(d,M,q,z):
    K=M*q*q
    lengths=np.array([len(a) for a in np.array_split(np.arange(d//q),M*q)])
    R=np.zeros((M,q,d,d,q),complex)
    low=0
    for idx,h in enumerate(lengths):
        m,a=divmod(idx,q)
        x=np.full(d,z/(M*q))
        x[low:low+h]+=q*(1-z)
        low+=h
        r=np.fft.ifft(np.sqrt(x))
        for i in range(d):
            w=np.fft.ifft(np.eye(q)[(-a-i)%q],norm='ortho').conj()
            R[m,a,:,i]=np.outer(r[(i-np.arange(d))%d],w)
    A=R.transpose(0,1,2,4,3).reshape(-1,d)
    match('hybrid completeness',dag(A)@A,np.eye(d))
    scores=np.sum(abs(R[:,:,np.arange(d),np.arange(d)])**2,axis=(0,1,3))
    if d%K==0:
        u=z*(1-1/K)
        expected=(np.sqrt((1-u)/K)+np.sqrt((1-1/K)*u))**2
        v0=K*np.sin(np.pi/K)/(d*np.sin(np.pi/d))
        vis=v0*(1-z)
    else:
        expected=q*sum(lengths**2)/d**2
        vis=q*sum(np.sin(np.pi*lengths/d))/(d*np.sin(np.pi/d))
    match('hybrid success',scores,expected)
    edge_scores=[]
    for i,j in cycle(d):
        total=np.zeros((2,3))
        val=0.
        for m in range(M):
            # Stack path-output columns in rows; Gram is the unnormalised
            # path-memory state with the discarded labels traced out.
            B=R[m][:,:,[i,j],:].reshape(-1,2*q).T
            G=B@dag(B)
            cross=G[:q,q:]
            val+=trnorm(cross)
            U,_=polar(cross)
            H=np.zeros_like(G)
            H[:q,q:]=U
            H[q:,:q]=dag(U)
            match('hybrid signed port squared',H@H,np.eye(2*q))
            for k,phase in enumerate([1,-1]):
                P=np.diag(np.repeat([1,phase],q))
                coherent=P@G@P/d
                dephased=coherent.copy()
                dephased[:q,q:]=dephased[q:,:q]=0
                mixed=0.8*coherent+0.2*dephased
                for l,state in enumerate((coherent,dephased,mixed)):
                    total[k,l]+=np.trace(state@H).real
        edge_scores.append(val)
        match('hybrid ports',total,np.outer([1,-1],[1.,0.,0.8])*(2*vis/d))
        if d%K==0:
            record('hybrid bound',val-v0+u*np.sin(np.pi/K)*np.tan(np.pi/(2*d)))
    match('hybrid visibility',np.array(edge_scores),vis)
    print('hybrid',d,M,q,z,scores.min(),min(edge_scores))
def five():
    e=np.eye(6)
    cols=np.array([(e[0]+e[5])/np.sqrt(2),e[3],e[1],-e[4],e[2]])
    states=np.fft.ifft(cols,axis=0,norm='ortho')
    match('five isometry',states@dag(states),np.eye(5))
    qubits=states.reshape(5,2,3)
    v=[trnorm(qubits[i]@dag(qubits[j])) for i,j in cycle(5)]
    match('five visibility',np.array(v),(2+2*np.sqrt(2)*np.cos(np.pi/5))/5)
    mid=(2+abs(2+np.exp(2j*np.pi/5)))/5
    hi=(3+2*np.cos(np.pi/5))/5
    assert max(v)<mid<hi
    print('five',min(v),mid,hi)

def repeat(d,e,n,copied):
    rows=[]
    readers=[]
    for endpoints in cycle(d):
        for answers in product(endpoints,repeat=n):
            if copied and len(set(answers))>1:
                continue
            if copied:
                reports=answers[:1]
            else:
                reports=answers
            weights=[np.prod([1-e if x==p else e for x in reports])/2 for p in endpoints]
            for sign in [1.,-1.]:
                row=np.zeros(d)
                row[list(endpoints)]=np.sqrt(weights)/np.sqrt(2)*[1.,sign]
                rows.append(row)
                readers.append(answers)
    F=np.array(rows)
    match('reports completeness',F.T@F,np.eye(d))
    for i in range(d):
        wrong=(np.array(readers)!=i).T@(F[:,i]**2)
        match('reports error',wrong,e)
    v=[np.sum(abs(F[:,i]*F[:,j])) for i,j in cycle(d)]
    # Cross-check after comparison. Each edge has products of one sign
    # in each port, so moving the modulus outside each sum gives the same v.
    grouped=F.reshape(-1,2,d)
    blind=np.array([np.abs((grouped[:,:,i]*grouped[:,:,j]).sum(axis=0)).sum() for i,j in cycle(d)])
    match('reports grouped by sign',blind,v)
    expected=(2*np.sqrt(e*(1-e)))**(1 if copied else n)/2
    match('reports visibility',np.array(v),expected)
    print('repeat',d,e,n,copied,min(v))

for d,t in product([8,4,6,10,12,14],[1/16,1,16]):
    binary(d,t)
for dims in [(8,2,1),(8,4,1),(8,1,2),(12,1,2),(12,3,1),(18,1,3),(16,2,2)]:
    for z in (0.,0.25,1.):
        hybrid(*dims,z)
for dims in [(10,1,2),(14,2,2),(7,3,1)]:
    hybrid(*dims,0.)
five()
for args in product([5,8],[0.1,0.25],[1,2,4],[False,True]):
    repeat(*args)
for k,v in err.items():
    print(k,v)
assert max(err.values())<=tol
