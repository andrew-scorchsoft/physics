"""Method E. Test of the analytic no-go on a clock-free chain: clocks live on links (w_x), each moved by two constraints, one constraint per site.
Base: K_x = pi_{x-1}-pi_x + phi'(w_{x-1})G_{x-1} - phi'(w_x)G_x, G_x(P_x,P_{x+1}).  It is then disguised by a local nonlinear canonical map
and by a local state-dependent mixing C = M(s)K, giving state-dependent structure functions.  No use of the disguise is made below.
Test: move far along the orbit by a long random word of the flows, carry a perturbation supported at A, and ask whether, OFF S(A),
it is equal to a gauge direction.  Control: the same with closure broken by a term in q."""
import jax, jax.numpy as jnp, numpy as np
jax.config.update("jax_enable_x64",True)
N=16; BREAK=0. # records s[x]=(w,pi,q,P)
def disguise(s):
    w,pi,q,P=s.T
    V=lambda w,q: jnp.sum(.7*jnp.sin(q[1:]-q[:-1]+w[:-1]))+jnp.sum(.35*q**2*jnp.cos(w))
    a,b=jax.grad(V,(0,1))(w,q); pi=pi+a; P=P+b
    W=lambda pi,P: jnp.sum(.6*jnp.cos(P[1:]+pi[:-1]))
    a,b=jax.grad(W,(0,1))(pi,P); return w-a,pi,q-b,P
def K(s):
    w,pi,q,P=disguise(s); G=jnp.sin(P[:-1])*P[1:]+.5*P[:-1]**2
    G=G+BREAK*jnp.sin(q[1:]-q[:-1])
    f=(.5*jnp.cos(w[:-1])+w[:-1]*.3)*G
    pl=jnp.concatenate([jnp.zeros(1),pi[:-1]+f]); pr=jnp.concatenate([pi[:-1]+f,jnp.zeros(1)]); return pl-pr   # end sites included, sum K=0
def C(s):
    k=K(s)[:-1]; w,pi,q,P=s.T
    return k*(1.2+.3*jnp.sin(q[:-1]))+.2*jnp.cos(P[:-1])*jnp.concatenate([k[1:],jnp.zeros(1)])
grad=jax.jit(jax.jacrev(C))
def ham(g): return jnp.stack([g[...,1],-g[...,0],g[...,3],-g[...,2]],-1)   # X=(dH/dpi,-dH/dw,dH/dP,-dH/dq)
def pb(s): g=jax.jacrev(C)(s); return jnp.einsum('axi,bxi->ab',g,ham(g))
def flow1(s,a,t,n=10):
    f=lambda s: ham(jax.grad(lambda s:C(s)[a])(s)); h=t/n
    def st(s,_):
        k1=f(s);k2=f(s+h/2*k1);k3=f(s+h/2*k2);k4=f(s+h*k3); return s+h/6*(k1+2*k2+2*k3+k4),None
    return jax.lax.scan(st,s,None,length=n)[0]
@jax.jit
def word(s,d,aa,tt):
    def st(c,at): 
        s,d=c; return jax.jvp(lambda s:flow1(s,at[0],at[1]),(s,),(d,)),None
    return jax.lax.scan(st,(s,d),(aa,tt))[0]
def run(brk,seed,Ls=(200,1000)):
    global BREAK,C1
    BREAK=brk; jax.clear_caches(); key=np.random.default_rng(seed); s=jnp.array(key.normal(size=(N,4))*.6)
    for _ in range(60):
        J=jax.jacrev(C)(s).reshape(N-1,-1); s=s-(jnp.linalg.pinv(J)@C(s)).reshape(N,4)
    g=np.array(jax.jacrev(C)(s)); supp=np.array([[abs(x-a)<=3 and a-2<=x for x in range(N)] for a in range(N-1)])|(np.abs(g).max(2)>1e-13)
    A=[0,1]; SA=sorted({x for a in range(N-1) if supp[a][A].any() for x in np.where(supp[a])[0]}); B=[x for x in range(N) if x not in SA]
    u,sv,vt=np.linalg.svd(g[:,A,:].reshape(N-1,-1)); nul=vt[(sv>1e-10).sum():]; d=np.zeros((N,4)); d[A]=(key.normal(size=len(nul))@nul).reshape(-1,4); d/=np.linalg.norm(d)
    print(f"closure broken by {brk}: |C| {float(abs(C(s)).max()):.0e}, |{{C,C}}| on surface {float(abs(pb(s)).max()):.1e}, supports of C_5 {[int(x) for x in np.where(supp[5])[0]]}, S(A)=0..{max(SA)}")
    aa=jnp.array(key.integers(0,N-1,max(Ls))); tt=jnp.array(key.uniform(-.5,.6,max(Ls)))
    for l in Ls:
        s1,d1=word(s,jnp.array(d),aa[:l],tt[:l]); X=np.array(ham(jax.jacrev(C)(s1)))
        off=np.array(d1)[B].ravel(); XB=X[:,B,:].reshape(N-1,-1).T; res=off-XB@np.linalg.lstsq(XB,off,rcond=1e-10)[0]
        print(f"   word {l}: moved {float(abs(s1-s).max()):.1f}, |C| {float(abs(C(s1)).max()):.0e}, perturbation off S(A) {np.linalg.norm(off):.1e}, of which NOT gauge {np.linalg.norm(res):.1e}")
if __name__=="__main__":
    print("weak only: |{C,C}| at a random point off the surface %.2f"%float(abs(pb(jnp.array(np.random.default_rng(0).normal(size=(N,4))))).max()))
    for brk,seed in ((0.,3),(0.,4),(.5,3)): run(brk,seed)
