"""Referee tests of the classical claim. Each example is stated in full.
S1  literal claim fails: state-dependent lapse   X_x = N(T_{x+1}) d/dT_x
S2  literal claim fails with closure on Y only:   X_x = d/dT_x + R_{x+1} d/dR_x, Y_x = d/dR_x
S3  repaired claim survives: interacting example with a state-dependent lapse, record read at fixed clocks
S4  2r is sharp
S5  clocks moved by a neighbour too: relational signal at any distance
S6  far data decides whether the near evolution blows up
S7  graph held in the state: a signal between sites that start out disconnected
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
def br(U,V,z):
    return [sp.simplify(sum(U[j]*sp.diff(V[i],z[j])-V[j]*sp.diff(U[i],z[j]) for j in range(len(z)))) for i in range(len(z))]

print("S1 closure (3 sites):")
T=sp.symbols('T0:4'); N=[1+sp.Rational(1,2)*sp.sin(T[i+1]) for i in range(3)]
X=[[N[i] if j==i else 0 for j in range(4)] for i in range(3)]
for a in range(3):
    for b in range(a):
        B=br(X[a],X[b],T); rest=[B[j] for j in range(4) if j not in(a,b)]
        assert all(v==0 for v in rest)      # bracket lies in span(X_a,X_b), N>0
print("   every bracket is a combination of X_a, X_b: closes")
def lapse(T0,s): 
    f=lambda s,y: np.append(1+.5*np.sin(y[1:]),1.0)
    return solve_ivp(f,(0,s),T0,rtol=1e-12,atol=1e-13).y[:,-1]
L=9; a=np.zeros(L); b=a.copy(); b[8]=1.0
for s in (2,5,10,20): print(f"   s={s:2d}  change in T_0 from changing T_8 (distance 8, r=1): {lapse(b,s)[0]-lapse(a,s)[0]:+.3e}")

print("S2 closure on Y only, [X,X]=Y combination; dR_x/ds=R_{x+1}, so R_0(s) = sum R_n s^n/n!")
R=sp.symbols('R0:4'); t=sp.symbols('t0:3'); z=list(t)+list(R)
Xs=[[1 if j==i else 0 for j in range(3)]+[R[i+1] if j==i else 0 for j in range(4)] for i in range(3)]
B=br(Xs[0],Xs[1],z); print("   [X_0,X_1] components:",B," (only R_0: multiple of Y_0). far record R_8 enters R_0 with weight s^8/8!")

print("S3 interacting, state-dependent lapse, read at fixed clocks")
# records T_x, spin (phi_x, m_x). Z_x = d/dT_x + flow of h_x = m_x m_{x+1} + 0.3 cos(T_x) m_x^2 ; X_x=N_x Z_x, N_x=1+.5 sin(phi_{x+1}+T_{x+1})
def rhs(s,y,stop):
    T,p,m=y.reshape(3,-1); n=len(T); Nn=np.ones(n); Nn[:-1]+=.5*np.sin(p[1:]+T[1:]); 
    Nn=Nn*(stop-T)                     # state-dependent lapse that lands every clock on 'stop'
    dp=np.zeros(n); dp+=Nn*.6*np.cos(T)*m; dp[:-1]+=Nn[:-1]*m[1:]; dp[1:]+=Nn[:-1]*m[:-1]
    return np.concatenate([Nn,dp,0*m])
rng=np.random.default_rng(1); y=rng.normal(size=(3,9)); y[0]=0
def run(y,S): return solve_ivp(rhs,(0,S),y.ravel(),args=(3.0,),rtol=1e-11,atol=1e-12).y[:,-1].reshape(3,-1)
y2=y.copy(); y2[1:,4:]+=rng.normal(size=(2,5)); y3=y.copy(); y3[2,1]+=.5
u,v,w=run(y,60),run(y2,60),run(y3,60)
print(f"   all clocks at 3: |phi_0 change| far data altered {abs(u[1,0]-v[1,0]):.1e}, neighbour altered {abs(u[1,0]-w[1,0]):.2f}")
u,v=run(y,.4),run(y2,.4)
print(f"   same parameter time s=0.4 instead: far data altered {abs(u[1,0]-v[1,0]):.1e} (T_0 differs {abs(u[0,0]-v[0,0]):.1e})")

print("S4 X_x = d/dT_x + b_{x+r} d/da_{x-r}: all commute, and a_k(T)=a_k+T_{k+r} b_{k+2r}. So 2r is reached.")

print("S5 X_x = d/dU_x + b_x d/dU_{x+1} + d/da_x + d/da_{x-1}/2, b constant records: all commute, no own record")
def rel(b,U):   # solve for advances s given clock readings U, return a_k at last site but one
    n=len(U); K=np.eye(n)+np.diag(b[:-1],1); s=np.linalg.solve(K.T,U); return s[-2]+.5*s[-1]
n=12; b=np.full(n,.9); b2=b.copy(); b2[0]=.5
print(f"   at the same readings U=1, a_k changes by {rel(b2,np.ones(n))-rel(b,np.ones(n)):+.3f} when b is changed 10 sites away")

print("S6 Z_a=d/dT_a + w^2 d/dw + d/dq_k,  Z_b=d/dT_b - B w^2 d/dw: commute")
q,w_,Ta,Tb,Bb=sp.symbols('q w Ta Tb B'); zz=[q,w_,Ta,Tb,Bb]
print("   bracket",br([1,w_**2,1,0,0],[0,-Bb*w_**2,0,1,0],zz),"; w=1/(1-T_a+B T_b): with equal clocks it blows up at T=1 for B=0, at 1/(1-B) for 0<B<1, never for B>=1")

print("S7 movers with contact interaction, link present only while |xi_1-xi_2|<1")
# xi_1 -> +1 per T1, xi_2 -> -1 per T2; q_1 gains f(xi_2-xi_1) * b_2 from either advance; f a bump supported in (-1,1)
f=sp.Function('f'); x1,x2,q1,b2_,t1,t2=sp.symbols('x1 x2 q1 b2 t1 t2'); z=[x1,x2,q1,b2_,t1,t2]
print("   bracket",br([1,0,f(x2-x1)*b2_,0,1,0],[0,-1,f(x2-x1)*b2_,0,0,1],z)," q_1 gains b_2*int f once they have passed")
