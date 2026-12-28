# symbolic Einstein-Maxwell-DeTurck residual for ds2=-e^{2nu}dt2+e^{2sig}dphi2+e^{2c}H_AB dx dx ; generates eom.py
import sympy as sp
F=['n','t','H1','H2','H3','P']        # nu-nubar, sigma-sigbar, H11,H12,H22, gauge
J=['','_1','_2','_11','_12','_22']
f={k:[sp.Symbol(k+j) for j in J] for k in F}
R=['c','nb','sb','al','la']           # ref jets: log conf factor, nubar, sigbar, alpha=ln(A prefactor), la=ln(Z)
r={k:[sp.Symbol(k+j) for j in J] for k in R}
e2c,Z=sp.symbols('e2c Z')
ix={(0,):1,(1,):2,(0,0):3,(0,1):4,(1,0):4,(1,1):5}
allj={**f,**r}
def D(ex,A):   # total derivative of expression containing jets up to first order
    out=0
    for k,v in allj.items():
        for o in (0,1,2):
            d=sp.diff(ex,v[o])
            if d!=0:
                out+=d*v[{0:ix[(A,)],1:ix[tuple(sorted((0,A)))],2:ix[tuple(sorted((1,A)))]}[o]]
    out+=sp.diff(ex,Z)*Z*r['la'][1+A]
    return out
d=lambda s,A:s[1+A]
H=sp.Matrix([[f['H1'][0],f['H2'][0]],[f['H2'][0],f['H3'][0]]])
det=H.det(); Hi=sp.Matrix([[H[1,1],-H[0,1]],[-H[0,1],H[0,0]]])/det
Hj=[[f['H1'],f['H2']],[f['H2'],f['H3']]]
dH=lambda A,B,C:Hj[A][B][1+C]
Gam=[[[sum(Hi[A,E]*(dH(E,B,C)+dH(E,C,B)-dH(B,C,E)) for E in (0,1))/2 for C in (0,1)] for B in (0,1)] for A in (0,1)]
# Ricci of H: R_BC = d_A G^A_BC - d_C G^A_AB + GG-GG ; K = R/2
def Ric(B,C):
    return sum(D(Gam[A][B][C],A)-D(Gam[A][A][B],C)+sum(Gam[A][A][E]*Gam[E][B][C]-Gam[A][C][E]*Gam[E][A][B] for E in (0,1)) for A in (0,1))
K=sum(Hi[B,C]*Ric(B,C) for B in (0,1) for C in (0,1))/2
n,t=f['n'],f['t']; c,nb,sb,al,la=[r[k] for k in R]
nu=[None]+[n[i]+nb[i] for i in range(1,6)]; si=[None]+[t[i]+sb[i] for i in range(1,6)]
def hess(g,A,B): return g[ix[tuple(sorted((A,B)))]]-sum(Gam[E][A][B]*g[1+E] for E in (0,1))
def lap(g): return sum(Hi[A,B]*hess(g,A,B) for A in (0,1) for B in (0,1))
def dot(a,b): return sum(Hi[A,B]*a[1+A]*b[1+B] for A in (0,1) for B in (0,1))
def hessg(g,A,B): return hess(g,A,B)-c[1+A]*g[1+B]-c[1+B]*g[1+A]+H[A,B]*dot(c,g)
E=[sp.exp(-n[0])*Z*(f['P'][1+A]+f['P'][0]*al[1+A]) for A in (0,1)]
E2=sum(Hi[A,B]*E[A]*E[B] for A in (0,1) for B in (0,1))
Xi=[sum(Hi[B,C]*Gam[A][B][C] for B in (0,1) for C in (0,1))-2*sum(Hi[A,C]*c[1+C] for C in (0,1))+(Hi[0,0]+Hi[1,1])*c[1+A]
   -sum(Hi[A,B]*(nu[1+B]+si[1+B]) for B in (0,1))+sp.exp(-2*n[0])*nb[1+A]+sp.exp(-2*t[0])*sb[1+A] for A in (0,1)]
ns=[None]+[nu[i]+si[i] for i in range(1,6)]
eq=[]
eq.append(lap(nu)+dot(nu,ns)+sum(Xi[A]*nu[1+A] for A in (0,1))-3*e2c-E2)
eq.append(-(lap(si)+dot(si,ns))-sum(Xi[A]*si[1+A] for A in (0,1))+3*e2c-E2)
lapc=lap(c)
def dX(A,C): return D(Xi[C],A)
for A,B in ((0,0),(0,1),(1,1)):
    lie=sum(Xi[C]*dH(A,B,C) for C in (0,1))+2*sum(Xi[C]*c[1+C] for C in (0,1))*H[A,B]
    for a,b in ((A,B),(B,A)): lie+=sum(H[C,b]*(dX(a,C)-2*c[1+a]*Xi[C]) for C in (0,1))
    eq.append((K-lapc)*H[A,B]-hessg(nu,A,B)-nu[1+A]*nu[1+B]-hessg(si,A,B)-si[1+A]*si[1+B]+(3*e2c-E2)*H[A,B]+2*E[A]*E[B]-lie/2)
# D() of E: exp(-n)Z..., al has jets
divE=sum(Hi[A,B]*(D(E[A],B)-sum(Gam[C][A][B]*E[C] for C in (0,1))) for A in (0,1) for B in (0,1))+sum(Hi[A,B]*E[A]*si[1+B] for A in (0,1) for B in (0,1))
eq.append(divE)
unk=[s for k in F for s in f[k]]
inp=unk+[s for k in R for s in r[k][1:]]+[e2c,Z]
xi2=sum(H[A,B]*Xi[A]*Xi[B] for A in (0,1) for B in (0,1))/e2c
flux=[sp.exp(t[0])*sp.sqrt(det)*sum(Hi[0,B]*E[B] for B in (0,1))]
def emit(name,ex,fh):
    rep,red=sp.cse(ex,optimizations='basic')
    fh.write(f'def {name}({",".join(map(str,inp))}):\n')
    for a,b in rep: fh.write(f'    {a}={sp.pycode(b).replace("math.","np.")}\n')
    fh.write('    return ['+',\n      '.join(sp.pycode(x).replace("math.","np.") for x in red)+']\n\n')
with open('eom.py','w') as fh:
    fh.write('import numpy as np\n')
    emit('res',eq,fh); emit('aux',[xi2]+flux,fh)
    # Jacobian by reverse chain: diff after cse to keep it small
    import time; T=time.time()
    jac=[sp.diff(e,u) for e in eq for u in unk]; print(time.time()-T)
    emit('jac',jac,fh)
    emit('jflux',[sp.diff(flux[0],u) for u in unk],fh)
print('done',time.time()-T)
