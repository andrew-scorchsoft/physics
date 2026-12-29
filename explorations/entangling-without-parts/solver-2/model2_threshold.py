"""Follow-up to model2.py's 'g1*=inf': is there a finite record rate on link 1 that stops entanglement?
50-digit arithmetic (mpmath) so tolerance is not the answer. 'linear': the link-2 record reads H_A+H_B only (leading order in kappa),
'full': it reads the true E2, whose dependence on A and B is nonlinear."""
import mpmath as mp
mp.mp.dps=50
f=lambda h,k:(mp.sqrt(1+2*k*h)-1)/k
def setup(k,mode):
    ab=[(0,0),(0,1),(1,0),(1,1)];E1=[f(mp.mpf(a),k) for a,b in ab];E2=[f(mp.mpf(a+b),k) for a,b in ab]
    chi=E2[3]-E2[1]-E2[2]+E2[0];R2=E2 if mode=='full' else [mp.mpf(a+b) for a,b in ab];R1=E1 if mode=='full' else [mp.mpf(a) for a,b in ab]
    return ab,R1,R2,E2,chi
def ptmin(k,g1,g2,mode,t=None):
    ab,R1,R2,E2,chi=setup(k,mode);ix={x:i for i,x in enumerate(ab)}
    K=lambda i,j:-1j*(E2[i]-E2[j])-(g1*(R1[i]-R1[j])**2+g2*(R2[i]-R2[j])**2)/2
    M=mp.matrix(4,4)
    for i,(a,b) in enumerate(ab):
        for j,(c,d) in enumerate(ab):
            x=K(ix[a,d],ix[c,b]);M[i,j]=x if t is None else mp.exp(t*x)/4
    if t is not None: return min(mp.eigh(M,eigvals_only=True))
    V=mp.matrix([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])/2
    return min(mp.eigh(V*M*V.T,eigvals_only=True))
for k in (mp.mpf('.05'),mp.mpf('.3')):
    chi=setup(k,'full')[4]
    for g2 in (mp.mpf('.1'),mp.mpf(1)):
        lo,hi=mp.mpf(0),mp.mpf(1000)
        for _ in range(60):
            m=(lo+hi)/2
            if ptmin(k,m,g2,'linear')>=-mp.mpf(10)**-40: hi=m
            else: lo=m
        gs=chi**2/g2
        print("kappa=%s g2=%s linear record: g1* g2/chi^2 = %s"%(mp.nstr(k,3),mp.nstr(g2,3),mp.nstr(hi*g2/chi**2,8)))
        for r in (.5,2,10,100,1000):
            print("   full record, g1=%g x chi^2/g2: min PT rate %s ; negativity peak over t %s"%(r,mp.nstr(ptmin(k,r*gs,g2,'full'),4),mp.nstr(max(max(-ptmin(k,r*gs,g2,'full',mp.mpf(10)**(j/mp.mpf(4))) for j in range(-12,9)),0),4)))
