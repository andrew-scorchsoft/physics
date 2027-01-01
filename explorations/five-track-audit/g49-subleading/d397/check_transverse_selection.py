import sympy as s
I=s.I
J=s.Matrix([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
Pp=(s.eye(4)-I*J)/2; Pm=(s.eye(4)+I*J)/2
assert Pp**2==Pp and Pm**2==Pm and Pp*Pm==s.zeros(4)
assert Pp.T==Pm and Pp.rank()==Pm.rank()==2
k1=s.Matrix([1,I,0,0]); e1=s.Matrix([0,0,1,I])
k2=s.Matrix([1,-I,0,0]); e2=s.Matrix([0,0,1,-I])
for k,e in [(k1,e1),(k2,e2)]:
    assert (k.T*k)[0]==(k.T*e)[0]==(e.T*J*k)[0]==0
    assert (k.T*Pp.T*Pp*k)[0]==(k.T*Pm.T*Pm*k)[0]==0
    assert (e.T*Pp.T*Pm*k)[0]==(e.T*Pm.T*Pp*k)[0]==0
    F=k*e.T-e*k.T
    assert F[0,1]==F[2,3] and F[0,2]==-F[1,3] and F[0,3]==F[1,2]
F1=k1*e1.T-e1*k1.T; F2=k2*e2.T-e2*k2.T
assert s.trace(F1.T*F2)!=0
assert (k1.T*J*k2)[0]==(e1.T*J*e2)[0]==-2*I
# Generic contraction decomposition, no assumption of specific fixture:
k=s.Matrix(s.symbols('k:4'));e=s.Matrix(s.symbols('e:4'))
assert s.expand((e.T*Pp.T*Pm*k)[0]-((e.T*k)[0]+I*(e.T*J*k)[0])/2)==0
assert s.expand((e.T*Pm.T*Pp*k)[0]-((e.T*k)[0]-I*(e.T*J*k)[0])/2)==0
print('U(2) invariant single-wave contractions and physical transverse pair fixture PASS')
