from sympy import Matrix, Rational as R, simplify
from itertools import product

def coefficients(u,p,q):
    # rows c_s(inf), c_A0, derivative A0, c_u, derivative u, c_G1
    Z=[None,0,0,u,u,1]; derivative=[False,False,True,False,True,False]
    ck=[]
    for z,d in zip(Z,derivative):
        ck.append([0,0,1] if z is None else [0,1,2*z] if d else [1,z,z*z])
    def bc_col(v,deriv=0):
        out=[]
        for z,d in zip(Z,derivative):
            if z is None:out.append(0)
            elif not deriv:out.append(1/(v-z)**(2 if d else 1))
            else:out.append(-(2 if d else 1)/(v-z)**(3 if d else 2))
        return out
    def bdet(dp,dq,i):
        col=[0]*6;col[i]=1
        return Matrix([ck[j]+[bc_col(p,dp)[j],bc_col(q,dq)[j],col[j]] for j in range(6)]).det()
    # eta determinant rows xi'_s infinite, xi'_G1, xi'_u; columns eta_A0, eta_p, eta_q
    def ecol(v,d=0):return [0 if d else 1, (-2/(v-1)**3 if d else 1/(v-1)**2),(-2/(v-u)**3 if d else 1/(v-u)**2)]
    def edet(dp,dq):return Matrix.hstack(Matrix(ecol(R(0))),Matrix(ecol(p,dp)),Matrix(ecol(q,dq))).det()
    phi=((1-p)*(1-q)*(u-p)*(u-q))**4/((1-u)**4*(p-q)**4)
    lp=4/(p-1)+4/(p-u)-4/(p-q)
    lq=4/(q-1)+4/(q-u)+4/(p-q)
    def pd(dp,dq):return phi*(lp*lq-4/(p-q)**2 if dp and dq else lp if dp else lq if dq else 1)
    results=[]
    for i in [2,3,4]:
        out=0
        for a,b in product(range(3),repeat=2):
            # 0 phi, 1 eta, 2 bc
            out+=pd(a==0,b==0)*edet(a==1,b==1)*bdet(a==2,b==2,i)*2**((a==1)+(b==1))
        results.append(simplify(out/16))
    return results
for u in [R(1,3),R(2,5),R(5,7)]:
 for p,q in [(u/2,(1+u)/2),(u/3,(2+u)/3),(R(-1,2),R(3,2))]:
    out=coefficients(u,p,q)
    print('u,p,q',u,p,q,'coefficients',out,'numerical',[float(x) for x in out])
