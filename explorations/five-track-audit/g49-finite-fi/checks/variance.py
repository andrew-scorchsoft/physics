"""Second moment obstruction to angular_pilot, see CHECKS.md. No floating point."""
import sys
from pathlib import Path
import numpy as np
import hashlib
p=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1] / 'ward/full_vector_certificate.py')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='8b3d6bfcff527c4fd81bc4b74549948578ad71326b68db5652cb0e3042039880'
blocks={}
exec(p.read_text().split('# Basis 0 and 1 exact')[0],blocks)
P=97
# 22^2=-1 mod 97. Work with M_int from B to detect nonvanishing.
assert (22*22+1)%P==0
B=np.zeros((44,72,72),np.int64)
for m,entries in enumerate(blocks['Ms']):
    for a,b,v in entries:
        B[m,a,b]=(int(v.x)+22*int(v.y))%P
B[:,56:,56:]=0 # coefficient of highest w degree uses every fundamental against lambda
def det(A):
    A=A%P
    result=1
    for i in range(len(A)):
        rows=np.flatnonzero(A[i:,i])
        if not len(rows):return 0
        if rows[0]:
            r=i+rows[0]
            A[[r,i]]=A[[i,r]]
            result=-result
        d=int(A[i,i])
        result=result*d%P
        A[i+1:,i+1:]=(A[i+1:,i+1:]-pow(d,-1,P)*np.outer(A[i+1:,i],A[i,i+1:]))%P
    return result
# a1 diag, a2 and a3 offdiag, H1 diag. W=diag(1,2) with its scale factored out.
A0=B[2]+B[36]+2*B[39]
A1=B[14]
A2=B[3]+B[7]
vals=[det(A0+t*A1+t*t*A2) for t in range(1,P)]
# Fourier inversion over F_97^*. Degree <=80 since 16+16 rows/columns used in constant mixed entries.
coef=[sum(y*pow(t,-n,P) for t,y in enumerate(vals,1))*pow(P-1,-1,P)%P for n in range(P-1)]
print('determinant nonzero coefficients (degree, residue)',[(n,c) for n,c in enumerate(coef) if c])
assert not any(coef[81:])
assert any(coef[:65])
print('Upper bound on generic order in t for Pf with t^16 from w restored:',16+next(i for i,c in enumerate(coef) if c)//2)
def pf(A):
    A=A%P
    result=1
    for i in range(0,len(A),2):
        pivots=np.flatnonzero(A[i,i+1:])
        if not len(pivots):return 0
        if pivots[0]:
            r=i+1+pivots[0]
            A[[r,i+1]]=A[[i+1,r]]
            A[:,[r,i+1]]=A[:,[i+1,r]]
            result=-result
        d=int(A[i,i+1])
        result=result*d%P
        u,v=A[i:i+2,i+2:]
        A[i+2:,i+2:]=(A[i+2:,i+2:]-pow(d,-1,P)*(np.outer(u,v)-np.outer(v,u)))%P
    return result
def coeffs(B):
    vals=[pf(B[2]+B[36]+2*B[39]+t*B[14]+t*t*(B[3]+B[7])) for t in range(1,P)]
    coef=[sum(y*pow(t,-n,P) for t,y in enumerate(vals,1))*pow(P-1,-1,P)%P for n in range(P-1)]
    assert not any(coef[41:])
    return np.array(coef[:41])
f=coeffs(B)
assert np.array_equal(np.convolve(f,f)%P,coef[:81])
for m,entries in enumerate(blocks['Ms']):
    for a,b,v in entries:
        B[m,a,b]=(int(v.x)-22*int(v.y))%P
B[:,56:,56:]=0
g=coeffs(B)
re=(f+g)*pow(2,-1,P)%P
print('Real Pf coefficients mod 97:',[(n,int(c)) for n,c in enumerate(re) if c])
assert re[20]
