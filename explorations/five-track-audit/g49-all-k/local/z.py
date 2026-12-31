import subprocess,sys
s=open('k3.py').read().replace("z_=float(sys.argv[3])","z_=complex(sys.argv[3])")
s+="""
Kf=[]
for t in range(N):
    M=np.zeros((nf,nf),complex); M[2*n+k:,2*n:2*n+k]=2j*T[t]; Kf.append(ker.T@((M+M.T)/2)@ker)
print('max |fundamental Yukawa on zero modes| =',abs(np.array(Kf)).max(),' adjoint part',abs(kk).max())
"""
exec(compile(s,'k3z','exec'))
