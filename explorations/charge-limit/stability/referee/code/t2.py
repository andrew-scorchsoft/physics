from op import *
b=Bg(D_+'D2A10_985.npz');P=b.P
def ons(s,th):
    B=b.on(s,th);A0=(B[3],B[4],B[5]);_,G,dG,_=gamma(*B[:3]);r=EQall(B,(G,dG),b.q,b.De*(b.De-3),A0);fr=np.array([np.sqrt(np.abs(B[0][k,k])) for k in range(4)])
    return B,np.abs(r[0]/fr[:,None]/fr[None]),r
n=(P.nR-1)*P.nc;W=(P.X+1j*P.Y)[:n];z=b.z0*(1+W)/(1-W);l=np.log(z)
B,e,r=ons(l.real,l.imag);m=e.max((0,1));k=np.argsort(-m)[:6];print('at their nodes',m.max(),[(abs(W[j]),W[j],m[j]) for j in k]);print(np.round(e[:,:,k[0]],4))
print('median',np.median(m), 'scalar',np.abs(r[2]).max())
# FD check of jets at one point
s=np.array([.35]);t=np.array([.5]);h=1e-4
g=lambda s,t:b.on(s,t)[0][...,0]
B0=b.on(s,t);d=[(g(s+h,t)-g(s-h,t))/2/h,(g(s,t+h)-g(s,t-h))/2/h];print(np.abs(d[0]-B0[1][:,:,1,0]).max(),np.abs(d[1]-B0[1][:,:,2,0]).max())
d2=[(g(s+h,t)+g(s-h,t)-2*g(s,t))/h/h,(g(s,t+h)+g(s,t-h)-2*g(s,t))/h/h,(g(s+h,t+h)+g(s-h,t-h)-g(s+h,t-h)-g(s-h,t+h))/4/h/h]
print(np.abs(d2[0]-B0[2][:,:,1,1,0]).max(),np.abs(d2[1]-B0[2][:,:,2,2,0]).max(),np.abs(d2[2]-B0[2][:,:,1,2,0]).max(),np.abs(B0[2]).max())
