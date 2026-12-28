# step 5 estimate: small charged object of mass M charge Q in the scalar-free field: V = M sqrt(-gtt) - Q A_t  (scalar: M^2 -> m^2, Q-> q). Balance on the axis and curvature of V sideways and along the axis (proper distance).
from op2d import *
from scipy.interpolate import RectBivariateSpline as RB
from scipy.optimize import brentq
for f in sys.argv[1:]:
    b=loadsol(f); g,U=b.g,b.U; ax=g.ax(U)[1:-1]; y=g.y[1:-1]; R=g.R[1:-1]; from scipy.interpolate import CubicSpline as CS
    s=-np.log(R)[::-1]; N=(np.sqrt(ax[:,0])/R)[::-1]; A=(ax[:,5]/R)[::-1]; Q1=ax[:,1][::-1]; h=ax[:,4][::-1]
    lN=CS(s,np.log(N));lA=CS(s,np.log(A)); rr=(N/A); i=rr.argmin(); sg=brentq(lambda x:lN(x,1)-lA(x,1),s[i-1],s[i+1]); r=float(np.exp(lN(sg)-lA(sg)))  # Q/M at balance: V=M N - Q A, V'=0 & N'/A'
    # general balance with a given Q/M=x: N'=x A'. the marginal particle has V=0 too: x=N/A and N'/N=A'/A
    zz=float(np.exp(-sg)); gss=float(CS(s,Q1)(sg)); 
    vs=N-r*A; V=CS(s,vs); kz=float(V(sg,2)/gss)      # d2V/dl2 along the axis per unit mass (z=1 there: g_ss=Q1)
    # off-axis at fixed s: theta^2 coefficient
    n=8; th=g.th[-n:]; W=np.array([(np.sqrt(U[1:-1,j,0])/(R*g.z[j])-r*U[1:-1,j,5]/R) for j in range(g.nt-n,g.nt)]); c=np.polyfit(th**2,W,3)[2]  # dV/d(theta^2)
    # moving off axis along a geodesic orthogonal to the axis; correct for the slope term (zero at balance)
    kr=float(2*CS(s,c[::-1])(sg)/CS(s,h)(sg)); Ns=float(np.exp(lN(sg)))
    print('%s a %.4f balance at Z %.4f lapse %.4f M/Q=A/N there %.4f q_min/q_W(heavy)= %.4f  V along axis %+.4f sideways %+.4f  (frequencies in edge time %.4f %.4f)'%(f,b.a,zz,Ns,1/r,r,kz,kr,np.sqrt(abs(kz)*Ns),np.sqrt(abs(kr)*Ns)))
