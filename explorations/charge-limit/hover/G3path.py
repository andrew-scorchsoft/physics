# independent energy path: small hot hole at a=6.75 -> T=.0407 -> a=6.95759 -> T=.01827 -> a=7.25615 -> T->0, all on the fine grid
from thermo import *; from scipy.interpolate import CubicSpline as CS, PchipInterpolator as PC
H='../cl-heavy/'; L={}
for f in glob.glob(H+'bare_A_n8_a*.pkl')+glob.glob(H+'bare_C_n8_a*.pkl'): a,p=pr_smooth(f); L[a]=p
a=np.array(sorted(L)); a=a[a>5]; pb=CS(a,[L[x] for x in a]); Gb=lambda x:-pb.integrate(6.75,x)
def get(n): g,U=load(n+'_hi.pkl'); d=g.info(U); return d['a'],d['T'],d['rp'],pr_hole(g,U)
def F(n): return get(n)
s=[get(k) for k in ('s675_seed','B2_k3','B2_k5')]; r=np.array([x[2] for x in s]); T=np.array([x[1] for x in s])
c=np.polyfit(r**2,T*r,2); print('T r = %.6f + %.5f r^2 + %.4f r^4 at a=6.75; W/4pi=%.6f'%(c[2],c[1],c[0],.0420/4/np.pi))
A=[get('A2_k%d'%k) for k in (4,5,6,7,8,9) if os.path.exists('A2_k%d_hi.pkl'%k)]; r3=A[0][2]
# at a=6.75 go to r where T=.0407 on the large side
rr=np.linspace(.15,.22,7001); TT=np.polyval(c,rr**2)/rr; i=np.argmin(np.abs(TT-A[0][1])+(TT[0]<0)+0*(rr)); 
import scipy.optimize as so
rm=rr[TT.argmin()]; print('T min at a=6.75: %.5f at r=%.4f'%(TT.min(),rm)); rs=so.brentq(lambda x:np.polyval(c,x*x)/x-A[0][1],rm,.3) if TT.min()<A[0][1] else rm
G=2*np.pi*(c[2]*rs+c[1]*rs**3/3+c[0]*rs**5/5); print('r=%.4f G-Gb(6.75)=%.6f'%(rs,G))
T0=A[0][1]; pts=np.array([(x[0],x[3]) for x in A]); p0=2*np.pi*0+pts[0,1]-(pts[1,1]-pts[0,1])/(pts[1,0]-pts[0,0])*(pts[0,0]-6.75)*2
pc=PC(np.r_[6.75,pts[:,0]],np.r_[p0,pts[:,1]]); G+=-pc.integrate(6.75,A[-1][0])+T0*np.pi*(A[-1][2]**2-rs**2); print('a=6.95759,T=.0407: G-Gb %.6f'%(G-Gb(A[-1][0])))
C=[A[-1]]+[get('C1_k%d'%k) for k in (3,5,6,7,8,9,10) if os.path.exists('C1_k%d_hi.pkl'%k)]; S=np.pi*np.array([x[2] for x in C])**2; Tc=np.array([x[1] for x in C]); o=np.argsort(S); G-=PC(S[o],Tc[o]).integrate(S[o][0],S[o][-1]); print('T=.01827: G-Gb %.6f'%(G-Gb(C[-1][0])))
B=[C[-1]]+[get('A3_k%d'%k) for k in (4,6,7)]; pc=CS([x[0] for x in B],[x[3] for x in B]); G+=-pc.integrate(B[0][0],B[-1][0])+B[0][1]*np.pi*(B[-1][2]**2-B[0][2]**2); print('a=7.25615: G-Gb %.6f'%(G-Gb(B[-1][0])))
D=[B[-1]]+[get(k) for k in ('D1_k2','D1_k5','D1_k6','D1_k7','D1_k11') if os.path.exists(k+'_hi.pkl')]; S=np.pi*np.array([x[2] for x in D])**2; Tc=np.array([x[1] for x in D]); o=np.argsort(S); G-=PC(S[o],Tc[o]).integrate(S[o][0],S[o][-1]); print('extremal: G_ext-Gb %.6f'%(G-Gb(B[-1][0])))
