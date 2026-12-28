"""linear scalar on exact extremal RN-AdS exterior at x_h: c_out from z(inward)=1/(c_out+t), t=proper distance*k from R"""
from interior import *
def outer(x,e,R=1000.,Tmax=70):
    f,k,nu2=nh(x,e);M=x*(1+x*x/9);aQ=x*x*(1+x*x/6);Q=np.sqrt(aQ/AL)
    # unknown fns of r. use y=ln(r-x): proper ds=dr/w ; a=eQ(1/x-1/r), h=w
    def F(l,Y):
        r=x+np.exp(l);d=np.exp(l)
        # N=(r-x)^2/r^2 * (1+(r^2+2 x r+3x^2)/18)
        g=(1+(r*r+2*x*r+3*x*x)/18)/(r*r);w=d*np.sqrt(g)
        wp=np.sqrt(g)+d*.5/np.sqrt(g)*((2*r+2*x)/18/r**2-2*(1+(r*r+2*x*r+3*x*x)/18)/r**3)
        b=e*Q*d/(x*r)/w
        q=Y[0]  # q = dpsi/ds /psi
        # q' (ds) = -q^2-(2w/r+k)q+1-b^2 ; h=w => k=dw/dr
        dq=-q*q-(2*w/r+wp)*q+1-b*b
        return [dq*d/w,d/w]
    s=solve_ivp(F,(np.log(R-x),-Tmax),[-6*np.sqrt(R*R/18)/R,0],method='LSODA',rtol=1e-11,atol=1e-13)
    q,T=s.y[:,-1];z=-(q/k+.5)   # inward derivative
    # psi~exp(+t/2)(A+B t) inward? inward psi grows: dln psi/dt_in = 1/2+ z'
    return z,-T*k,nu2,k
if __name__=='__main__':
    C0=26.480;e=.465;x=xb=36.772808
    z,t,n2,k=outer(xb,e);print('outer at BF e=.465: z',z,'t',t,'c_out',1/z-t)
    cout=1/z-t
    r=pickle.load(open('../out/f.465.pkl','rb'))['rows']
    for q in r[24:]:
        f,k,n2=nh(q['rmin'],e)
        if n2<0:
            kap=np.sqrt(-n2);print('x %.4f kappa %.5f depth k*L %.3f  kappa*(kL+c_core+c_out)/pi=%.5f'%(q['rmin'],kap,k*q['L'],kap*(k*q['L']+C0+cout)/np.pi))
