"""Independent spectator disc Wick test for the transverse NSNS vertex. See LEDGER.md."""
import mpmath as mp
mp.mp.dps=80
I=mp.j
def test(b, rho, c, cp):
    # b signed argument, rho=1/(2 alpha^2 L), c=b+L f(b)
    h=1+b*b
    pco=mp.e**(I*mp.pi/3)
    z=lambda j:b+j*rho*h/(1-j*rho*c)
    vel=lambda j:1+j*rho*2*b/(1-j*rho*c)+j*j*rho*rho*h*cp/(1-j*rho*c)**2
    slope=lambda j:2*b/h+2*j*rho*cp/(1-j*rho*c)
    p=z(1-2/pco)
    Ls=[(-b,-1,2*b/h)]+[(z(j),vel(j),slope(j)) for j in (-1,1)]
    def dxi(xs, ys):
        A=mp.matrix([[1/(xs[0][0]-y)-1/(xs[0][1]-y) for y in ys]]+[[-1/(x-y)**2 for y in ys] for x in xs[1:]])
        return -mp.det(A)
    def C(a,d,e,v,w,y,t):return -v*(d-e)**2-w*(a-e)*(a-2*d+e)+t*(a-e)*(a-d)*(d-e)+y*(a-d)**2
    entries=[]
    for n in range(3):
        (a,v,_),(d,w,t),(e,y,_) = Ls[n:]+Ls[:n]
        # p -> e move X(V_zeta) on third open, next -i -> a on first open.
        first=-C(a,d,e,v,w,y,t)*dxi([(e,p),a,e],[d,I,-I])*(1+a**2)**2*(1+e**2)**2/(a-e)**4/(2*I)
        second=C(a,d,-I,v,w,0,t)*dxi([(a,-I),a],[d,I])*2*I*(a-I)**2/(a+I)**2
        entries.append((first,second))
    return entries


if __name__ == "__main__":
    for b0 in ("0.37", "0.5", "1", "1.4", "2.6"):
        b = mp.mpf(b0)
        target = -(1+b*b)/(2*b*b)
        for c0, cp0 in (("0.27","1.42"), ("-1.3","-2.21"), ("3","1")):
            c, cp = mp.mpf(c0), mp.mpf(cp0)
            for rho in (mp.mpf("1e-8"), mp.mpf("1e-14")):
                parts = test(b, rho, c, cp)
                for pair, sign in zip(parts, (1,1,-1)):
                    assert abs(sum(pair)-target*sign) < 10000*rho
                assert abs(parts[1][0] - (target-(cp-1))) < 10000*rho
                assert abs(parts[1][1] - (cp-1)) < 10000*rho
                assert abs(sum(map(sum,parts))-target) < 10000*rho
        print("beta",b0,"raw cyclic sum",mp.nstr(target,10),"passed")
