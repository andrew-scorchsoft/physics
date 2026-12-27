"""Run both signs, follow a geodesic, integrate both Jacobi equations."""
from math import pi, exp, sqrt
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.integrate import solve_ivp
from collision_check import square, potential, linear_profile, BASE


def sample(j, c, sign, n):
    lam = sqrt(2*exp(-j*pi))
    r, om, ru, rv, y, a, b = square(j, c*sqrt(lam), n, sign)
    z = np.linspace(0, 1, n+1)
    ll = lam*np.tan(lam*(z[:,None]+z[None,:])/2)
    W, _ = potential(y[2],lam*lam)
    radial = (r-.25-W)/r**2 + 4*ru*rv/(r*r*om)-2*a[2]*b[2]/om
    mass = r*(4*ru*rv/om-lam*lam-(r-BASE)**2)/2
    fields = [RectBivariateSpline(z,z,array) for array in
              (ll+a[1], ll+b[1], a[2], b[2], radial, 3-1/r, om, mass)]
    def values(u,v):
        return [float(s.ev(u,v)) for s in fields]
    # Parameter = (proper time)/lambda. Store separation velocities
    # in unscaled proper time.
    def rhs(s, state):
        u,v,du,dv,jr,vr,jp,vp = state
        lu,lv,fu,fv,kr,Ftrace,_,_ = values(u,v)
        ric = ((du*fu+dv*fv)/lam)**2-Ftrace
        return (du,dv,-lu*du**2,-lv*dv**2,lam*vr,lam*kr*jr,
                lam*vp,-0.5*lam*(ric+kr)*jp)
    sol = solve_ivp(rhs, (0,.5), (0,0,1,1,1,0,1,0), method="DOP853",
                    rtol=1e-10, atol=1e-13, max_step=.01)
    assert sol.success
    u,v,du,dv,jr,vr,jp,vp = sol.y[:,-1]
    om_end, mass_end = values(u,v)[-2:]
    assert abs(om_end*du*dv/lam**2-1) < 1e-7
    assert max(abs(jr-1),abs(jp-1)) < .001 and 0 < min(u,v) <= max(u,v) <= 1
    return np.array([vr, vp, mass_end])


if __name__ == "__main__":
    c = 1.
    P = c*c*linear_profile(384)[1]
    for sign in (1,-1):
        target = np.array([-2*sign*P,-P,BASE**3*P*P/2])
        for j in (6,8,10):
            x = sample(j,c,sign,48)
            y = sample(j,c,sign,96)
            print(f"sign={sign:+}, j={j}, radial={y[0]:.7f}, sideways={y[1]:.7f}, "
                  f"mass={y[2]:.8f}, relative grid difference={max(abs(x/y-1)):.2g}")
            assert max(abs(x/y-1)) < 3e-5
        print("limit",target)
        assert max(abs(y/target-1)) < 0.002
