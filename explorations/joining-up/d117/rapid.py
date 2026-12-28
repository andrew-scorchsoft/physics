"""Try to generate finite mixing with two noncommuting controls."""
import numpy as np
from scipy.integrate import solve_ivp
from attack import matrices


def cycle(freq, power, b):
    j = np.repeat(np.arange(-b,b+1),3)
    w2 = 1+(j+.3)**2
    a = matrices('rotation', b)(.5)[0]
    c = matrices('helper', b)(.5)[0]-a
    init = np.zeros((2,len(j)))
    init[0,3*b] = 1

    def rhs(t, v):
        q,p = v.reshape(init.shape)
        x = 2*np.pi*freq*t
        k = (freq**power)*np.sin(np.pi*t)**2*(np.cos(x)*a+np.sin(x)*c)
        return np.concatenate((p+k@q, k@p-w2*q))

    out = solve_ivp(rhs,(0.,1.),init.ravel(),method='DOP853',rtol=2e-10,atol=1e-12,
                    max_step=1/(10*freq))
    assert out.success
    q,p = out.y[:,-1].reshape(init.shape)
    return np.hypot(q[3*b+2], p[3*b+2]/np.sqrt(w2[3*b+2]))


if __name__ == '__main__':
    for freq in (4,16,64,256):
        print(freq,*(round(cycle(freq,p,b),9) for p in (0,.5) for b in (4,8)))
