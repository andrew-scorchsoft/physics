"""Frames that change at random from place to place AND moment to moment.
1+1 toy: L = (1+h)/2 phi_t^2 - 1/2 phi_x^2, h Gaussian noise of size sigma and
correlation length l in space and time.  Second-order prediction: the energy of a
long wave grows at rate sqrt(pi) sigma^2/(4 l), whatever its wavelength."""
import numpy as np
def run(sig, l, lam, T, seed, dx=.25, dt=.1, X=128.):
    rng = np.random.default_rng(seed); n = int(X/dx); x = np.arange(n)*dx; nt = int(T/dt)
    k = 2*np.pi*np.fft.fftfreq(n, dx); w = 2*np.pi*np.fft.fftfreq(nt+1, dt)
    f = np.exp(-(w[:, None]**2+k[None]**2)*l*l/4)
    h = np.fft.ifft2(np.fft.fft2(rng.normal(size=(nt+1, n)))*f).real
    h *= sig/np.sqrt((f**2).mean())
    h *= np.minimum(1, np.minimum(np.arange(nt+1), nt-np.arange(nt+1))*dt/(3*l))[:, None]   # on/off
    q = 2*np.pi/lam; ph = rng.random()*2*np.pi
    phi = np.cos(q*x+ph); pi = q*np.sin(q*x+ph)
    lap = lambda a: np.fft.ifft(-(k**2)*np.fft.fft(a)).real
    E = lambda: (pi**2+np.fft.ifft(1j*k*np.fft.fft(phi)).real**2).sum()
    E0 = E()
    for i in range(nt):               # leapfrog: phi_t = pi/(1+h), pi_t = phi_xx
        pi += dt/2*lap(phi); phi += dt*pi/(1+(h[i]+h[i+1])/2); pi += dt/2*lap(phi)
    return E()/E0
if __name__ == '__main__':
    T = 60.
    for sig, l, lam in ((.1, 1., 128.), (.1, 1., 32.), (.1, 2., 128.), (.05, 1., 64.), (.1, 1., 16.)):
        a = np.array([run(sig, l, lam, T, s) for s in range(1500)])
        r = np.log(a.mean())/(T-4*l); e = a.std()/np.sqrt(len(a))/a.mean()/(T-4*l)   # ramps count 1/3 each
        print(f'sigma={sig} l={l} wavelength={lam:5.0f}: rate {r:.5f} +- {e:.5f}   predicted {np.sqrt(np.pi)*sig**2/4/l:.5f}')
