"""D263 route C. (1) A clock's modular rate against its real rate, when a joint thermal state already contains the
gravitational coupling H = H_L + w n (1 - g H_L), g = G/(r c^4). (2) Sizes in SI. (3) The literal-entropy version."""
import mpmath as mp
mp.mp.dps = 60
# --- 1. lump = 6 oscillators (level spacing 1), beta = 1. Canonical against sharp energy with the same mean.
b, w, nosc = mp.mpf(1), mp.mpf(1), 6
lnZ = lambda b: -nosc*mp.log(1-mp.exp(-b))
E1 = -mp.diff(lnZ, b); V = mp.diff(lnZ, b, 2)
print('lump <E> = %s  Var E = %s' % (mp.nstr(E1, 8), mp.nstr(V, 8)))
print('  g        modular/w (heat bath lump)   modular/w (sharp E)   real mean rate/w   difference    -(1/2) b w g^2 VarE')
for g in ['0.03', '0.01', '0.001']:
    g = mp.mpf(g)
    pop = lambda n: mp.nsum(lambda E: mp.binomial(E+nosc-1, nosc-1)*mp.exp(-b*(E+w*n*(1-g*E))), [0, 700])
    mod = mp.log(pop(0)/pop(1))/(b*w)
    real = 1-g*E1
    print('%6s   %-26s   %-18s   %-15s   %s   %s' % (mp.nstr(g, 3), mp.nstr(mod, 12), mp.nstr(real, 12), mp.nstr(real, 12),
          mp.nstr(mod-real, 6), mp.nstr(-b*w*g**2*V/2, 6)))
# --- 2. sizes
G, c, hb, kB = map(mp.mpf, ('6.674e-11', '2.998e8', '1.0546e-34', '1.3806e-23'))
def size(name, M, T, C, r, hw=None):
    hw = hw or kB*T
    first = G*M/(r*c**2); second = hw*C*T*G**2/(r**2*c**8)/2
    print('%-34s first order %s   second order %s' % (name, mp.nstr(first, 3), mp.nstr(second, 3)))
size('1 kg iron, 300 K, 0.1 m, hw=kT', 1, 300, 450, mp.mpf('0.1'))
size('1 kg iron, 300 K, 0.1 m, 1 eV clock', 1, 300, 450, mp.mpf('0.1'), mp.mpf('1.602e-19'))
# --- 3. literal entropy as the source: missing mass fraction Delta S/<K> = hbar s_m/(pi c R), lump small and centred
u = mp.mpf('1.6605e-27'); Rg = mp.mpf('8.314')
Al, Fe = mp.mpf('28.3')/Rg/(mp.mpf('26.98')*u), mp.mpf('27.3')/Rg/(mp.mpf('55.85')*u)     # nats per kg at 298 K
print('entropy per kg (nats): Al %s  Fe %s' % (mp.nstr(Al, 4), mp.nstr(Fe, 4)))
for R in ['1', '1e-2', '1e-4']:
    print('  ball R = %s m: Al-Fe difference %s' % (R, mp.nstr(hb*(Al-Fe)/(mp.pi*c*mp.mpf(R)), 3)))
print('  equals 3.9e-14 at R = %s m' % mp.nstr(hb*(Al-Fe)/(mp.pi*c*mp.mpf('3.9e-14')), 3))
R = 1
print('1 kg in a 1 m ball: <K> = %s, heat entropy (iron) = %s, ratio = %s' % (mp.nstr(mp.pi*c*R/hb, 3), mp.nstr(Fe, 3), mp.nstr(Fe*hb/(mp.pi*c*R), 3)))
for nm, rho in (('water', '1e3'), ('iron', '7.87e3'), ('nuclear matter', '2.3e17')):
    print('  <K> = 1 in a ball of radius %s m (%s), flat density' % (mp.nstr((15*hb/(8*mp.pi**2*c*mp.mpf(rho)))**mp.mpf('.25'), 3), nm))
print('thermal length hbar c/kT at 300 K: %s m' % mp.nstr(hb*c/(kB*300), 3))
