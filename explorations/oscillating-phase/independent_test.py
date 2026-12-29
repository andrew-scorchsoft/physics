"""P55 independent test, OpenAI Codex. Python 3 + mpmath, no input files.

Checks whether a link fluctuation and energy loss suffice to predict a
three-clock statistic, and whether the separate laboratory signals survive
the surface/bulk cancellation. Only synthetic models from FREEZE.md.
"""
from mpmath import mp

M = mp.mpf
c = 299792458
opt, hyp = 430000000000000, 9192631770
T = 12
alpha, P, Q0 = M(1)/8, -M(1)/8, -M(1)/8


def show(tag, *args):
    print(tag, *(mp.nstr(a, 19) for a in args), flush=True)


def check(x, y, tol, scale=1):
    assert abs(x-y) <= M(tol)*abs(scale), (x, y, tol, scale)


def gauss(n):
    x, w = mp.gauss_quadrature(n, 'legendre')
    return list(x), list(w)


def collocation(n):
    """Integrate the polynomial interpolant of sampled data on [-1,1]."""
    x, w = gauss(n)
    leg = []
    for t in x:
        p = [mp.one, t]
        for j in range(1, n):
            p.append(((2*j+1)*t*p[-1]-j*p[-2])/(j+1))
        leg.append(p)
    projection = [[wi*pi[j]/2 for wi, pi in zip(w, leg)] for j in range(n)]
    primitive = [[p[1]+1]+[p[j+1]-p[j-1] for j in range(1, n)] for p in leg]

    def integrate(y0, values, half_width):
        coef = [mp.fdot(row, values)*half_width for row in projection]
        return [y0+mp.fdot(row, coef) for row in primitive], y0+2*coef[0]

    return x, w, integrate


def cones(rule, n, A):
    # Four equal time panels, advancing m, psi_2 and psi_3 in that order.
    nodes, weights, integrate = rule
    m0, f0, g0 = mp.one, mp.zero, mp.zero
    d = M(T)/8
    data = []
    for panel in range(4):
        z = [mp.pi*(2*panel+1+t)/8 for t in nodes]
        q = [Q0+A*mp.sin(t)**2*mp.sin(2*n*t) for t in z]
        dq = [A*mp.pi/T*(mp.sin(2*t)*mp.sin(2*n*t)
                         + 2*n*mp.sin(t)**2*mp.cos(2*n*t)) for t in z]
        m, m0 = integrate(m0, [-p*p/alpha for p in dq], d)
        # For k=2,3 use 2k psi'_k = -(k-1) [H w]_(k-1).
        f, f0 = integrate(f0, [(b*a-P)/2 for a, b in zip(q, m)], d)
        g, g0 = integrate(g0, [-(3*y-4*b*P+a**3/(2*alpha))/3
                               for a, b, y in zip(q, m, f)], d)
        data.extend(zip([w*d/T for w in weights], q, m, f, g, z))
    return data, 1-m0


def geometry(q, m, f, g):
    # Retain the entire beta polynomial of the truncated psi, and
    # exponentiate it by the formal derivative recurrence up to degree 12.
    w = [q, 2*P, 3*f, 4*g]
    beta = [mp.zero]*13
    for i, a in enumerate(w):
        for j, b in enumerate(w):
            beta[i+j+2] -= a*b/(2*alpha*(i+j+2))
    E = [mp.one]
    H = [mp.one, -2*m]
    for k in range(1, 13):
        E.append(mp.fsum(2*j*beta[j]*E[k-j] for j in range(2, k+1))/k)
        if k > 1:
            H.append(-E[k]/(k-1))
    return beta[::-1], H[::-1]


def sample(rule, n, A):
    data, loss = cones(rule, n, A)
    xs = [mp.ldexp(mp.one, -j) for j in range(9, 16)]
    # At the seven distinct radii there are two normalisations of the
    # same physical rate. Form counts first, then undo the calibration.
    freqs = [opt, hyp]*4
    labels = ['exp', 'swap', 'lin', 'meanlog', 'double', 'pure', 'schw']
    L = {k: [mp.zero]*7 for k in labels}
    link1, link2 = [mp.zero]*5, [mp.zero]*5
    mean_m2 = mp.zero
    for w, q, m, f, g, z in data:
        beta, H = geometry(q, m, f, g)
        mean_m2 += w*m*m
        observed = []
        for i, x in enumerate(xs):
            sigma = x*(q+x*(P+x*(f+x*g)))
            b, h = mp.polyval(beta, x), mp.polyval(H, x)
            rate = mp.exp(b+sigma)*mp.sqrt(h)
            observed.append((freqs[i]*rate/c)/freqs[i])
            L['exp'][i] += w*T*(freqs[i]*rate/c)
            L['swap'][i] += w*T*(freqs[i+1]*rate/c)
            L['lin'][i] += w*T*(1+sigma)*mp.exp(b)*mp.sqrt(h)/c
            L['meanlog'][i] += w*mp.log(rate/c)
            L['double'][i] += w*T*mp.exp(b+sigma)*mp.sqrt(2*h-1+2*m*x)/c
            L['pure'][i] += w*T*(1+x*A*mp.sin(2*n*z))/c
            L['schw'][i] += w*T*mp.sqrt(1-2*x)/c
        for i in range(5):
            slope = mp.log(observed[i+1]/observed[i])/(xs[i+1]-xs[i])
            link1[i] += w*slope
            link2[i] += w*slope*slope
    for label, values in L.items():
        if label == 'meanlog':
            continue
        for i, v in enumerate(values):
            freq = freqs[i] if label == 'exp' else freqs[i+1] if label == 'swap' else 1
            values[i] = mp.log(v/freq)
    pure = max(abs(y-mp.log(M(T)/c)) for y in L['pure'])

    def curvature(y, i):
        x1, x2, x3 = xs[i:i+3]
        a, b, d = y[i:i+3]
        return ((d-b)/(x3-x2)-(b-a)/(x2-x1))/(x3-x1)

    D = {k: [curvature(y, i) for i in range(5)] for k, y in L.items()}
    D['link'] = [(v-e*e)/2 for v, e in zip(link2, link1)]
    return loss, mean_m2, D, pure


def forecast(n, A):
    # q-Q0 has three sine lines. The flux has cosine coefficients F_k,
    # so Z=const+F_0 u+sum_k (q_k+F_k/(k omega)) sin(k omega u).
    omega = 2*mp.pi/T
    line = {n-1: -A/4, n: A/2, n+1: -A/4}
    flux = [mp.zero]*(2*n+3)
    for i, a in line.items():
        for j, b in line.items():
            for k in (abs(i-j), i+j):
                flux[k] += a*b*i*j*omega**2/(2*alpha)
    variance = (flux[0]*T)**2/12
    for k, F in enumerate(flux[1:], 1):
        z = line.get(k, 0)+F/(k*omega)
        variance += z*z/2-2*flux[0]*z/(k*omega)
    dQ2 = mp.fsum(a*a/2 for a in line.values())
    loss = A*A*omega**2*T*(3*n*n+1)/(16*alpha)
    return variance/2, dQ2, loss


def limits(y):
    # Eliminate the h, h^2, h^3 terms on geometrically spaced samples.
    for r in (2, 4, 8):
        y = [(r*b-a)/(r-1) for a, b in zip(y, y[1:])]
    return y


def exterior(order):
    print('Exterior', order)
    rule = collocation(order)
    _, base, quiet, _ = sample(rule, 2, mp.zero)
    for k, ref in [('exp', P-1), ('schw', -1)]:
        pair = limits(quiet[k])
        show('quiet '+k, *pair)
        for value in pair:
            check(value, ref, '1e-6')
    answers = {}
    for n, A in [(2, M('.025')), (5, M('-.016'))]:
        loss, m2, D, pure = sample(rule, n, A)
        target, dQ2, expected_loss = forecast(n, A)
        print('n', n)
        show('target / loss / change mean m² / pure null', target, loss, m2-base, pure)
        check(loss, expected_loss, '1e-6', expected_loss)
        check(pure, 0, '1e-40')
        refs = {'exp': target, 'swap': target, 'link': target,
                'lin': target-dQ2/2, 'meanlog': 0, 'double': target+dQ2/(4*alpha)}
        pairs = {}
        for k, ref in refs.items():
            y = D[k] if k == 'link' else [a-b+m2-base for a, b in zip(D[k], quiet[k])]
            if k in ('exp', 'link'):
                show(k+' samples', *y)
            pairs[k] = limits(y)
            show(k+' first / last', *pairs[k])
            check(*pairs[k], '.002', target)
            for value in pairs[k]:
                check(value, ref, '.005', target)
        for k in ('exp', 'swap'):
            for value in pairs[k]:
                assert value > 0
                for pred in pairs['link']:
                    check(value, pred, '.005', target)
        answers[n] = target, pairs
    return answers


def acoustic(order):
    print('Acoustic', order)
    nodes, weights = gauss(order)
    G, mass, R, cs, coupling, v = M('6.67430e-11'), 10, M('.1'), 5000, M('1e-6'), M('.01')
    a, b, s = M('.2'), M('.4'), M(cs)/c
    rho = 3*mass/(4*mp.pi*R**3)
    result = {}
    for n in (3, 7):
        k = n*mp.pi/R
        omega = k*cs

        def shell(r):
            # Angular average of d exp[i omega (d-l)/c] / l at d>R.
            # Change variable from cos(theta) to t=(l-d)/r. Odd part vanishes.
            return mp.fsum(w*mp.cos(omega*r*t/c) for w, t in zip(weights, nodes))/2

        j1 = mp.sin(k*R)/(k*R)**2-mp.cos(k*R)/(k*R)
        bulk, instant = mp.zero, mp.zero
        for w, t in zip(weights, nodes):
            r = R*(t+1)/2
            divergence = mp.sin(k*r)/(r*j1)
            element = w*(R/2)*r*r*divergence
            bulk += element*shell(r)
            instant += element
        pref = -4*mp.pi*G*coupling*rho*v/(omega*c*c)
        edge = R*R*shell(R)
        Q = pref*(edge-bulk+3*s*s*bulk)
        no_retardation = pref*(R*R-instant+3*s*s*instant)
        no_pressure = pref*(edge-bulk)
        expect = -3*coupling*(G*mass/c**2)*(v/(omega*R))*(
            2*s*s*mp.sinc(n*mp.pi*s)/(1-s*s))
        check(Q, expect, '1e-6', expect)
        check(no_retardation/Q, M('1.5'), '1e-6', M('1.5'))
        assert no_pressure > 0 > Q

        def detector(amplitude, linear, nu_a, nu_b):
            # Evaluate a period numerically and repeat it 37 times.
            Na, Nb, coeff = mp.zero, mp.zero, mp.zero
            for w, t in zip(weights, nodes):
                sine = mp.sin(mp.pi*(t+1))
                f = (lambda x: 1+x) if linear else mp.exp
                ra, rb = nu_a*f(amplitude*sine/a), nu_b*f(amplitude*sine/b)
                Na += w*ra*37*mp.pi/omega
                Nb += w*rb*37*mp.pi/omega
                coeff += w*sine*mp.log((rb/nu_b)/(ra/nu_a))
            return mp.log((Nb/nu_b)/(Na/nu_a)), coeff

        count_ref, sine_ref = expect**2*(1/b**2-1/a**2)/4, expect*(1/b-1/a)
        print('n', n)
        show('Q / no retardation ratio / no pressure ratio', Q, no_retardation/Q, no_pressure/Q)
        for fa, fb in ((opt, hyp), (hyp, opt)):
            count, sine = detector(Q, False, fa, fb)
            zero, _ = detector(mp.zero, False, fa, fb)
            linear, _ = detector(Q, True, fa, fb)
            show('count / sine / zero / linear', count, sine, zero, linear)
            assert count < 0 < sine
            check(count, count_ref, '1e-6', count_ref)
            check(sine, sine_ref, '1e-6', sine_ref)
            for null in (zero, linear):
                check(null, 0, '1e-105')
            result[n, fa] = Q, count, sine
    return result


def main():
    mp.dps = 55
    coarse, fine = exterior(48), exterior(96)
    for n, (target, tests) in fine.items():
        delta = max(abs(y-x)/target for key in tests
                    for x, y in zip(coarse[n][1][key], tests[key]))
        show('exterior max refinement / target n='+str(n), delta)
        check(delta, 0, '.001')
    mp.dps = 140
    coarse, fine = acoustic(48), acoustic(96)
    for key, values in fine.items():
        delta = max(abs(x/y-1) for x, y in zip(coarse[key], values))
        show('acoustic max relative refinement '+str(key), delta)
        check(delta, 0, '1e-6')
    print('PASS')


if __name__ == '__main__':
    main()
