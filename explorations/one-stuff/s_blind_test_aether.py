"""Test of the amplitude method on GR, Einstein-aether and khronometric gravity (published alpha1, alpha2)."""
import numpy as np
from s_blind_core import ppn
eta = np.diag([-1., 1, 1, 1])
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]


def builder(c1, c2, c3, c4, khr=False):
    pref = 1.0     # 1/(16 pi G) = 1
    def build(k, w):
        K = np.array([-w, *k])                     # d_mu -> i K_mu
        nf = 10+(1 if khr else 3)
        H = []; U = []                              # h_{mu nu} (lower), w^i for each basis field
        for a, b in PAIRS:
            m = np.zeros((4, 4), complex); m[a, b] = m[b, a] = 1; H.append(m); U.append(np.zeros(3, complex))
        if khr:   # u_mu ~ -N d_mu(t+chi): u_i = -i k_i chi  => u^i = u_i - h_{0i}
            H.append(np.zeros((4, 4), complex)); U.append(-1j*k.astype(complex))
            for n, (a, b) in enumerate(PAIRS):
                if a == 0 and b > 0: U[n][b-1] -= 1
        else:
            for i in range(3):
                H.append(np.zeros((4, 4), complex)); e = np.zeros(3, complex); e[i] = 1; U.append(e)
        H = np.array(H); U = np.array(U)
        Ku = eta@K
        div = np.einsum('m,amn->an', Ku, H); tr = np.einsum('mn,amn->a', eta, H)
        Hu = np.einsum('mp,nq,apq->amn', eta, eta, H); K2 = K@Ku; dc = np.conj
        D = np.einsum('am,mn,bn->ab', dc(div), eta, div)
        q = -.25*K2*np.einsum('amn,bmn->ab', dc(H), Hu)+.5*D+.25*K2*np.outer(dc(tr), tr)
        x = np.einsum('m,am->a', Ku, div); q = q-.25*(np.outer(dc(x), tr)+np.outer(dc(tr), x))
        # nabla_a u^m (linear)
        du = np.zeros((nf, 4, 4), complex)
        du[:, :, 1:] = 1j*np.einsum('a,ni->nai', K, U)
        low = .5j*(np.einsum('a,nm->nam', K, H[:, :, 0])+K[0]*H-np.einsum('m,na->nam', K, H[:, :, 0]))
        du[:, :, 1:] += low[:, :, 1:]
        t = np.einsum('naa->n', du)
        q = q-c1*np.einsum('ab,mn,xam,ybn->xy', eta, eta, dc(du), du)-c2*np.outer(dc(t), t) \
            - c3*np.einsum('xam,yma->xy', dc(du), du)+c4*np.einsum('xm,mn,yn->xy', dc(du[:, 0]), eta, du[:, 0])
        W = pref*(q+q.conj().T)
        def src(rho, P, T):
            Tu = np.zeros((4, 4)); Tu[0, 0] = rho; Tu[0, 1:] = Tu[1:, 0] = P; Tu[1:, 1:] = T
            return .5*np.einsum('amn,mn->a', dc(H), Tu)
        return W, src
    return build


def fj(c1, c2, c3, c4):
    c13, c14, c123 = c1+c3, c1+c4, c1+c2+c3; D = 2*c1-c1**2+c3**2
    a1 = -8*(c3**2+c1*c4)/D
    a2 = (2*c13-c14)**2/(c123*(2-c14))-(12*c3*c13+2*c1*c14*(1-2*c14)+(c1**2-c3**2)*(4-6*c13+7*c14))/((2-c14)*D)
    will = a1/2-(2*c13-c14)*(c13+c14+3*c2)/(c123*(2-c14))
    return a1, a2, will


def kh(al, be, la):
    return 4*(al-2*be)/(be-1), (al-2*be)*(-be*(3+be+3*la)-la+al*(1+be+2*la))/((al-2)*(be-1)*(be+la))


if __name__ == '__main__':
    S, g, a1, a2, e = ppn(builder(0, 0, 0, 0)); print('GR        gamma,a1,a2 = %.7f %.1e %.1e  resid %.0e' % (g, a1, a2, e))
    r = np.random.default_rng(3)
    for n in range(4):
        c = r.uniform(.05, .4, 4)*np.array([1, 1, r.choice([-1, 1]), -1])
        S, g, a1, a2, e = ppn(builder(*c), seed=n)
        print('aether    c=', c.round(3), 'got %.6f %.6f %.6f' % (g, a1, a2), 'paper(a1,a2) %.6f %.6f; Will form of a2 %.6f' % fj(*c), 'G_N ratio %.6f' % (S/.25*(1-(c[0]+c[3])/2)))
    for n in range(4):
        al, be, la = r.uniform(.05, .5, 3)
        S, g, a1, a2, e = ppn(builder(0, la, be, al, True), seed=n)
        print('khrono    (al,be,la)=', np.round([al, be, la], 3), 'got %.6f %.6f %.6f' % (g, a1, a2), 'paper %.6f %.6f' % kh(al, be, la))
