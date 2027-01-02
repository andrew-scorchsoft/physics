#!/usr/bin/env python3
"""D390 CYLINDER, longer integrals.  usage: long_cylinder.py chain | tt | eight | four | all   (roughly 10 minutes, 20 minutes and over an hour)
chain  a changer in every Ramond arc, photon 2 at picture -1 between Ramond arcs; one theta on the edge, three round photon 1.
       One order of the two changers is NOT a closed chain: they come back swapped when theta goes once round.  gap() is that wall.
tt     two top photons, each with one theta on the edge and three round it; changers at free points.
four   four theta on the edge (two raised, on lines displaced from the edge), changers away from the photons.
eight  eight theta on the edge at one X, changers on the photons and theta (pointwise only).
'chain', 'tt' and 'eight' were run as they stand.  'four' was run in pieces with the same functions and other grids, never end to end."""
import sys
from check_cylinder import *


def sen(X,S,hs,ny,nt,s0=.25,a2=0.,x0=.41+.07j,parts=False,dl=.07):
    if dl: return .5*(sen(X,S,hs,ny,nt,(s0-dl,s0+dl),a2,x0,False,0)+sen(X,S,hs,ny,nt,(s0+dl,s0-dl),a2,x0,False,0))
    if np.isscalar(s0): s0=(s0,s0)
    """Sen chain for G1 (top photon + 3 theta) at 0, one theta on the edge, photon 2 at y: X on every Ramond arc (midpoint, Re u = s0),
    photon 2 at picture -1 between R arcs, with its own changer between NS arcs."""
    T=X/2/np.pi; v,w=fy(ny); g,gw=np.polynomial.legendre.leggauss(nt); g=(g+1)/2;gw=gw/2
    k1=k1of(S); tot=np.zeros(len(hs),complex); comp=[]
    for below in (1,0):
        ty=np.repeat(T*v,nt); wy=np.repeat(w*T,nt); f=np.tile(g,ny); fw=np.tile(gw,ny)
        tt=ty*f if below else ty+(T-ty)*f; W=wy*fw*(ty if below else T-ty)/np.pi
        y=1j*ty; th_=.5+1j*tt; z1=np.asarray(0j)
        for a in (0,1):
            # each changer: (position, d/dy, d/dtheta, d/dX)
            arc=lambda s,e,q:(s0[q]+.5j*(s[0]+e[0]),.5*(s[1]+e[1]),.5*(s[2]+e[2]),.5j*(s[3]+e[3]))
            O=(0.,0,0,0);Y=(ty,1,0,0);TH=(tt,0,1,0);E=(T,0,0,1/(2*np.pi)); P2=lambda q:(s0[q]+1j*ty,1,0,0)
            if a==0: ch=[arc(O,TH,0),P2(1)] if below else [arc(O,Y,0),arc(Y,TH,1)]
            else: ch=[arc(TH,Y,0),arc(Y,E,1)] if below else [P2(0),arc(TH,E,1)]
            p=[np.asarray(c[0]) for c in ch]; top=np.maximum.reduce([ty,tt,p[0].imag,p[1].imag]); tb=.5j*(top+T)
            G=(cm(GA[1]),z1); V2=V((1,-1,1.),(0,1,a2)); th=theta(0,1); geos=[({},{},{}) for _ in range(8)]
            for ih,h in enumerate(hs):
                cy=Cyl(X,h,[(k1,z1),(k2,y)],chi=chi_of(h)); c=lambda o,g:np.sum(W*sum(cy.sg[j]*q for j,q in enumerate(corr(cy,o,x0,per=True,geo=geos[g])) if (j>=2)==(a==1)))
                r=[c([(XF,p[0]),(XF,p[1]),(B,tb),G,(ph1(V2),y),(th,th_)],0)]
                for i in (0,1):
                    q,cyy,ct,cx=ch[i]; o=p[1-i]
                    if cyy: r.append(cyy*c([(XF,o),(B,tb),G,(DXI,p[i]),(cm(ph1(V2)),y),(th,th_)],1+3*i))
                    if ct: r.append(ct*c([(XF,o),(B,tb),G,(ph1(V2),y),(DXI,p[i]),(cm(th),th_)],2+3*i))
                    if cx: r.append(4*np.pi**2*cx*c([(DXI,p[i]),(XF,o),G,(ph1(V2),y),(th,th_)],3+3*i))
                tot[ih]+=sum(r)
                if parts and ih==0: comp.append([complex(z) for z in r])
    return (tot/Ktb,comp) if parts else tot/Ktb


def gap(X,S,hs,ny,lines,x0=.41+.07j,nq=10,B0=.125):
    """theta fixed at 0 (=T): chain end {y on line0, T on line1} -> chain start {0 on line0, y on line1}. Both changers move at once, kept >= T/4 apart.
    dp/i as in sen(): all displacements there are measured in i dt."""
    T=X/2/np.pi;v,w=fy(ny);ty=T*v;W=w*T/np.pi;y=1j*ty;g,gw=np.polynomial.legendre.leggauss(nq);g=(g+1)/2;gw=gw/2;k1=k1of(S)
    l0,l1=lines;G=(cm(GA[1]),np.asarray(0j));V2=V((1,-1,1.),(0,1,0.));th=theta(0,1);th_=np.asarray(.5+0j);tb=.5j*(ty+T);tot=np.zeros(len(hs),complex);bow=B0*(T-2*ty)
    for ih,h in enumerate(hs):
        cy=Cyl(X,h,[(k1,np.asarray(0j)),(k2,y)],chi=chi_of(h))
        for s,ws in zip(g,gw):
            f=1j*bow*np.sin(np.pi*s);df=1j*bow*np.pi*np.cos(np.pi*s)
            pa=l0+(l1-l0)*s+y+f;da=(l1-l0)+df;pb=l1+(l0-l1)*s-f;db=(l0-l1)-df
            for o,p,d in ((pb,pa,da),(pa,pb,db)):
                q=corr(cy,[(XF,o),(B,tb),G,(ph1(V2),y),(DXI,p),(cm(th),th_)],x0,per=True)
                tot[ih]+=ws*np.sum(W*d/1j*sum(cy.sg[j]*a for j,a in enumerate(q) if j<2))
    return tot/Ktb


def sec4(X,y,o1,o2,att,ew,x0=.41+.07j,hs=(1.,2.),SS=(2.,),dl=.14,fr=1.25):
    T=X/2/np.pi; z1=np.asarray(0j); y=np.asarray(y+0j).reshape((-1,1,1,1,1)); w=np.asarray(ew).reshape(y.shape); geo=({},{},{}); g2=({},{},{}); th_=[]
    nu=int(np.ceil(.55*X))+2; nr=int(np.ceil(fr*X))+2
    for A in range(4):
        s=[1]*5;s[A+1]=-1;n=nr if A in att else nu; re_=.5+(0 if A not in att else dl if A==att[0] else -dl)
        th_.append((raiseR(theta(A,1)) if A in att else theta(A,1),(re_+1j*T*((np.arange(n)+.5)/n+.07*A)).reshape(s))); w=w*T/n/np.pi
    p1=[np.asarray(z1+a) for a in o1]; p2=y+o2; tb=(y+1j*T)/2; out=np.zeros((len(SS),len(hs)),complex)
    for i,S in enumerate(SS):
        for j,h in enumerate(hs):
            k1=k1of(S); cy=Cyl(X,h,[(k1,z1),(k2,y)],chi=chi_of(h)); ph=(ph1(T1,1),z1); P1=[(XF,a) for a in p1]
            out[i,j]=(corr(cy,P1+[(XF,p2),(B,tb),ph,(ph1(B2),y)]+th_,x0,weight=w,geo=geo)+corr(cy,P1+[(B,tb),ph,(DXI,p2),(ph1(B2,1),y)]+th_,x0,weight=w,geo=g2))/(-1j*(S/(AL*KB))**2)
    return out


def nodes2(s): return list(zip(*nodes(s)))
def refs(Xs, S, hs, n=28): return [np.array([bot(X, h, S, 1j*X/2/np.pi*fy(n)[0], fy(n)[1]*X/2/np.pi) for h in hs]) for X, _ in Xs]


def run_chain():
    hs = (1., 2.); Xs = nodes2([(.7, 2, 6), (2, 4, 7), (4, 7, 7), (7, 12, 7), (12, 22, 7)])
    for S, lines in ((2., (.18, .32)), (2., (.32, .18)), (2., (.13, .37)), (3., (.18, .32))):
        ref = sum(w*b for (X, w), b in zip(Xs, refs(Xs, S, hs)))
        c = sum(w*sen(X, S, hs, 14, 14, s0=lines, dl=0) for X, w in Xs)/ref-1; g = sum(w*gap(X, S, hs, 20, lines) for X, w in Xs)/ref
        print('chain S=%g lines %s: chain alone - 1' % (S, lines), c, ' wall', g, ' closed - 1', c+g, flush=True)
        assert np.max(abs(c)) > .01 and np.max(abs(c+g)) < 1e-4


def run_tt():
    hs = (1., 2.)
    for S, o1, o2, ny in ((2., .1, .15, 0), (3., .1, .15, 0), (2., -.12, -.13, 60)):           # the last pair nearly meets as y -> 0: 16 to 28 y nodes gave a false -1.5e-4
        tot = 0; ref = 0
        for X, wx in nodes2([(.9, 2, 5), (2, 4, 7), (4, 7, 7), (7, 12, 6), (12, 20, 6)]):
            v, w = fy(ny or (16 if X < 4 else 22 if X < 9 else 28)); T = X/2/np.pi; y = 1j*T*v
            ref = ref+wx*np.array([bot(X, h, S, y, w*T) for h in hs]); tot = tot+wx*part('tt', X, S, hs, y, int(7+1.3*X) if X < 7 else int(7+X), o1, o2, ew=w*T)
        print('tt S=%g changers %+.2f %+.2f: ratio - 1' % (S, o1, o2), tot/ref-1, flush=True); assert np.max(abs(tot/ref-1)) < 1e-4


def run_four():
    for o1, o2, fr in (((.1,), .15, 1.25), ((-.12,), .1, 1.7)):
        tot = 0; ref = 0
        for X, wx in nodes2([(1.1, 2.2, 5), (2.2, 4.2, 7), (4.2, 7, 8), (7, 11, 5), (11, 16, 4), (16, 24, 2)]):
            v, w = fy(16 if X < 5 else 20 if X < 9 else 26); T = X/2/np.pi; y = 1j*T*v; w = w*T
            a = np.array([[bot(X, h, 2., y, w) for h in (1., 2.)]]); r = sec4(X, y, o1, o2, (0, 2), w, fr=fr); tot = tot+wx*r; ref = ref+wx*a
            print('four changers %+.2f %+.2f X=%.2f density ratio' % (o1[0], o2, X), (r/a).ravel(), ' integrated so far - 1', (tot/ref-1).ravel(), flush=True)
        assert np.max(abs(tot/ref-1)) < 1e-4


def run_eight():
    """eight theta on the edge, both photons top, changers on the photons and four theta: one X, one h, no X integral"""
    X, h, S, n, d = 3., 1., 2., 4, .25; T = X/2/np.pi
    for f in (.3, .5):
        y = np.asarray(1j*f*T); b = bot(X, h, S, y); R = []
        for sg in itertools.product((1, -1), repeat=4):
            cy = Cyl(X, h, [(k1of(S), np.asarray(0j)), (k2, y)], chi=chi_of(h)); o = [(B, (y+1j*T)/2), (ph0(T1, k1of(S), 1), np.asarray(0j)), (ph0(V((1, 1, 1.)), k2), y)]
            for j in range(8):
                s = [1]*8; s[j] = -1; A = j % 4; al = 1 if j < 4 else -1; v = theta(A, al)
                o.append((raiseR(v) if A in (0, 2) else v, (.5+(sg[A]*d if al > 0 else 0)+1j*T*((np.arange(n)+.5)/n+.03*j)).reshape(s)))
            R.append(corr(cy, o, .41+.07j, weight=(T/n)**8/np.pi**8)/(-(S/(AL*KB))**2*KB**2)/b)
        print('eight y=%.1fT: theta_+ averaged over the two sides of the edge' % f, np.mean(R), ' single nestings', np.unique(np.round(R, 3)), flush=True)
        assert abs(np.mean(R)-1) < 1e-4 and np.max(abs(np.array(R)-1)) > .1


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    for nm, f in (('chain', run_chain), ('tt', run_tt), ('eight', run_eight), ('four', run_four)):
        if what in (nm, 'all'): f()
