"""D259 track C. Sensitivities, sum rule, clock/free-fall/source levers, loop breaking, solar fit.
Coupling order: g (Lambda_QCD), m (electron mass), q (mean light quark mass), e (fine-structure constant).
Conventions follow Damour-Donoghue arXiv:1007.2792v2 (eqs 16, 17, 58, 64, 69, 72-76). Run: python rulers_calc.py"""
import numpy as np
np.set_printoptions(precision=4, suppress=True)
UNIV = np.array([1., 1, 1, 0])           # common rescaling of every mass scale
lab = ["g", "me", "q", "e"]
AMU, ME, HARTREE = 931.494e6, 0.510999e6, 27.2114

def body(A, Z):
    "Dilaton charges, F_A set to 1, isospin-breaking d_dm term dropped"
    Qq = 0.093 - 0.036/A**(1/3) - 0.020*(A-2*Z)**2/A**2 - 1.4e-4*Z*(Z-1)/A**(4/3)
    Qm = 5.5e-4*Z/A
    Qe = (-1.4 + 8.2*Z/A + 7.7*Z*(Z-1)/A**(4/3))*1e-4
    return np.array([1-Qq-Qm, Qm, Qq, Qe])
proton = np.array([1-0.048, 0, 0.048, 0.63/938.3])  # sigma=45 MeV, Cp=0.63 MeV
hydrogen = proton + 5.45e-4*np.array([-1, 1, 0, 0])
M = {n: body(*az) for n, az in dict(Be=(9.012,4), Al=(26.98,13), Ti=(47.87,22), Fe=(55.85,26), Pt=(195.1,78),
     He=(4.0026,2), O=(16,8), Mg=(24.3,12), Si=(28.09,14), F=(19,9), Br=(79.9,35), Cs=(132.9,55), Yb=(171,70)).items()}
M["H"] = hydrogen
sun = 0.74*M["H"] + 0.26*M["He"]                                  # illustrative composition
earth = 0.33*M["Fe"] + 0.31*M["O"] + 0.17*M["Si"] + 0.19*M["Mg"]  # illustrative composition

def hyper(Krel, kappa): return np.array([-kappa, 2, kappa, 4+Krel]) - proton
opt = lambda Krel: np.array([0., 1, 0, 2+Krel])
Xq = 1.5e5                                     # Flambaum-Wiringa estimate, sign and size uncertain
K = {"Sr optical": opt(.06), "Yb+ E2": opt(1.00), "Yb+ E3": opt(-5.95),
     "Cs hyperfine": hyper(.83, .009), "H hyperfine": hyper(0, -.100), "Rb hyperfine": hyper(.34, -.016),
     "molecule vib": np.array([0, 1.5, 0, 2]) - .5*M["O"], "molecule rot": np.array([0, 2., 0, 2]) - M["O"],
     "solid cavity": np.array([0., 1, 0, 1]), "ion trap, clock-referenced": np.array([0, 2., 0, 2]) - M["Yb"],
     "Th-229m": np.array([1-Xq, 0, Xq, 5900.])}
print("coupling order", lab, "; last column = sum over mass scales, must be 1")
for d in (K, M):
    for n, v in d.items(): print(f"  {n:28s}", v, " sum %.6f" % (v@UNIV))
assert all(abs(v@UNIV-1) < 1e-9 for d in (K, M) for v in d.values())

# which couplings are compatible with no anomaly in anything?
ref = K["Sr optical"]
D = np.array([v-ref for d in (K, M) for n, v in d.items() if n != "Sr optical"]); D /= np.linalg.norm(D, axis=1)[:, None]
s = np.linalg.svd(D); print("singular values", s[1], "null vector", s[2][-1]/s[2][-1][0])
no_nuc = [n for n in K if n not in ("Th-229m",)]
print("clocks only, no nuclear:", np.linalg.svd(np.array([(K[n]-ref) for n in no_nuc]))[1])

print("\nLever beta(T1-T2)/eta(A-B) for one non-universal coupling at a time, same source")
pairs = {"Yb+ E3-E2": K["Yb+ E3"]-K["Yb+ E2"], "Yb+ E3-Cs": K["Yb+ E3"]-K["Cs hyperfine"], "H-Cs": K["H hyperfine"]-K["Cs hyperfine"],
         "H-cavity": K["H hyperfine"]-K["solid cavity"], "Sr-cavity": K["Sr optical"]-K["solid cavity"], "Th-Sr": K["Th-229m"]-K["Sr optical"]}
eot = {"Be-Ti": M["Be"]-M["Ti"], "Be-Al": M["Be"]-M["Al"], "Ti-Pt": M["Ti"]-M["Pt"]}
for n, v in {**pairs, **eot}.items(): print(f"  {n:11s} coefficients of (D_me', D_q', D_e):", ["%.4g" % x for x in v[1:]])
for i, c in [(1,"me"), (2,"q"), (3,"e")]:
    print(" ", c, {(p, w): float("%.3g" % (pairs[p][i]/eot[w][i])) for p in pairs for w in ("Be-Ti", "Ti-Pt")})

print("\nSun as source: weighted fit for D' = (d_i - d_g).alpha_Sun, i = me, q ; D_e")
# beta convention: df/f = (1+beta) dPhi/c^2 with Phi = -GM/r
obs = [("Be-Ti eta", eot["Be-Ti"][1:], -3.1e-13, 4.7e-13), ("Be-Al eta", eot["Be-Al"][1:], -5.2e-13, 4.0e-13),
       ("E3-E2 (Filzinger, sign flipped to Phi<0)", pairs["Yb+ E3-E2"][1:], -6.95*2.4e-9, 6.95*3.0e-9),
       ("H-Cs (Ashby)", pairs["H-Cs"][1:], 2.24e-7, 2.48e-7), ("E3-Cs (Lange, sign flipped)", pairs["Yb+ E3-Cs"][1:], 4e-8, 44e-8)]
A = np.array([o[1]/o[3] for o in obs]); b = np.array([o[2]/o[3] for o in obs])
def fit(idx, name):
    C = np.linalg.inv(A[idx].T@A[idx]); x = C@A[idx].T@b[idx]
    print(" ", name, "D(me',q',e) = ", ["%.2e+-%.2e" % (x[i], C[i, i]**.5) for i in range(3)], "chi2 %.2f dof %d" % (((A[idx]@x-b[idx])**2).sum(), len(idx)-3))
    return x, C
fit([2, 3, 4], "clocks only  "); x, C = fit([0, 1, 2, 3, 4], "clocks + WEP ")
for n, v in pairs.items(): print("    predicted beta %-10s %.2e +- %.2e" % (n, v[1:]@x, (v[1:]@C@v[1:])**.5))
v = eot["Be-Al"][1:]; w = eot["Be-Ti"][1:]
c = np.linalg.solve(np.array([w, pairs["Yb+ E3-E2"][1:], pairs["Yb+ E3-Cs"][1:]]).T, v)
print("  closure: eta(Be-Al) = %.4f eta(Be-Ti) + %.3e beta(E3-E2) + %.3e beta(E3-Cs)" % tuple(c))
val = np.array([-3.1e-13, -6.95*2.4e-9, 4e-8]); er = np.array([4.7e-13, 6.95*3e-9, 44e-8])
print("  right side %.2e +- %.2e ; measured -5.2e-13 +- 4.0e-13 (retrospective, not a prediction)" % (c@val, np.linalg.norm(c*er)))

print("\nIf the universal structure is imposed only on masses, one-loop running breaks it")
al = 1/137.036
def de(sumNQ2): return al*2/(3*np.pi)*sumNQ2
heavy = 3 + 3 - 21/4.            # e,mu,tau ; c,b,t ; W expressed as an equivalent N Q^2
c1 = np.array([2/9., 1, 1, de(heavy + 2*2/9.)])   # elementary masses scale, UV couplings and UV scale fixed
c2 = np.array([1., 1, 1, de(heavy + 2)])          # all masses incl. Lambda scale, only UV alpha held fixed
MIC = 2.3e-15, 1.5e-15; sig = np.hypot(*MIC)
for n, d in (("elementary masses only", c1), ("all masses, not alpha", c2)):
    e = (eot["Ti-Pt"]@d)*(earth@d); g = (sun@d)*(earth@d)
    print("  %-24s d=(%s) x d0 ; eta(Ti,Pt)=%.3g d0^2 ; gamma-1=%.3g d0^2 ; |eta|<%.1e -> alpha_S.alpha_E<%.2g" %
          (n, " ".join("%.4g" % t for t in d), e, -2*g, 1.5e-15+2*sig, (1.5e-15+2*sig)/abs(e)*g))

print("\nEqual-mass source with internal energy E: change of active charge = (E/Mc^2)(K_mode - Q_rest).d")
U = 6.67430e-11*10/299792458**2*(1/.2-1/.4); f = 0.75e-3/(10*299792458**2)
print("  U_ab = %.5e, pluck E/Mc^2 = %.3e" % (U, f))
mode = np.array([0, 1.5, 0, 2.])-.5*M["Fe"]
print("  acoustic mode minus iron charges:", mode-M["Fe"], " weighted by E/Mc^2:", f*(mode-M["Fe"])[1:])
print("  swap Be->Pt at equal mass (me', q', e):", (M["Pt"]-M["Be"])[1:])
print("  swap at equal mass / pluck, per coupling:", ["%.1e" % t for t in np.abs((M["Pt"]-M["Be"])[1:]/(f*(mode-M["Fe"])[1:]))])
print("  Th isomer: E/mc^2 = %.2e, charge change (q', e) = %.2e %.2e" % (8.36/(229*AMU), Xq*8.36/(229*AMU), 5900*8.36/(229*AMU)))
