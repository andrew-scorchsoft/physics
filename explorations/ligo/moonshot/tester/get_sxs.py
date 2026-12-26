"""Turn SXS Strain_N2 files (Zenodo records 13182440, 13159590, 13159584, 13166234, 13166017) into npz.
Needs `pip install sxs`. Usage: get_sxs.py <folder holding SXS_BBH_xxxx/Strain_N2.h5>"""
import sys, glob, numpy as np, sxs
for d in sorted(glob.glob(sys.argv[1] + "/SXS*/")):
    d = d.rstrip("/"); w = sxs.rpdmb.load(d + "/Strain_N2.h5")          # comes back in the inertial frame
    t = w.t - w.t[np.argmax(w.norm)]; m = t > -5000; lm = [(l, k) for l in range(2, 7) for k in range(-l, l + 1)]
    h = np.array([w.data[m][:, w.index(*x)] for x in lm]).T; np.savez(d + ".npz", t=t[m], lm=np.array(lm), h=h)
    i = np.argmin(abs(t[m])); p = np.unwrap(np.angle(h[:, lm.index((2, 2))])); print(d, "frame", w.frame_type, "2,2 frequency at the peak", (p[i + 1] - p[i - 1])/(t[m][i + 1] - t[m][i - 1]), "last t/M", t[-1])
