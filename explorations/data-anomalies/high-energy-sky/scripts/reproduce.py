"""Check the data are being read correctly by recovering published numbers."""
from common import *
from scipy.optimize import minimize

a = auger("SD1500", "all")
# Energy calibration: fluorescence energy against surface signal S38, golden hybrids >= 3 EeV.
m = (a["fd_hdCalibEye"] == 1) & np.isfinite(a["sd_s38"]) & np.isfinite(a["fd_totalEnergy"]) & (a["fd_totalEnergy"] >= 3)
x, y = np.log(a["sd_s38"][m]), np.log(a["fd_totalEnergy"][m])
sx, sy = np.hypot(a["sd_ds1000"][m] / a["sd_s1000"][m], 0.08), np.hypot(a["fd_dtotalEnergy"][m] / a["fd_totalEnergy"][m], 0.05)
def chi(p):
    v = sy**2 + (p[1] * sx)**2
    return np.sum((y - p[0] - p[1] * x)**2 / v)
r = minimize(chi, [np.log(0.186), 1.03], method="Nelder-Mead")
rng = np.random.default_rng(1); n = len(x); X, Y, SX, SY = x, y, sx, sy; bs = []
for _ in range(200):
    q = rng.integers(0, n, n); x, y, sx, sy = X[q], Y[q], SX[q], SY[q]
    bs.append(minimize(chi, r.x, method="Nelder-Mead").x)
bs = np.array(bs); print("bootstrap errors: A", np.std(np.exp(bs[:, 0])).round(3), " B", np.std(bs[:, 1]).round(3))
print(f"Auger energy calibration, {m.sum()} hybrids: E = {np.exp(r.x[0]):.3f} EeV x S38^{r.x[1]:.3f}  (published 0.186, 1.031)")
print("Auger showers:", len(a["id"]) + len(auger("SD750", "all")["id"]) + len(auger("Inclined", "all")["id"]), "(website: 81121)")
c = chime("all", False)
print("CHIME bursts:", len(set(c["tns_name"])), "repeating sources:", len(set(c["key"][c["rep"]])), "(published 4539, 83)")
p = fgl("all")
print("4FGL-DR4 v35 sources:", len(p["Source_Name"]), " unassociated:", np.sum(p["CLASS1"] == ""))
g = gbm("all")
v, z = vec(g["ra"], g["dec"]), vec(g["ra_scz"], g["dec_scz"])
print("GBM bursts joined to pointing:", len(g["ra"]), " median |angle to spacecraft axis minus catalogue value| (deg):",
      round(float(np.nanmedian(abs(np.degrees(np.arccos(np.clip((v * z).sum(-1), -1, 1))) - g["theta"]))), 4))
i = icecube("all")
print("IceCube events:", len(i["ra"]), "(published 1134450)")
# NGC 1068: excess within a degree against the same declination band
d = np.degrees(np.arccos(np.clip(vec(i["ra"], i["dec"]) @ vec(40.669, -0.013), -1, 1)))
band = abs(i["dec"] + 0.013) < 1
print("IceCube events within 1 deg of NGC 1068:", np.sum(d < 1), " expected from band:", round(band.sum() * (1 - np.cos(np.radians(1))) / (2 * np.sin(np.radians(1))), 1))
al = alerts()
print("Neutrino alerts:", len(al["ra"]), " gold:", int(al["gold"].sum()))
