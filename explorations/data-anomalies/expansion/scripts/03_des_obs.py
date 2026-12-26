"""Per-supernova observing facts for DES (chip, pixel, seeing, moon-lit sky) taken from the light-curve files."""
from common import *; from fits_mini import read
B = D/"des/0_DATA/DES-SN5YR_DES"
h, _ = read(B/"DES-SN5YR_DES_HEAD.FITS.gz", ["SNID","RA","DEC","PTROBS_MIN","PTROBS_MAX","HOSTGAL_RA","HOSTGAL_DEC","HOSTGAL_ELLIPTICITY","SNTYPE"])
p, _ = read(B/"DES-SN5YR_DES_PHOT.FITS.gz", ["CCDNUM","XPIX","YPIX","MJD","SKY_SIG","PSF_SIG1"])
d, _ = load_des(); want = {k: t for k, t in zip(d.key, d.PKMJD)}; o = []
for r in h:
    k = r["SNID"].decode().strip()
    if k not in want: continue
    q = p[r["PTROBS_MIN"]-1:r["PTROBS_MAX"]]; g = q["CCDNUM"] > 0; ccd = np.bincount(q["CCDNUM"][g]).argmax()
    w = (q["CCDNUM"] == ccd); n = abs(q["MJD"]-want[k]) < 20
    o.append((k, r["RA"], r["DEC"], r["HOSTGAL_RA"], r["HOSTGAL_DEC"], r["HOSTGAL_ELLIPTICITY"], ccd, np.median(q["XPIX"][w]), np.median(q["YPIX"][w]), np.median(q["PSF_SIG1"][n]) if n.any() else np.nan, n.sum(), len(np.unique(q["CCDNUM"][g]))))
o = pd.DataFrame(o, columns="key SNRA SNDEC HRA HDEC HELL ccd xpix ypix psf nnear nccd".split()); o.to_csv(D/"des_obs.csv", index=False); print(len(o)); print(o.describe().to_string())
