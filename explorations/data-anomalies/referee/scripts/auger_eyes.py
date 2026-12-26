"""Does the surface/fluorescence energy ratio follow altitude, or just which telescope site saw the shower? usage: HES_DATA=.. python3 -I auger_eyes.py"""
import os, numpy as np, pandas as pd
d = pd.read_csv(os.environ['HES_DATA']+'/auger/summary/dataSummarySD1500.csv')
print('fd_id values', d.fd_id.dropna().unique()[:8], '| multiEye', d.multiEye.unique()[:5])
d = d[(d.sd_energy >= 2.5) & (d.sd_theta < 60) & np.isfinite(d.fd_totalEnergy) & (d.fd_hdCalibEye == 1)]; d['r'] = np.log(d.sd_energy/d.fd_totalEnergy); d['z'] = (d.sd_altitude-d.sd_altitude.mean())/100
print('n', len(d), 'raw slope per 100 m: %+.3f' % np.polyfit(d.z, d.r, 1)[0])
for e, g in d.groupby('fd_id'): s = np.polyfit(g.z, g.r, 1, cov=True); print('site', e, 'n', len(g), 'mean altitude %.0f' % g.sd_altitude.mean(), 'mean ratio %+.3f +- %.3f' % (g.r.mean(), g.r.std()/len(g)**.5), 'slope within site %+.3f +- %.3f per 100 m' % (s[0][0], s[1][0, 0]**.5))
A = pd.get_dummies(d.fd_id).astype(float).values
for nm, M in (('altitude only', np.c_[d.z, np.ones(len(d))]), ('altitude + site', np.c_[d.z, A]), ('altitude + site + zenith', np.c_[d.z, A, d.sd_theta])):
    b, *_ = np.linalg.lstsq(M, d.r, rcond=None); w = d.r-M@b; e = np.sqrt(np.linalg.inv(M.T@M)[0, 0]*(w**2).sum()/(len(d)-M.shape[1])); print(f'{nm}: {b[0]:+.3f} +- {e:.3f} per 100 m ({b[0]/e:+.1f} sigma)')
