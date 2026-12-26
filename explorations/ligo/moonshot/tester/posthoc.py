"""POST-HOC diagnostics, written after unblinding. They don't change the registered result."""
import json, numpy as np
import return_search_fixed as F
g, rs, S, FS, rng = F.g, F.rs, F.S, F.FS, F.rng; g.rng = rng; X = F.Fixed(); out = {}
data = {d: rs.fetch(d, 315.2, 319.2, allow=True) for d in F.noise}
# is the merger there, at the right strength and time?
tot = 0
for d, x in data.items():
    ip = S.peak(d, x); h = np.zeros((4*FS, 2)); z = np.array([S.gr.real, S.gr.imag]).T; h[ip - S.ip:][:len(z)] = z; h = h.T; y = x*np.r_[np.linspace(0, 1, 2048), np.ones(4*FS - 4096), np.linspace(1, 0, 2048)]
    G = np.array([[S.snr2(d, a, b) for b in h] for a in h]); b = np.array([S.snr2(d, a, y) for a in h]); r = np.sqrt(b @ np.linalg.solve(G, b)); tot += r*r
    out[d] = dict(peak_gps=1420878139.2 + ip/FS, merger_snr=round(float(r), 1)); print(d, out[d])
out["network_merger_snr"] = round(tot**.5, 1); print("network merger strength (2,2 template)", out["network_merger_snr"])
# how ordinary is the registered statistic?
ns = np.array([S.run(S.fake(rng, g.segs(), 0))["stat"] for _ in range(4000)]); s = S.run(data); out["share_of_noise_trials_above_registered"] = float(np.mean(ns >= s["stat"])); print("registered", s["stat"], "noise trials at least this high:", out["share_of_noise_trials_above_registered"])
nm = {d: np.array([S.run({k: v for k, v in S.fake(rng, g.segs(), 0).items() if k == d})["stat"] for _ in range(1000)]) for d in data}
for d in data: r = S.run({d: data[d]}); print("alone", d, r["stat"], r["delay_ms"], r["slope"], "share of noise above", np.mean(nm[d] >= r["stat"])); out["alone_" + d] = [r["stat"], r["delay_ms"], float(np.mean(nm[d] >= r["stat"]))]
# other fit start times for the registered statistic
for t0 in (4e-3, 5e-3, 7e-3, 8e-3):
    rs.T0 = t0; Q = rs.Search(F.noise); n = np.array([Q.run(Q.fake(rng, g.segs(), 0))["stat"] for _ in range(500)]); r = Q.run(data); out[f"start_{t0*1e3:.0f}ms"] = [r["stat"], float(np.mean(n >= r["stat"]))]; print("start", t0, r["stat"], r["delay_ms"], "share of noise above", np.mean(n >= r["stat"]))
rs.T0 = 6e-3
# add fake returns to the real merger data
for snr in (10, 20, 45):
    for k in F.BANK:
        a, b = [], []
        for _ in range(40):
            tau = rng.uniform(8.5e-3, 14e-3); e = F.place(F.BANK[k], snr, tau); s1, s2 = [], []
            D = {d: data[d] + np.roll(e[d], S.peak(d, data[d]) - 2*FS) for d in data}; a.append(S.run(D)["stat"]); b.append(X.run(D)["stat"])
        out[f"added_{k}_{snr}"] = [round(float(v), 2) for v in (min(a), np.median(a), min(b), np.median(b))]; print("added to real data", k, snr, "registered min/median, corrected min/median", out[f"added_{k}_{snr}"], flush=True)
json.dump(out, open("posthoc.json", "w"), indent=1)
