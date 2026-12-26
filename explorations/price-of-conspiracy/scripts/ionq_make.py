"""Make N random runs of the Clifford game as a file for the ionq skill, and score the results.
  ionq_make.py make n m N FILE     ionq_make.py score FILE JOBS"""
import json, sys, secrets, math, numpy as np
from ionq_circuits import game
from spectral import omega, kl
def gates(ops):
    out = []
    for o in ops:
        if o[0] == "cz": out += [{"gate": "h", "target": o[2]}, {"gate": "cnot", "control": o[1], "target": o[2]}, {"gate": "h", "target": o[2]}]
        elif o[0] == "cnot": out.append({"gate": "cnot", "control": o[1], "target": o[2]})
        else: out.append({"gate": o[0], "target": o[1]})
    return out
def score(key, checks): k = int(key); return all(sum(k >> q & 1 for q in a+b) % 2 == s for a, b, s in checks)      # qubit 0 is the lowest bit
if __name__ == "__main__":
    if sys.argv[1] == "make":
        n, m, N = map(int, sys.argv[2:5]); out = []
        for i in range(N):
            ops, ch = game(n, m, np.random.default_rng(secrets.randbits(128)))      # fresh randomness from the operating system for each run
            out.append({"name": f"clifford-{n}-{m}-{i}", "qubits": 2*n, "circuit": gates(ops), "checks": ch, "n": n, "m": m})
        json.dump(out, open(sys.argv[5], "w"), separators=(",", ":"))
    else:
        cs = {c["name"]: c for c in json.load(open(sys.argv[2]))}; js = json.load(open(sys.argv[3])); w = []
        for j in js["jobs"]:
            if "probabilities" in j: w.append(sum(v for k, v in j["probabilities"].items() if score(k, cs[j["name"]]["checks"])))
        c = next(iter(cs.values())); o = omega(c["n"], c["m"]); mean = float(np.mean(w)); se = float(np.std(w, ddof=1)/len(w)**.5)
        # each circuit's win fraction lies in [0,1] and averages at most o in any local model, so Hoeffding's bound applies circuit by circuit
        b = len(w)*kl(min(mean, 1), o) if mean > o else 0.
        print(f"{c['n']} pairs, m={c['m']}: {len(w)} circuits, {js['shots']} shot(s) each. Win rate {mean:.3f} +- {se:.3f}, local limit {o:.4f}. Chance of this from separate halves: below 2^-{b:.1f}")
