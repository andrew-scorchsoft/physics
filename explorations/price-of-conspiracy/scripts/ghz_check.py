"""Is the noise model fair? Compare it with GHZ states made on Quantinuum Helios without encoding or discarding: fidelity 0.79(2) at 48 qubits, 0.78(2) at 60, 0.64(2) at 94 (2602.22211, Table VI)."""
import stim, math
def ghz(n, p2, p1, pm, idle, shots=40000):
    c = stim.Circuit(); c.append("H", 0); c.append("DEPOLARIZE1", 0, p1); have = 1; g = 0
    while have < n:
        pr = [(i, have+i) for i in range(min(have, n-have))]; t = [q for e in pr for q in e]; c.append("CX", t); c.append("DEPOLARIZE2", t, p2)
        if idle: c.append("DEPOLARIZE1", range(n), idle)
        have += len(pr); g += len(pr)
    c.append("DEPOLARIZE1", range(n), 2*pm)       # readout faults hit both kinds of check; counted as a random Pauli of twice the flip rate
    c.append("MPP", [t for i in range(n-1) for t in (stim.target_z(i), stim.target_combiner(), stim.target_z(i+1))]) if False else None
    for i in range(n-1): c.append("MPP", [stim.target_z(i), stim.target_combiner(), stim.target_z(i+1)])
    t = []
    for i in range(n): t += [stim.target_x(i), stim.target_combiner()]
    c.append("MPP", t[:-1])
    for i in range(n): c.append("DETECTOR", [stim.target_rec(-1-i)])
    return 1-c.compile_detector_sampler().sample(shots).any(1).mean()
for name, a in (("components plus idle", (1.25*7.9e-4, 1.5*2.5e-5, 4.8e-4, 1.5*5.7e-4)), ("whole-device layer number", (1.25*2.0e-3, 0, 4.8e-4, 0))):
    print(name, {n: round(float(ghz(n, *a)), 3) for n in (48, 60, 94)}, "measured {48: 0.79, 60: 0.78, 94: 0.64}")
