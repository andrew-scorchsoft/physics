from pathlib import Path
import numpy as np

for a, b in [(621, 627), (641, 647), (621, 647)]:
    seeds = [i for i in range(a, b) if i < 627 or i > 640]
    data = []
    for i in seeds:
        f = np.load(f"mc{i}.npz")
        w = f["weights"]
        h = f["h4"]
        sb = f["sb"]
        assert np.isfinite(w).all() and np.isfinite(h).all() and np.isfinite(sb).all()
        assert np.max(abs(w.imag)) < 1e-7
        w = w.real
        data.append(np.stack([w, w * h, w * h * 420 / sb**2, w * (sb - 20), abs(w)], 1))
    z = np.concatenate(data)
    print("Seeds", seeds, "  N", len(z))
    for name, v, m in zip(
        [
            "X",
            "X (insertion)",
            "X (insertion, radial average)",
            "scale residual",
            "absolute weights",
        ],
        z.T,
        np.array([x.mean(0) for x in data]).T,
    ):
        print(
            name,
            "  pooled %.5f   path SE %.5f   equal-run mean %.5f   run SE %.5f"
            % (
                v.mean(),
                v.std(ddof=1) / np.sqrt(len(v)),
                m.mean(),
                m.std(ddof=1) / np.sqrt(len(m)),
            ),
        )
    print("Individual X", [round(float(np.mean(x[:, 0])), 4) for x in data])
    print("Sign ratio", np.sum(z[:, 0]) / np.sum(z[:, -1]))
