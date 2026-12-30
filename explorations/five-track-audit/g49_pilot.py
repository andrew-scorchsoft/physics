"""Optional single-seed replay. The original sampler writes into a temporary directory."""

import sys
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "papers/gravity/gravity-49/reviews/audit-v4"
    ),
)
import newmc


def replay():
    # At C=1, k=2, h=8 the shift adds 2 - T3/2 to the bosonic action.
    original = newmc.get
    signs = np.tile([1, 1, -1, -1], 2)

    def shifted(x, final=False):
        w = x[:, 36:]
        delta = 2 - (w * w * signs).sum(axis=1) / 2
        if final:
            pf, action = original(x, True)
            return pf, action + delta
        action, gradient = original(x)
        gradient[:, 36:] -= w * signs
        return action + delta, gradient

    with TemporaryDirectory() as work, chdir(work):
        try:
            newmc.get = shifted
            newmc.run(712, 240, 100, 4)
            with np.load("mc712.npz") as sample:
                assert sample["weights"].shape == (240,)
        finally:
            newmc.get = original


if __name__ == "__main__":
    replay()
