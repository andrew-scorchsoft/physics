"""Propagate SPECTRAL.md enclosures to matched probabilities. python-flint 0.9.0."""
from flint import arb, ctx


def verify():
    ctx.prec = 96
    # Use monotone endpoints. Wide balls are unnecessary for this calculation.
    ml, mh = arb("5.23"), arb("5.46")
    cl, ch = arb("1.12"), arb("1.23")
    assert cl**2/mh > arb("0.229") and ch**2/ml < arb("0.290")
    assert ml.log()/(4*arb("1.259323973")) > arb("0.328")
    assert mh.log()/(4*arb("1.259323971")) < arb("0.338")
    assert 1-(ch-1)**2/(ml-2*ch+1) > arb("0.985")

    def prob(t):
        return (t/arb(2).sqrt()).erf()

    vol = prob(1)
    lo, hi = prob(1/mh), prob(1/ml)
    conditional = prob(1/(1-arb("0.290")**2).sqrt())
    for label, a, b, left, right in [
        ("Volume", vol, vol, "0.682", "0.683"),
        ("Count", lo, hi, "0.145", "0.152"),
        ("Both", lo*vol, hi*conditional, "0.099", "0.107"),
        ("Volume only", vol-hi*conditional, vol-lo*vol, "0.575", "0.584"),
        ("Count only", lo*(1-conditional), hi*(1-vol), "0.043", "0.049"),
        ("Neither", (1-vol)*(1-hi), 1-vol-lo*(1-conditional), "0.269", "0.275"),
    ]:
        assert a > arb(left) and b < arb(right)
        print(label, "between", left, "and", right)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    verify()
