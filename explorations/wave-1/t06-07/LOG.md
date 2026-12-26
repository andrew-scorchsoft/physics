# T06-07 working log

All entries 2026-12-26.

## 1. Reading

- Opened as source text: arXiv 2303.07358, 2403.00051, 2408.05549, 2503.19646, 2601.20962, 2509.07058, 2611.39093.
- KNOWN (2303.07358, eq. for gamma; 2503.19646, "Results for 4D"): in D=4 the four-derivative terms do not shift
  the static tidal exponents of extremal Reissner-Nordstrom (RN). So a "finite matrix of published shifts" is a zero matrix in D=4.
  Any obstruction must come from logarithms.
- KNOWN, but unpublished: 2611.39093 (Discussion) says four-derivative corrections "leave the exponents unshifted but break
  the integrability, and then even linear tides produce a logarithm", citing a Letter "in preparation, 2026" that we could not find.
  So the four-derivative logarithm itself is not ours. The inverse question (which theories avoid it?) isn't asked there.
- 2601.20962 computes logs far from the hole (running Love numbers) in the parity-odd sector. That's a different log: ln r, not ln(r-r_h).

## 2. Kill test, written before running

Count on-shell independent photon-graviton terms from self-dual (chiral) building blocks W+, W-, F+, F-:
3 at four derivatives, 11 at six (parity even). For each, compute the exact obstruction to a smooth corrected tide.

- Kill: some nonzero combination of coefficients has zero obstruction for every l tested, and a reason why it's zero for all l.
- Planted failure the test must detect: operators that are pure field redefinitions or topological (R^2, Ric^2, Gauss-Bonnet) must
  come out as exact zeros, and a duplicated operator must reduce the rank by one.
- Reproduction: D=4 zero shifts for d1..d8, and the nonzero D=5 shift of 2303.07358.

Method: if h1 is a regular tide and h2 a singular static solution of the same l, any smooth corrected solution forces
Res_{horizon} [ second variation of the action correction (h1,h2) + background shift term ] = 0, because the left side is
the residue of a total derivative. The residue is a rational number, so there is nothing to round.
