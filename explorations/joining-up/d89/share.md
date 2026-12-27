# Can one channel cover many alternatives?

**NUMERICAL, 27 December 2026.** The attack tested a single use on a subspace with one vacuum and m orthogonal alternatives. Each alternative can be a distinct pair in two previously empty modes. The response is the output coherence from that pair to the common vacuum. These are matrices on a code. They do not model a local field dynamics or identify m with a boost volume.

To reproduce, run `OPENBLAS_NUM_THREADS=1 python share.py` and `OPENBLAS_NUM_THREADS=1 python share_noise.py` here. Both need NumPy. The scripts diagonalise a partial transpose on the helper. Below total dimension 120 they independently transpose the output blocks and use singular values to check the trace norm.

## Common loss

The coherent Kraus operator has diagonal (1, r, …, r). The others erase individual alternatives to the vacuum with amplitude √(1−r²). We took r = 0.3. The vacuum stays exactly dark. We tried three maximally entangled inputs, varying the subspace entangled with the helper.

| m | Vacuum and one rail, N | Vacuum and all rails, N | Only rails, N | Only rails, log₂(1+2N) |
|---:|---:|---:|---:|---:|
| 1 | .045 | .045 | 0 | 0 |
| 2 | .045 | .090 | .045 | .124328 |
| 4 | .045 | .180 | .135 | .344829 |
| 8 | .045 | .360 | .315 | .704872 |
| 16 | .045 | .720 | .675 | 1.232661 |
| 32 | .045 | 1.440 | 1.395 | 1.922198 |

The balanced qubit is not optimal. At vacuum weight .80 on a .01 grid we obtained .0596021. A fixed helper can miss growth seen by larger helpers. None of 250 random residual isometries at each of m = 2, 4 and 8 beat common loss on the balanced qubit. The isometries use a joint output and an unseen environment, allow complex amplitudes and keep the coherent Kraus operator fixed.

## Structured replacement

A better attack on the joint probe sends a fraction z of erasures to a uniformly random alternative instead of the vacuum. We minimised the full normalised Choi negativity over a .02 grid for z.

| m | z | Full N | Balanced qubit N | Only rails N |
|---:|---:|---:|---:|---:|
| 2 | .20 | .071797 | .053847 | 0 |
| 4 | .40 | .106097 | .066311 | 0 |
| 8 | .78 | .196108 | .108080 | .004462 |
| 16 | .96 | .515625 | .141176 | .265500 |

Thus multiplying the common-loss qubit value by m can overstate the full Choi negativity, even though every alternative has the same response as before. This is not a minimisation over all channels or a maximisation over all inputs. A bound with a finite offset or a different large-m slope could survive. The unresolved question for fields is which joint input is forced by the specified packet responses.
