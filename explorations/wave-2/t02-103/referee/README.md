# Referee code

Set `OMP_NUM_THREADS=1` and run from this folder. Needs numpy and python-flint.

- `python stage3.py 2`: claim 1 with separate code, for every label dropped (about a minute). The "six-field local" figure it prints includes 5 vanishing combinations for each component with Levi-Civita terms, so 36 means 6 and 20 means 0.
- `python refl.py`: five-field counts and claim 1 with reflection or tied helicities.
- `python claim2.py ../data/solution-K6-label1.npz ../scripts`: my tests of a saved solution. `claim2b.py` and `claim2c.py` take the same arguments and test the mirror image and reflection symmetry.
- `python mirror6.py ../scripts 6 4 out.npz`: the search at Tr D¹²F⁴ with reflection imposed (about 11 minutes, 1.4 GB). Add `nomirror` for the control (about 25 minutes, up to 4 GB).
- `python mircheck.py out.npz ../scripts`: tests a solution saved by `mirror6.py`.
- `python nosu3.py ../scripts`: claim 1 without SU(3).
- `python sixcount.py`: six-field terms over all leg patterns.
- `OUTPUT.txt`: output of the long runs.
