"""Lower bounds only. Inputs from the spin tests, no string integration."""
from itertools import product
from fractions import Fraction

# (physical grade, undotted degree) below are lower bounds, allowing
# deliberately cheap hard terms. Higher terms cannot improve a budget.
top_photon = [(0, 4), (1, 3), (2, 0)]
hard = [[(0, 8), (3, 7), (4, 0)],
        [(a+c,b+d) for (a,b),(c,d) in product(top_photon, repeat=2)] + [(4, 0)]]
vac = [(0, 0), (-2, 6)]
# A signed isolated phase costs >=4. Its degree excludes it at the end.
spectator = dict(pair=(4,0), phase=(4,0), lifted=(3,7),
                 two_lifted=(6,6), joined=(8,0))
for row in hard:
    lead = [(a,b,c,d) for (a,b),(c,d) in product(row,vac)
            if a+c<=0 and b+d<=8]
    assert lead == [(0,8,0,0)]
    fits = [(key,a,b,c,d) for (a,b),(c,d) in product(row,vac)
            for key,(e,f) in spectator.items() if a+c+e<=4 and b+d+f<=8]
    assert fits == [('pair',0,8,0,0), ('phase',0,8,0,0)]
    # Negative M would let two mixed sources hit grade four.
    assert any(a-4+4<=4 and b==0 for a,b in row)

# Regraded single and double dilatino replacements. Each saves one
# or two undotted slots at a cost of two. Allow any further source
# to restore one at cost three, or a vacuum to restore two at cost >2.
def fits(vacuum_two):
    return [(single,double,source,vacuum)
            for single,double,source,vacuum in product(range(3),repeat=4)
            if single+double and single+2*double==source+2*vacuum
            and 2*(single+double)+3*source+vacuum_two*vacuum<=4]

assert fits(3)==[] and fits(2)==[(0,1,0,1)]
# A two-spectator packet and finite splits determine the zero-to-one
# increment by subtraction. Unknown additive hard part cancels.
for n in range(3):
    c=Fraction(5,7)
    R=Fraction(2,11)*(1+n)
    y=[R+j*c for j in range(7+n)]
    steps=[y[2]-y[0]-(y[2]-y[1])]+[b-a for a,b in zip(y[1:],y[2:])]
    assert steps==[c]*(6+n)
print("Two hard budgets, negative-mass and flavour controls, 21 increments pass")
