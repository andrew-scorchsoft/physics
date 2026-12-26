# Dead ends

- **One fixed trial function.** Using the isothermal mode as a function of `v = Gm/(r s²)` in the energy test, with or without a power of the scale, isn't enough. The leftover integrand has the wrong sign close to the isothermal curve.
- **The homology displacement `xi = r - m/(dm/dr)`.** It gives an exact identity, but one term has the wrong sign where the softness times `v` is above 2, so it says nothing about strong density jumps.
- **A formula for `c(v)` in STRONGER.md that needs no computer.** With `w = U - u` and `P = 2U - v`, these all fail: `B(1 + kw)`, `B(U/u)^k`, `B + kPw`, `B + kPw/(U-1)`, `B + kPw/u` and `B + kvPw`.

- **Turning the limit into one on temperature by multiplying by gamma.** It gives the wrong number both ways. Gas with one temperature and one composition can't pass 2.5176 however it responds, so 4.06, the figure for gamma = 5/3, is far too high. A ball of constant density has GM/(R c_T²) = 5 on average, above 4.06. Hot centres and heavy outer layers both break the simple rule.
