"""Reproduce the constant-expansion-history examples and their figure (Python 3)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp


def example(initial_ratio, grid):
    # Units M = H0 = b = 1. The reference fractions are illustration inputs.
    def dust(n):
        return 3 * 0.25 * np.exp(-3 * n)

    def hubble(n):
        return np.sqrt(0.30 * np.exp(-3 * n) + 0.70)

    def velocity(n, chi):
        return np.sqrt(dust(n) * (1 - 1 / chi))

    def equation(n, chi):
        return velocity(n, chi) / hubble(n)

    sol = solve_ivp(equation, (grid[0], grid[-1]), [initial_ratio], t_eval=grid,
                    rtol=2e-12, atol=1e-13, method="DOP853")
    if not sol.success:
        raise RuntimeError(sol.message)
    chi = sol.y[0]
    v = velocity(grid, chi)
    phase = dust(grid) / chi
    potential = 3 * 0.70 + 0.5 * v**2
    hubble_rebuilt = np.sqrt((3*0.05*np.exp(-3*grid) + phase + v**2/2 + potential)/3)

    # Independent finite differences along the monotone path for the radial equation.
    h = hubble(grid)
    acceleration = h * np.gradient(v, grid, edge_order=2)
    potential_gradient = np.gradient(potential, chi, edge_order=2)
    source = phase / chi
    terms = [acceleration, 3*h*v, potential_gradient, -source]
    residual = np.abs(sum(terms))/np.maximum(1., sum(np.abs(term) for term in terms))
    return chi, hubble_rebuilt, v**2/(v**2/2 + potential)-1, max(residual[2:-2])


if __name__ == "__main__":
    fine_grid = np.linspace(np.log(0.25), 0, 1601)
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.55), layout="constrained")
    colours = ("#176477", "#9c4c25")
    for start, colour in zip((1.2, 1.8), colours):
        chi, h, w, res = example(start, fine_grid)
        _, _, _, coarse = example(start, fine_grid[::2])
        expected_h = np.sqrt(.30*np.exp(-3*fine_grid)+.70)
        h_error = np.max(np.abs(h/expected_h-1))
        assert h_error < 1e-12 and res < 3e-6 and res < .27*coarse
        print(f"initial chi/b {start:.1f}: final phase fraction {1/chi[-1]:.6f}, "
              f"final radial w {w[-1]:.6f}, H error {h_error:.2g}, "
              f"radial residual {res:.3g} (coarse {coarse:.3g})")
        for ax, vals in zip(axes, (1/chi, w)):
            ax.plot(np.exp(fine_grid), vals, color=colour, lw=2,
                    label=rf"$\chi_i/b={start}$")
    for ax, label in zip(axes, (r"$\rho_\theta/\rho_c^{\rm ref}$", r"$w_\chi$")):
        ax.set(xlabel="Scale factor  a", ylabel=label, xlim=(.25,1))
        ax.grid(axis="y", alpha=.2)
        ax.spines[["right","top"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(Path(__file__).with_name("designer.pdf"),
                metadata={"CreationDate":None,"ModDate":None})
