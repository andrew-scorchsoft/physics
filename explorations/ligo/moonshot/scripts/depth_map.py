"""Which steps does the published GW250114 search rule out, if the ladder sits at a given depth?

Depth is the round-trip travel time from the light ring to the ladder. Inputs that aren't ours:
  12 to 300 ms searched; limit on the share returned 0.059 overall, 0.077 at the least favourable
  delay; a surface one Planck length out has a 292 ms round trip       arXiv:2610.12429
  level width/spacing = 0.3645/alpha at spin 0.6725                    arXiv:2007.13761, eq. 6
  level width/spacing = (9 pi/20 alpha^2) F, F read off fig. 1 as 4.5 (3.5 to 5.5)
                                                                       arXiv:1909.01254, eq. 13, 25
Assumes the zero-area line, a coherent linear response and that paper's plunge normalisation.
"""
import csv, os
import numpy as np
import kerr_ladder as K

MS = K.M_F*K.MSUN_S*1e3
LIMIT, PLANCK_M = 0.077, 1.616255e-35
KAPPA_MS = MS/K.kappa(K.CHI)
WIDTHS = {"2007.13761": lambda a: K.alpha_crit(K.CHI)/a,
          "1909.01254": lambda a, F=4.5: 9*np.pi*F/(20*a**2)}


def T_ms(a): return K.delay(a, K.CHI)*MS
def returned(a, model, **k): return np.exp(-2*np.pi*WIDTHS[model](a, **k))


def round_trip(ds_m):
    """Round trip to a surface a proper distance ds_m outside the horizon (2610.12429's relations)."""
    M = K.M_F*1476.625; s = np.sqrt(1 - K.CHI**2); eps = (ds_m/M/(2*(1 + s)))**2*2*s
    return KAPPA_MS*np.log(2/eps)


PLANCK = round_trip(PLANCK_M)


def excluded(a, depth, model, limit=LIMIT, **k):
    d = T_ms(a) + depth
    return (d >= K.WIN_MS[0]) & (d <= K.WIN_MS[1]) & (returned(a, model, **k) > limit)


def smallest_step(limit, model, F=4.5):
    """Below this the lines are too wide for the return to beat the limit."""
    L = np.log(1/limit)
    return 2*np.pi*K.alpha_crit(K.CHI)/L if model == "2007.13761" else np.sqrt(2*np.pi*9*np.pi*F/20/L)


def main():
    rows = []
    for name, a in K.ALPHAS:
        T = T_ms(a)
        rng = lambda ok: f"{max(0, 12 - T):.0f} to {300 - T:.0f}" if ok else "none"
        rows.append([name, round(a, 3), round(T, 2), round(returned(a, "2007.13761"), 3), round(returned(a, "1909.01254"), 3),
                     round(returned(a, "1909.01254", F=3.5), 3), round(returned(a, "1909.01254", F=5.5), 3),
                     rng(returned(a, "2007.13761") > LIMIT), rng(returned(a, "1909.01254", F=5.5) > LIMIT),
                     round(T + PLANCK, 1), bool(excluded(a, PLANCK, "2007.13761"))])
    with open(os.path.join(K.OUT, "depth_map.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["step", "alpha", "T_ms", "return_2007.13761", "return_1909.01254", "return_1909.01254_F3.5", "return_1909.01254_F5.5",
                    "excluded_round_trips_ms_2007.13761", "excluded_round_trips_ms_1909.01254", "delay_at_planck_depth_ms", "excluded_at_planck_depth"])
        w.writerows(rows)
    T8 = T_ms(8*np.pi)*8*np.pi
    res = dict(planck_round_trip=PLANCK, step_excluded_at_planck_depth_above=T8/(300 - PLANCK),
               whole_hole_planck_max_step=T8/PLANCK, whole_hole_planck_max_step_no_zero_line=T8/2/PLANCK,
               top_step_at_zero_depth=T8/12)
    for lim in (.059, .077):
        res[f"smallest step, 2007.13761, {lim}"] = smallest_step(lim, "2007.13761")
        for F in (3.5, 4.5, 5.5): res[f"smallest step, 1909.01254, F={F}, {lim}"] = smallest_step(lim, "1909.01254", F)
    # if the levels are the whole hole's, how far out must the change from an ordinary hole be?
    for n, a in K.ALPHAS[:3]:
        for lab, t in (("T", T_ms(a)), ("T/2", T_ms(a)/2)):
            res[f"whole hole, {n}, deepest surface for {lab}, metres"] = PLANCK_M*np.exp((PLANCK - t)/(2*KAPPA_MS))
    return rows, res


def plot():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ink, soft, bg = "#0b0b0b", "#52514e", "#fcfcfb"
    a = np.geomspace(.5, 130, 1400); d = np.linspace(0, 330, 1100); A, D = np.meshgrid(a, d)
    one = excluded(A, D, "2007.13761"); both = one & excluded(A, D, "1909.01254", F=5.5)
    fig, ax = plt.subplots(figsize=(8.4, 5.6), dpi=160, facecolor=bg); ax.set_facecolor(bg)
    light, dark = "#a9cbf3", "#257de0"
    ax.contourf(A, D, one.astype(float), levels=[.5, 1.5], colors=[light])
    ax.contourf(A, D, both.astype(float), levels=[.5, 1.5], colors=[dark])
    ax.axhline(PLANCK, color=ink, lw=2)
    ax.text(1.0, PLANCK + 12, "Ladder one Planck length outside the horizon (293 ms)", color=ink, fontsize=9, bbox=dict(fc=bg, ec="none", pad=1.5))
    ax.plot(a, T_ms(a), color=ink, lw=1.6, ls=(0, (5, 3)))
    for (n, v), y in zip(K.ALPHAS[:3] + K.ALPHAS[4:5], (150, 118, 86, 150)):
        ax.axvline(v, color=soft, lw=.8, ls=":")
        ax.text(v*1.03, y, n, color=ink, fontsize=9, bbox=dict(fc=bg, ec="none", pad=1.5, alpha=.92))
    ax.set(xscale="log", xlim=(.5, 130), ylim=(0, 330), xlabel="Size of one area step (Planck areas)",
           ylabel="Round trip from the light ring to the ladder (ms)")
    ax.set_xticks([.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"]); ax.minorticks_off()
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#c3c2b7")
    ax.tick_params(colors=soft); ax.xaxis.label.set_color(soft); ax.yaxis.label.set_color(soft)
    ax.set_title("Which steps GW250114 rules out depends on where the ladder sits", loc="left", color=ink, fontsize=12, pad=12)
    ax.legend(handles=[Patch(fc=dark, label="Excluded with either set of published line widths"),
                       Patch(fc=light, label="Excluded only with the narrower widths (2007.13761)"),
                       Line2D([], [], color=ink, lw=1.6, ls=(0, (5, 3)), label="Return time T. Above it, the steps can't be those of the whole hole")],
              loc="upper center", bbox_to_anchor=(.5, -.13), ncol=1, frameon=False, fontsize=9, labelcolor=ink)
    fig.savefig(os.path.join(K.OUT, "depth_map.png"), bbox_inches="tight", facecolor=bg)


if __name__ == "__main__":
    rows, res = main(); plot()
    for r in rows: print(r)
    for k, v in res.items(): print(f"{k}: {v:.4g}")
