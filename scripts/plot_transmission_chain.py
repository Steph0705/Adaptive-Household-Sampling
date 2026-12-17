import matplotlib.pyplot as plt
import numpy as np

from simulation.transmission import load_transmission, simulate_household

VARIANT = "alpha"
SEED = 30                   # change to see different households
SCENARIOS = [               # (n_h, seed_times in days)
    (10, (0, 2)),
]
CURVE_HEIGHT = 0.75         # height of the peak, where 1 = gap between rows

# Load the parameters and build one curve, shared by every infected person
params = load_transmission(VARIANT)
traj = params.trajectory
scale = CURVE_HEIGHT / traj.vl_peak             # log10 viral load -> row height
tau = np.linspace(0, traj.t_clear, 500)         # infection age (days)
curve = scale * traj.log10_vl(tau)

rng = np.random.default_rng(SEED)
fig, axes = plt.subplots(len(SCENARIOS), 1, sharex = True, figsize = (9, 11),
                         height_ratios = [n_h for n_h, _ in SCENARIOS], squeeze = False)
axes = axes[:, 0]

# One panel per household
for ax, (n_h, seed_times) in zip(axes, SCENARIOS):
    outbreak = simulate_household(n_h, params, rng, seed_times)

    # One row per household member, infected or not
    for row in range(n_h):
        ax.axhline(row, color = "lightgrey", linewidth = 1, zorder = 1)

    # Person j is infected at t_j by person i
    for j, (t_j, i) in enumerate(zip(outbreak.t_inf, outbreak.infector)):
        ax.fill_between(t_j + tau, j, j - curve, color = "tab:blue", alpha = 0.15, linewidth = 0)
        ax.plot(t_j + tau, j - curve, color = "tab:blue", linewidth = 2)

        if i == -1:     # infected from the community
            ax.plot(t_j, j, "D", color = "dimgrey", markersize = 7, zorder = 4)
        else:           # infected by person i, at infection age tau_i
            tau_i = t_j - outbreak.t_inf[i]
            y_i = i - scale * traj.log10_vl(tau_i)
            ax.plot(t_j, y_i, "o", color = "tab:red", zorder = 4)
            ax.annotate("", xy = (t_j, j), xytext = (t_j, y_i), zorder = 3,
                        arrowprops = dict(arrowstyle = "-|>", color = "tab:red",
                                          linewidth = 1.5, shrinkA = 0, shrinkB = 0))

    # Row names, with person 1 at the top
    names = [f"Person {j + 1}" if j < outbreak.final_size else "Not infected" for j in range(n_h)]
    ax.set_yticks(range(n_h), names)
    ax.invert_yaxis()
    ax.tick_params(axis = "y", length = 0)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.set_title(f"{n_h} people, seeding events: {len(seed_times)}", loc = "left", fontsize = 11)

axes[-1].set_xlabel(r"Household time $t$ (days)")
fig.tight_layout()

plt.show()