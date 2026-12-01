import matplotlib.pyplot as plt
import numpy as np

from simulation.withinhost import load_trajectory

VARIANTS = ["prealpha", "alpha", "delta_unvac", "delta_vac"]
COLOURS = dict(zip(VARIANTS, plt.cm.plasma(np.linspace(0, 0.85, len(VARIANTS)))))
XLABEL = r"Infection age $\tau$ (days)"
YLABEL = r"Log$_{10}$ viral load (copies/mL)"

tau = np.linspace(-1, 20, 1000)     # infection age (days)

# Load and evaluate each trajectory once
trajs = {v: load_trajectory(v) for v in VARIANTS}
log_vl = {v: trajs[v].log10_vl(tau) for v in VARIANTS}

def label(v):
    return f"{v}: t_p = {trajs[v].t_peak:.2f} days, t_c = {trajs[v].t_clear:.2f} days"

# Plot log10 viral load curves for each variant on same plot
fig1, ax = plt.subplots(figsize = (8, 5))
for v in VARIANTS:
    ax.plot(tau, log_vl[v], color = COLOURS[v], label = label(v), linewidth = 2)
ax.set_xlabel(XLABEL)
ax.set_ylabel(YLABEL)
ax.legend()
fig1.tight_layout()

# Plot log10 viral load curve for each variant in its own panel
fig2, axes = plt.subplots(2, 2, sharex = True, sharey = True, figsize = (10, 8))
for ax, v in zip(axes.flat, VARIANTS):
    ax.plot(tau, log_vl[v], color = COLOURS[v], linewidth = 2)
    ax.set_title(label(v).replace(": ", "\n", 1), fontsize = 10)
fig2.supxlabel(XLABEL)
fig2.supylabel(YLABEL)
fig2.tight_layout()

plt.show()   # output both figures
