import matplotlib.pyplot as plt
import numpy as np

from simulation.withinhost import load_trajectory

VARIANTS = ["prealpha", "alpha", "delta_unvac", "delta_vac"]

tau = np.linspace(-1, 20, 1000)     # infection age (days)
fig, ax = plt.subplots()
for variant in VARIANTS:
    traj = load_trajectory(variant)
    ax.plot(tau, traj.log10_vl(tau),
            label = f"{variant}: t_p = {traj.t_peak:.2f} days, t_c = {traj.t_clear:.2f} days")

ax.set_xlabel(r"Infection age $\tau$ (days)")
ax.set_ylabel(r"Log$_{10}$ viral load (copies/mL)")
ax.legend()
ax.grid(True)
plt.show()
            