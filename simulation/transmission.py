"""WITHIN-HOUSEHOLD TRANSMISSION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Simulates who infects whom, and when, inside one household.
Transmission is a time-inhomogeneous Poisson process (TIPP),
simulated by thinning.

@author: Stephanie Pearce, University of Oxford
@date: 09-12-2026
"""

import tomllib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from simulation.withinhost import Trajectory, load_trajectory

CONFIG_PATH = Path(__file__).resolve().parents[1] / "config" / "transmission.toml"


# Fixed parameters
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def beta_w_from_sar(sar, area):
    """beta_w = -ln(1 - SAR) / A_L.

    Exact for a two person household. For larger households,
    a constant beta_w raises the per-contact SAR [TBC].
    """
    if not 0 < sar < 1:
        raise ValueError("sar must be between 0 and 1")
    if area <= 0:
        raise ValueError("area must be positive")
    return float(-np.log(1 - sar) / area)


@dataclass(frozen=True)
class Transmission:
    """Transmission parameters: beta_w and the viral-load trajectory L(tau)."""
    beta_w: float              # per day per log10 copies/mL
    trajectory: Trajectory

    def __post_init__(self):
        if self.beta_w <= 0:
            raise ValueError("beta_w must be positive")
        if self.trajectory.floor < 0:
            raise ValueError("trajectory floor must be 0 or above")

    def pair_rate(self, tau):
        """lambda_{i→j} = beta_w * L_i(tau_i), the rate from infected
        person i to susceptible person j, at infection age tau_i (days).

        The rate is 0 outside 0 <= tau <= t_c as floor = 0.
        """
        tau = np.asarray(tau, dtype=float)
        infectious = (tau >= 0) & (tau <= self.trajectory.t_clear)
        return np.where(infectious, self.beta_w * self.trajectory.log10_vl(tau), 0.0)


# Household rates (depending on household state at time t)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def infector_rates(t, t_inf, n_s, params):
    """lambda_i(t) = n_s(t) * beta_w * L_i(t - t_i), one value per infected person."""
    return n_s * params.pair_rate(t - np.asarray(t_inf, dtype=float))


def total_rate(t, t_inf, n_s, params):     # not used to simulate; tests and plotting
    """lambda_total(t) = sum over infected people of lambda_i(t)."""
    return infector_rates(t, t_inf, n_s, params).sum()


def infector_probs(t, t_inf, params):      # not used to simulate; tests and plotting
    """P(i is the infector | event at t) = L_i / sum over k of L_k."""
    rates = params.pair_rate(t - np.asarray(t_inf, dtype=float))
    return rates / rates.sum()


def count_infectious(t, t_inf, params):
    """n_inf(t): number of infected people with 0 <= tau_i <= t_c."""
    tau = t - np.asarray(t_inf, dtype=float)
    return int(np.count_nonzero((tau >= 0) & (tau <= params.trajectory.t_clear)))


def rate_bound(n_s, n_inf, params):
    """lambda_max = beta_w * L_max * n_s(t) * n_inf(t)"""
    return params.beta_w * params.trajectory.vl_peak * n_s * n_inf


# Thinning algorithm to simulate TIPP transmission in one household
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

@dataclass(frozen=True)
class HouseholdOutbreak:
    """Result for one household. Arrays are in the order of infection."""
    n_h: int
    t_inf: np.ndarray      # infection time t_i of each infected person (days)
    infector: np.ndarray   # index of the infector; -1 = infected from the community

    @property
    def final_size(self):
        """Number of people infected, including the index case."""
        return len(self.t_inf)


def simulate_household(n_h, params, rng, seed_times=(0.0,)):
    """Simulate transmission in one household of size n_h by thinning."""
    if n_h < 1:
        raise ValueError("n_h must be at least 1")
    seeds = np.sort(np.asarray(seed_times, dtype=float))
    if seeds.size == 0:
        raise ValueError("give at least one seed time")

    t_inf = np.empty(n_h)
    infector = np.empty(n_h, dtype=int)
    k = 0           # number infected so far, n_h - n_s(t)
    s = 0           # index of the next seeding event
    t = seeds[0]    # household time (days)

    while k < n_h:
        n_s = n_h - k
        t_next_seed = seeds[s] if s < seeds.size else np.inf
        n_inf = count_infectious(t, t_inf[:k], params)

        # Stop test, or jump to the next seeding event.
        if n_inf == 0:
            if np.isinf(t_next_seed):
                break
            t = t_next_seed
            t_inf[k], infector[k] = t, -1
            k += 1
            s += 1
            continue

        # Waiting time: Δt = -ln(U1) / lambda_max. 1 - random() lies in (0, 1], so ln(0) cannot occur.
        lambda_max = rate_bound(n_s, n_inf, params)
        u1 = 1.0 - rng.random()
        t_candidate = t - np.log(u1) / lambda_max

        # A seeding event comes first. The process has no memory of the
        # discarded candidate, so restarting from the seeding time is exact.
        if t_candidate >= t_next_seed:
            t = t_next_seed
            t_inf[k], infector[k] = t, -1
            k += 1
            s += 1
            continue

        t = t_candidate
        rates = infector_rates(t, t_inf[:k], n_s, params)
        lambda_total = rates.sum()

        # Accept/reject with a new U2
        u2 = rng.random()
        if u2 < lambda_total / lambda_max:
            i = rng.choice(k, p=rates / lambda_total)
            t_inf[k], infector[k] = t, i
            k += 1
        # On rejection: return to the waiting time step with a new U1.

    return HouseholdOutbreak(n_h=n_h, t_inf=t_inf[:k].copy(), infector=infector[:k].copy())


# Config
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def load_target_sar(path=CONFIG_PATH):
    """Read target_sar from the [transmission] table of config/transmission.toml."""
    with open(path, "rb") as f:
        return tomllib.load(f)["transmission"]["target_sar"]


def load_transmission(variant, sar=None, path=CONFIG_PATH):
    """Build Transmission for one variant.

    sar=None reads target_sar from config/transmission.toml.
    """
    trajectory = load_trajectory(variant)
    if sar is None:
        sar = load_target_sar(path)
    return Transmission(beta_w=beta_w_from_sar(sar, trajectory.area), trajectory=trajectory)
