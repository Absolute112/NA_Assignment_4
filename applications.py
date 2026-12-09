# Problem 2 - pendulum (A), heart (B), solar (C)
# plots get saved in figures/
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from newton_cotes import (CountedFunction, composite_simpson, composite_trapezoid,
                          simpson_data, trapezoid_data)
from bisection import bisection

FOLDER = Path(__file__).resolve().parent
FIGURES = FOLDER / "figures"


# ----- Application A: the pendulum clock -----

L = 0.994          # rod length in m
G = 9.81           # m/s^2
DAY = 86400        # seconds in a day


def make_integrand(k):
    """Build the integrand of K(k), which is 1 / sqrt(1 - k^2 sin^2(phi)).

    Parameters:
        k: sin(theta0 / 2), has to be between 0 and 1
    Returns:
        a function of phi that works on numpy arrays
    Raises:
        ValueError if k isn't in [0, 1)
    Example:
        make_integrand(0.0)(np.array([0.0, 1.0]))   # array([1., 1.])
    """
    if not (math.isfinite(k) and 0 <= k < 1):
        raise ValueError("k has to be in [0, 1)")
    return lambda phi: 1 / np.sqrt(1 - (k * np.sin(phi)) ** 2)


def get_K(k, rule=composite_simpson, tol=1e-10, max_n=2 ** 22):
    """Work out K(k) by doubling n until two results in a row agree within tol.

    Parameters:
        k: sin(theta0 / 2)
        rule: composite_simpson or composite_trapezoid
        tol: how close two results in a row need to be
        max_n: give up if n gets bigger than this
    Returns:
        (K, n): the answer and the n it stopped at
    Raises:
        ValueError if k or tol is invalid
        RuntimeError if it still hasn't settled by max_n
    Example:
        get_K(0.0)   # (1.5707963267948966, 4)
    """
    if not (math.isfinite(tol) and tol > 0):
        raise ValueError("tol has to be positive")
    f = make_integrand(k)
    n = 2
    old = rule(f, 0, math.pi / 2, n)
    while n < max_n:
        n = n * 2
        new = rule(f, 0, math.pi / 2, n)
        if abs(new - old) < tol:   # two in a row agree, good enough
            return new, n
        old = new
    raise RuntimeError(f"K({k}) didn't settle down by n = {max_n}")


def period_ratio(angle, tol=1e-10):
    """T / T0 for a swing of `angle` degrees.

    T = 4 sqrt(L/g) K and T0 = 2 pi sqrt(L/g), so T / T0 = 2K / pi and the
    length and g cancel out.

    Parameters:
        angle: amplitude in degrees, between 0 and 180
        tol: passed on to get_K
    Returns:
        (ratio, n): T / T0 and the final n Simpson used
    Raises:
        ValueError if the angle isn't between 0 and 180
    Example:
        round(period_ratio(10)[0], 6)   # 1.001907
    """
    if not (math.isfinite(angle) and 0 < angle < 180):
        raise ValueError("the angle has to be between 0 and 180 degrees")
    k = math.sin(math.radians(angle) / 2)
    K, n = get_K(k, tol=tol)
    return 2 * K / math.pi, n


def seconds_lost(angle):
    """How many seconds a day the clock falls behind at this amplitude.

    The clock assumes every swing takes T0, but each one really takes T, so
    after a real day it only shows DAY * T0 / T seconds.

    Parameters:
        angle: amplitude in degrees
    Returns:
        seconds lost per day
    Raises:
        ValueError if the angle isn't between 0 and 180
    Example:
        round(seconds_lost(10), 1)   # 164.5
    """
    ratio, _ = period_ratio(angle)
    return DAY * (1 - 1 / ratio)


def find_one_percent_angle(tol=1e-4):
    """Find the angle where T is 1% longer than T0, using our bisection.

    Solves T/T0 - 1.01 = 0 between 1 and 90 degrees. Inside, the integral is
    done to 1e-12 so it doesn't mess with bisection's 1e-4 tolerance.

    Parameters:
        tol: bisection stops when the interval is smaller than this (degrees)
    Returns:
        the dict bisection() gives back; "root" is the angle in degrees
    Raises:
        ValueError from bisection if the endpoints don't bracket the root
    Example:
        round(find_one_percent_angle()["root"], 2)   # 22.81
    """
    def how_far_off(angle):
        ratio = period_ratio(angle, tol=1e-12)[0]
        return ratio - 1.01

    # at 1 degree it's way under 1%, at 90 it's way over, so the answer is in between
    return bisection(how_far_off, 1.0, 90.0, tol=tol, error_type="interval")


def compare_at_179(angle=179.0, n=16, goal=1e-6, max_n=2 ** 22):
    """Trapezoid vs Simpson for K when the swing is almost all the way round.

    Parameters:
        angle: amplitude in degrees
        n: the n used for the first comparison
        goal: relative error we want to get under
        max_n: give up if n gets bigger than this
    Returns:
        dict with k, the reference K, and for each rule: its answer and
        relative error at n = 16, the n it needed to beat the goal, the points
        in that last run, and the points used over all the doubling
    Raises:
        RuntimeError if a rule never reaches the goal
    Example:
        compare_at_179()["Trapezoid"]["n_needed"]   # 512
    """
    k = math.sin(math.radians(angle) / 2)
    f = make_integrand(k)
    try:
        # scipy is only used to check our answer, which the assignment allows
        from scipy.special import ellipk
        true_K = float(ellipk(k * k))
    except ImportError:
        true_K = composite_simpson(f, 0, math.pi / 2, 2 ** 20)

    results = {"k": k, "true_K": true_K}
    for name, rule in [("Trapezoid", composite_trapezoid), ("Simpson", composite_simpson)]:
        at_16 = rule(f, 0, math.pi / 2, n)

        # keep doubling until the relative error is under the goal,
        # counting every point we evaluate along the way
        counted = CountedFunction(f)
        m = 2
        before = 0
        estimate = rule(counted, 0, math.pi / 2, m)
        while abs(estimate - true_K) / true_K >= goal:
            if m >= max_n:
                raise RuntimeError(f"{name} never got below {goal}")
            m = m * 2
            before = counted.count
            estimate = rule(counted, 0, math.pi / 2, m)

        results[name] = {"at_16": at_16,
                         "error_at_16": abs(at_16 - true_K) / true_K,
                         "n_needed": m,
                         "points_last_run": counted.count - before,
                         "points_total": counted.count}
    return results


def pendulum():
    """Do every part of Application A, print the answers and save both plots.

    Parameters: none
    Returns: nothing
    Raises: RuntimeError if an integral doesn't converge
    Example: pendulum()
    """
    print("Application A: pendulum clock")
    T0 = 2 * math.pi * math.sqrt(L / G)
    print("T0 =", round(T0, 6), "s")

    print("\n(a) angle, final n, T/T0, % longer than T0")
    angles = [5, 10, 20, 30, 45, 60, 90, 120, 150, 170, 179]
    percent_longer = []
    for angle in angles:
        ratio, n = period_ratio(angle)
        pct = 100 * (ratio - 1)
        percent_longer.append(pct)
        print(f"{angle} deg   n = {n}   T/T0 = {ratio:.10f}   {pct:.4f}%")

    fig, ax = plt.subplots(figsize=(8, 5))
    smooth = np.linspace(1, 179, 300)
    ax.semilogy(angles, percent_longer, "o-", label="Exact (composite Simpson)")
    ax.semilogy(smooth, 100 * np.radians(smooth) ** 2 / 16, "--",
                label=r"First series term $\theta_0^2/16$")
    ax.axhline(1, color="grey", linestyle=":", label="1% error")
    ax.set_xlabel(r"Amplitude $\theta_0$ (degrees)")
    ax.set_ylabel(r"How much longer $T$ is than $T_0$ (%)")
    ax.set_title("Small-angle formula vs the real period")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.savefig(FIGURES / "pendulum.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("\n(b) time lost")
    for angle in [10, 4]:
        lost = seconds_lost(angle)
        per_week = 7 * lost / 60
        print(f"{angle} deg: {lost:.2f} s per day, about {per_week:.2f} min per week")

    print("\n(c) where the small-angle formula is 1% off")
    found = find_one_percent_angle()
    angle = found["root"]
    print(f"{angle:.2f} degrees ({angle:.4f}), took {found['iterations']} bisection steps")
    print("check: T/T0 there is", round(period_ratio(angle)[0], 8))

    print("\n(d) 179 degrees")
    r = compare_at_179()
    print("k =", r["k"], " true K =", r["true_K"], "(scipy, only for checking)")
    for name in ["Trapezoid", "Simpson"]:
        s = r[name]
        print(f"{name}: K at n=16 is {s['at_16']:.10f}, relative error {s['error_at_16']:.3e}")
        print(f"  needs n = {s['n_needed']} for error < 1e-6, that's {s['points_last_run']} points "
              f"({s['points_total']} if you count all the doubling)")

    # f'(phi) for this integrand, to see what happens at the ends
    k = r["k"]

    def slope(phi):
        return k * k * math.sin(phi) * math.cos(phi) / (1 - (k * math.sin(phi)) ** 2) ** 1.5

    print(f"f'(0) = {slope(0):.2e}, f'(pi/2) = {slope(math.pi / 2):.2e}")
    print(f"peak of the integrand: {1 / math.sqrt(1 - k * k):.2f} at 179 deg vs "
          f"{1 / math.cos(math.radians(5)):.4f} at 10 deg")

    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for angle in (10, 179):
        f = make_integrand(math.sin(math.radians(angle) / 2))
        whole = np.linspace(0, math.pi / 2, 2000)
        close_up = np.linspace(math.pi / 2 - 0.1, math.pi / 2, 2000)
        left.semilogy(whole, f(whole), label=rf"$\theta_0$ = {angle}°")
        right.plot(close_up, f(close_up), label=rf"$\theta_0$ = {angle}°")
    left.set_title("Whole interval")
    right.set_title(r"Close up near $\varphi = \pi/2$")
    for ax in (left, right):
        ax.set_xlabel(r"$\varphi$ (rad)")
        ax.set_ylabel(r"$f(\varphi)$ (dimensionless)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend()
    fig.savefig(FIGURES / "pendulum_integrand.png", dpi=200)
    plt.close(fig)


# ----- Application B: the heart monitor -----

heart_time = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 22, 24])
heart_dye = np.array([0.00, 0.00, 0.00, 2.42, 5.96, 7.79, 7.85, 6.87, 5.49, 4.12, 2.96, 2.05,
                      1.39, 0.59, 0.24, 0.09, 0.03, 0.01, 0.00])
heart_dose = 5.0


def heart(time, dye, dose):
    """Print cardiac output using the real times and assumed 1 s times.

    Parameters: time is a list or array of sample times in s, dye is the
    matching list or array of concentrations in mg/L, and dose is in mg.
    Returns: None. The results are printed.
    Raises: ValueError if the samples are invalid or a dye integral is not positive.
    Example: heart([0, 1, 2], [0, 2, 0], 5.0)
    """
    trap = trapezoid_data(time, dye)
    sim = simpson_data(time, dye)
    wrong_time = np.arange(len(time))
    wrong_trap = trapezoid_data(wrong_time, dye)
    wrong_sim = simpson_data(wrong_time, dye)["value"]
    if min(trap, sim["value"], wrong_trap, wrong_sim) <= 0:
        raise ValueError("The dye integral must be positive.")
    trap_co = 60 * dose / trap
    sim_co = 60 * dose / sim["value"]
    wrong_trap_co = 60 * dose / wrong_trap
    wrong_sim_co = 60 * dose / wrong_sim
    trap_error = (wrong_trap_co - trap_co) / trap_co * 100
    sim_error = (wrong_sim_co - sim_co) / sim_co * 100
    bound = 0.005 * (time[-1] - time[0])
    gap = abs(trap - sim["value"])
    print("Application B: cardiac output")
    print("Recorded times")
    print(f"Trapezoid: area = {trap:.5f} mg*s/L, CO = {trap_co:.5f} L/min")
    print(f"Simpson:   area = {sim['value']:.5f} mg*s/L, CO = {sim_co:.5f} L/min")
    print("Simpson runs:")
    for start, end, step, panels in sim["runs"]:
        print(f"{start:g} to {end:g} s, step = {step:g} s, {panels} panels")
    print(f"Leftover panels: {sim['leftover']}")
    print("Assumed 1 s spacing")
    print(f"Trapezoid: area = {wrong_trap:.5f} mg*s/L, CO = {wrong_trap_co:.5f} L/min, error = {trap_error:+.3f}%")
    print(f"Simpson:   area = {wrong_sim:.5f} mg*s/L, CO = {wrong_sim_co:.5f} L/min, error = {sim_error:+.3f}%")
    print(f"Rounding bound: {bound:.3f} mg*s/L")
    print(f"Difference between areas: {gap:.3f} mg*s/L")


# ----- Application C: the solar panels -----

# hourly readings from the table in the assignment (midnight-5am and 8pm-midnight are 0)
hours = np.arange(0, 25, dtype=float)
hourly_kw = np.array([0, 0, 0, 0, 0, 0,
                      0.00, 1.00, 2.44, 3.73, 4.78, 2.55, 5.94, 5.97,
                      2.06, 4.93, 3.84, 2.67, 1.25, 0.00, 0.00,
                      0, 0, 0, 0], dtype=float)


def read_solar_log(path=FOLDER / "solar_power.csv"):
    """Read the 15-minute log from the CSV.

    Parameters:
        path: the CSV file (columns t_hours, P_kW, 97 rows)
    Returns:
        (t, P): times in hours and power in kW
    Raises:
        FileNotFoundError if the file isn't there
        ValueError if it isn't 97 readings 15 minutes apart
    Example:
        t, P = read_solar_log()
        len(t)   # 97
    """
    table = np.loadtxt(path, delimiter=",", skiprows=1)
    t, P = table[:, 0], table[:, 1]
    if len(t) != 97 or not np.allclose(t, np.arange(97) * 0.25):
        raise ValueError("expected 97 readings, every 15 minutes from 0 to 24 h")
    return t, P


def solar(path=FOLDER / "solar_power.csv"):
    """Do every part of Application C, print the answers and save the plot.

    Parameters:
        path: the 15-minute CSV
    Returns:
        dict with all six energy estimates (kWh) and the energy missed per month
    Raises:
        FileNotFoundError or ValueError from read_solar_log
    Example:
        solar()["energy"]["15 min"]["trapezoid"]   # 42.45
    """
    print("Application C: solar energy")
    t15, P15 = read_solar_log(path)
    t30 = t15[::2]    # every second reading = every 30 minutes
    P30 = P15[::2]

    energy = {}
    energy["15 min"] = {"trapezoid": trapezoid_data(t15, P15),
                        "simpson": simpson_data(t15, P15)["value"]}
    energy["30 min"] = {"trapezoid": trapezoid_data(t30, P30),
                        "simpson": simpson_data(t30, P30)["value"]}
    energy["Hourly"] = {"trapezoid": trapezoid_data(hours, hourly_kw),
                        "simpson": simpson_data(hours, hourly_kw)["value"]}

    print("(a) hourly: trapezoid", round(energy["Hourly"]["trapezoid"], 4),
          "kWh, simpson", round(energy["Hourly"]["simpson"], 4), "kWh")
    print("\n(b) all six (kWh)")
    for label in energy:
        print(f"{label}: trapezoid {energy[label]['trapezoid']:.4f}, simpson {energy[label]['simpson']:.4f}")

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(t15, P15, ".-", label="15-minute log (97 readings)")
    ax.plot(hours, hourly_kw, "o--", label="Hourly app readings")
    ax.set_xlabel("Time of day (hours)")
    ax.set_ylabel("Power output P (kW)")
    ax.set_title("Solar output on a partly cloudy day")
    ax.set_xlim(0, 24)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.savefig(FIGURES / "solar_power.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    best = energy["15 min"]["trapezoid"]
    missed = best - energy["Hourly"]["trapezoid"]
    rule_change = abs(energy["Hourly"]["simpson"] - energy["Hourly"]["trapezoid"])
    print("\n(c) compared to the 15-minute trapezoid answer")
    print(f"hourly app misses {missed:.4f} kWh a day ({100 * missed / best:.2f}%), "
          f"{30 * missed:.2f} kWh in 30 days")
    print(f"sampling (15 min vs hourly, same rule): {missed:.4f} kWh")
    print(f"rule (trapezoid vs simpson, same hourly data): {rule_change:.4f} kWh")

    print("\n(d) simpson vs trapezoid on the 15-minute data")
    print(f"difference: {energy['15 min']['simpson'] - best:+.4f} kWh")

    # compare the two rules on each pair of panels to see where the gap comes from
    h = 0.25
    pieces = []
    for j in range(0, 96, 2):
        simp = h / 3 * (P15[j] + 4 * P15[j + 1] + P15[j + 2])
        trap = h / 2 * (P15[j] + 2 * P15[j + 1] + P15[j + 2])
        pieces.append((abs(simp - trap), simp - trap, j))
    pieces.sort(reverse=True)
    print("biggest differences:")
    for _, d, j in pieces[:5]:
        print(f"  {t15[j]:.2f} to {t15[j + 2]:.2f} h: {d:+.4f} kWh "
              f"(P = {P15[j]}, {P15[j + 1]}, {P15[j + 2]} kW)")
    return {"energy": energy, "missed_per_month": 30 * missed}


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    pendulum()
    print()
    heart(heart_time, heart_dye, heart_dose)
    print()
    solar()
    print("\nPlots saved in", FIGURES)