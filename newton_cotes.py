# Problem 1 - composite trapezoid and simpson
# run this file for the test cases, the convergence plot goes in figures/
import math
from pathlib import Path

import numpy as np


class CountedFunction:
    """Wraps f and keeps track of how many points it has been evaluated at.

    Calling it on an array of 65 points adds 65 to the count, not 1.

    Parameters:
        f: the function to wrap (should work on numpy arrays)
    Raises:
        TypeError if f isn't callable
    Example:
        g = CountedFunction(np.sin)
        g(np.array([0.0, 1.0]))
        g.count   # 2
    """

    def __init__(self, f):
        """Store f and start the count at 0. Raises TypeError if f isn't callable.

        Example: g = CountedFunction(np.sin)
        """
        if not callable(f):
            raise TypeError("f has to be a function")
        self.f = f
        self.count = 0

    def __call__(self, x):
        """Add the number of points in x to the count, then return f(x).

        Example: CountedFunction(np.sin)(0.0) gives 0.0
        """
        self.count += int(np.size(x))
        return self.f(x)

    def reset(self):
        """Set the count back to 0. Returns nothing, raises nothing.

        Example: g.reset()
        """
        self.count = 0


def _check_inputs(f, a, b, n, smallest_n, needs_even=False):
    """Make sure f, a, b and n are usable before integrating.

    Parameters:
        f: the integrand
        a, b: the limits
        n: number of subintervals
        smallest_n: the smallest n the rule allows
        needs_even: True for Simpson, which needs an even n
    Returns:
        nothing, it only raises if something is wrong
    Raises:
        TypeError if f isn't callable
        ValueError if n isn't a whole number, is too small, is odd when it
        shouldn't be, or if a or b isn't a finite real number
    Example:
        _check_inputs(np.sin, 0, 1, 2, 2, needs_even=True)   # passes
    """
    if not callable(f):
        raise TypeError("f has to be a function")
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)):
        raise ValueError("n has to be a whole number")
    if needs_even and n % 2 == 1:
        raise ValueError(f"n = {n} is odd, but Simpson's rule needs an even number of subintervals")
    if n < smallest_n:
        raise ValueError(f"n has to be at least {smallest_n}")
    if not (np.isscalar(a) and np.isscalar(b) and np.isrealobj(a) and np.isrealobj(b)):
        raise ValueError("a and b have to be real numbers")
    if not (math.isfinite(a) and math.isfinite(b)):
        raise ValueError("a and b can't be infinite or NaN")


def composite_trapezoid(f, a, b, n):
    """Composite trapezoidal rule with n equal subintervals.

    Parameters:
        f: function to integrate, called once on an array of all the nodes
        a, b: limits of integration (finite)
        n: number of subintervals, at least 1
    Returns:
        float, the estimate of the integral
    Raises:
        ValueError if n < 1, or a, b not finite
        TypeError if f isn't callable
    Example:
        composite_trapezoid(lambda x: x, 0, 1, 4)   # 0.5
    """
    _check_inputs(f, a, b, n, smallest_n=1)
    h = (b - a) / n
    x = np.linspace(a, b, n + 1)
    y = np.broadcast_to(np.asarray(f(x), dtype=float), x.shape)
    return float(h * (y[0] / 2 + y[1:-1].sum() + y[-1] / 2))


def composite_simpson(f, a, b, n):
    """Composite Simpson's rule (B&F Algorithm 4.1).

    Parameters:
        f: function to integrate, called once on an array of all the nodes
        a, b: limits of integration (finite)
        n: number of subintervals, even and at least 2
    Returns:
        float, the estimate of the integral
    Raises:
        ValueError if n is odd (the message says so), n < 2, or a, b not finite
        TypeError if f isn't callable
    Example:
        composite_simpson(lambda x: x**3, 0, 2, 2)   # 4.0, exact for cubics
    """
    _check_inputs(f, a, b, n, smallest_n=2, needs_even=True)
    h = (b - a) / n
    x = np.linspace(a, b, n + 1)
    y = np.broadcast_to(np.asarray(f(x), dtype=float), x.shape)
    odd = y[1:-1:2].sum()     # x1, x3, x5, ...
    even = y[2:-1:2].sum()    # x2, x4, ...
    return float(h / 3 * (y[0] + 4 * odd + 2 * even + y[-1]))


def _clean_table(x, y):
    """Check a table of (x, y) values and turn it into float arrays.

    Parameters:
        x, y: lists or arrays of the same length
    Returns:
        x and y as numpy float arrays
    Raises:
        ValueError if the lengths don't match, there are fewer than 2 points,
        something is NaN or infinite, or x isn't strictly increasing (the
        message says where it goes wrong)
    Example:
        _clean_table([0, 1, 2], [0, 1, 4])
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or y.ndim != 1:
        raise ValueError("x and y should be flat lists")
    if len(x) != len(y):
        raise ValueError(f"x has {len(x)} values but y has {len(y)}")
    if len(x) < 2:
        raise ValueError("need at least 2 points to integrate")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("the table has a NaN or infinite value in it")
    steps = np.diff(x)
    if (steps <= 0).any():
        i = np.argmax(steps <= 0)   # first place it goes wrong
        raise ValueError(f"x isn't strictly increasing at index {i + 1}: "
                         f"x[{i}] = {x[i]:g} but x[{i + 1}] = {x[i + 1]:g}")
    return x, y


def trapezoid_data(x, y):
    """Trapezoidal rule for TABULATED data. The spacing may vary from panel to panel.

    Each panel just gets (width) * (average of its two heights).

    Parameters:
        x: the x values, strictly increasing
        y: the y values, same length as x
    Returns:
        float, the integral from x[0] to x[-1]
    Raises:
        ValueError for mismatched lengths, fewer than 2 points, or x not
        strictly increasing (says where)
    Example:
        trapezoid_data([0, 1, 3], [0, 1, 3])   # 4.5
    """
    x, y = _clean_table(x, y)
    widths = np.diff(x)
    heights = (y[:-1] + y[1:]) / 2
    return float(np.sum(widths * heights))


def _split_by_spacing(x, rtol):
    """Break the table into stretches where the spacing stays the same.

    Two steps count as the same if they differ by less than rtol * step.

    Parameters:
        x: cleaned x values
        rtol: relative tolerance for comparing step sizes
    Returns:
        list of (first index, last index, step) for each stretch
    Raises:
        nothing
    Example:
        _split_by_spacing(np.array([0., 1, 2, 4, 6]), 1e-9)
        # [(0, 2, 1.0), (2, 4, 2.0)]
    """
    steps = np.diff(x)
    stretches = []
    start = 0
    for i in range(1, len(steps)):  # this loops over panels, f is never called here
        if abs(steps[i] - steps[start]) > rtol * abs(steps[start]):
            stretches.append((start, i, float(steps[start:i].mean())))
            start = i
    stretches.append((start, len(steps), float(steps[start:].mean())))
    return stretches


def simpson_data(x, y, spacing_rtol=1e-9):
    """Simpson's rule for tabulated data that is equally spaced in pieces.

    The table gets split into runs of equal spacing. Each run uses composite
    Simpson on as many panels as it can (an even number), and if one panel is
    left over at the end of a run, that panel uses the trapezoidal rule.

    Parameters:
        x: the x values, strictly increasing
        y: the y values, same length as x
        spacing_rtol: how close two step sizes have to be to count as equal
    Returns:
        dict with
            "value": the integral
            "runs": list of (x_start, x_end, h, n_panels) for each run
            "leftover": how many panels were done with the trapezoidal rule
    Raises:
        ValueError for mismatched lengths, fewer than 2 points, x not strictly
        increasing (says where), or spacing_rtol not positive
    Example:
        simpson_data([0, 1, 2, 4, 6], [0, 1, 4, 16, 36])["value"]   # 72.0
    """
    x, y = _clean_table(x, y)
    if not (np.isscalar(spacing_rtol) and np.isfinite(spacing_rtol) and spacing_rtol > 0):
        raise ValueError("spacing_rtol has to be a positive number")

    total = 0.0
    runs = []
    leftover = 0
    for first, last, h in _split_by_spacing(x, spacing_rtol):
        panels = last - first
        usable = panels - panels % 2   # biggest even number of panels
        if usable > 0:
            ys = y[first:first + usable + 1]
            total += h / 3 * (ys[0] + 4 * ys[1:-1:2].sum() + 2 * ys[2:-1:2].sum() + ys[-1])
        if panels % 2 == 1:
            j = last - 1   # the one panel left over
            total += (x[j + 1] - x[j]) * (y[j] + y[j + 1]) / 2
            leftover += 1
        runs.append((float(x[first]), float(x[last]), h, panels))
    return {"value": float(total), "runs": runs, "leftover": leftover}


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = Path(__file__).resolve().parent / "figures"
    folder.mkdir(exist_ok=True)

    def gaussian(x):
        return np.exp(-x ** 2)

    # name, function, a, b, exact answer
    integrals = [
        ("I1: sin(x)", np.sin, 0, np.pi, 2.0),
        ("I2: exp(-x^2)", gaussian, 0, 1, math.sqrt(math.pi) * math.erf(1) / 2),
        ("I3: sqrt(x)", np.sqrt, 0, 1, 2 / 3),
    ]

    # part (i)
    print("Part (i): n = 64")
    for name, f, a, b, exact in integrals:
        g = CountedFunction(f)
        trap = composite_trapezoid(g, a, b, 64)
        print(name)
        print("  trapezoid:", trap, " error:", abs(trap - exact), " points used:", g.count)
        g.reset()
        simp = composite_simpson(g, a, b, 64)
        print("  simpson:  ", simp, " error:", abs(simp - exact), " points used:", g.count)

    # part (ii)
    print("\nPart (ii): order of convergence")
    ns = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), constrained_layout=True)
    for i in range(3):
        name, f, a, b, exact = integrals[i]
        ax = axes[i]
        hs = [(b - a) / n for n in ns]

        trap_errors = []
        simp_errors = []
        for n in ns:
            trap_errors.append(abs(composite_trapezoid(f, a, b, n) - exact))
            simp_errors.append(abs(composite_simpson(f, a, b, n) - exact))

        # fit the slope through the middle points only (n = 16 to 256),
        # the first few are too rough and the last few can hit round-off
        mid_h = np.log(hs[3:8])
        p_trap = np.polyfit(mid_h, np.log(trap_errors[3:8]), 1)[0]
        p_simp = np.polyfit(mid_h, np.log(simp_errors[3:8]), 1)[0]
        print(name, " trapezoid p =", round(p_trap, 3), " simpson p =", round(p_simp, 3))

        ax.loglog(hs, trap_errors, "o-", label=f"Trapezoid: p = {p_trap:.3f}")
        ax.loglog(hs, simp_errors, "o-", label=f"Simpson: p = {p_simp:.3f}")
        ax.set_title(name)
        ax.set_xlabel("Step size h (dimensionless)")
        ax.set_ylabel("Absolute error (dimensionless)")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend()
    fig.savefig(folder / "convergence.png", dpi=200)
    plt.close(fig)

    # part (iii)
    print("\nPart (iii): Simpson with n = 2 on [0, 2]")
    cube = composite_simpson(lambda x: x ** 3, 0, 2, 2)
    fourth = composite_simpson(lambda x: x ** 4, 0, 2, 2)
    print("x^3: got", cube, "exact is 4, error", abs(cube - 4))
    print("x^4: got", fourth, "exact is 6.4, error", abs(fourth - 6.4))

    # testing the table versions
    print("\nTable versions")
    xs = np.array([0, 1, 2, 3, 4, 6, 8, 10, 11])
    ys = xs ** 2
    res = simpson_data(xs, ys)
    print("x^2 on [0, 11] with mixed spacing, exact =", 11 ** 3 / 3)
    print("  trapezoid_data:", trapezoid_data(xs, ys))
    print("  simpson_data:  ", res["value"], " runs:", res["runs"], " leftover:", res["leftover"])

    # on evenly spaced points these should match the n = 64 results from part (i)
    grid = np.linspace(0, np.pi, 65)
    print("sin x on 65 points:", trapezoid_data(grid, np.sin(grid)), simpson_data(grid, np.sin(grid))["value"])

    # bad inputs should give a clear error, not a crash
    bad_inputs = [([0, 1, 2], [0, 1]), ([0], [1]), ([0, 1, 1, 2], [0, 1, 2, 3])]
    for bad_x, bad_y in bad_inputs:
        try:
            trapezoid_data(bad_x, bad_y)
        except ValueError as err:
            print("error:", err)