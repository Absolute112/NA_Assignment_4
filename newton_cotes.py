"""Composite Newton–Cotes quadrature and Member 1 experiments."""
import math
from pathlib import Path
import numpy as np


class CountedFunction:
    """Wrap a callable and count evaluated points, not Python calls.

    Parameters: f (callable): scalar/array-compatible integrand.
    Returns: CountedFunction instance with public integer count.
    Raises: TypeError if f is not callable; integrand exceptions propagate.
    Example: g = CountedFunction(np.sin); g(np.array([0, 1])); g.count == 2.
    """
    def __init__(self, f):
        """Initialize with callable f; returns None; TypeError for noncallable f.

        Example: g = CountedFunction(np.sin).
        """
        if not callable(f):
            raise TypeError('f must be callable')
        self.f = f
        self.count = 0

    def __call__(self, x):
        """Evaluate at scalar or array x; return f(x); propagate integrand errors.

        Example: CountedFunction(np.sin)(0.0) returns 0.0.
        """
        self.count += int(np.size(x))
        return self.f(x)

    def reset(self):
        """Reset count to zero; no parameters; returns None; no expected exceptions.

        Example: g.reset().
        """
        self.count = 0


def _validate(f, a, b, n, minimum, even=False):
    """Validate callable f, finite limits a,b, integer n >= minimum, and parity if even.

    Returns: None. Raises: TypeError for noncallable f; ValueError for invalid limits/n.
    Example: _validate(np.sin, 0, 1, 2, 2, True).
    """
    if not callable(f):
        raise TypeError('f must be callable')
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)):
        raise ValueError('n must be an integer')
    if even and n % 2:
        raise ValueError('n is odd; Simpson requires an even number of panels')
    if n < minimum:
        raise ValueError(f'n must be at least {minimum}')
    if not (np.isscalar(a) and np.isscalar(b) and np.isrealobj(a) and np.isrealobj(b)):
        raise ValueError('a and b must be finite real scalars')
    try:
        finite = math.isfinite(a) and math.isfinite(b)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError('a and b must be finite real scalars') from exc
    if not finite:
        raise ValueError('a and b must be finite')


def composite_trapezoid(f, a, b, n):
    """Approximate the definite integral using composite trapezoid quadrature.

    Parameters: f (callable accepting NumPy arrays), a,b (finite real limits),
        n (integer number of panels, >= 1).
    Returns: float, approximate signed integral from a to b.
    Raises: ValueError for invalid n/limits or incompatible output shape;
        TypeError for noncallable f; integrand exceptions propagate.
    Example: composite_trapezoid(lambda x: x, 0, 1, 4) returns 0.5.
    """
    _validate(f, a, b, n, 1)
    h = (float(b) - float(a)) / n
    x = np.linspace(a, b, n + 1, dtype=float)
    y = np.broadcast_to(np.asarray(f(x), dtype=float), x.shape)
    return float(h * (0.5 * y[0] + np.sum(y[1:-1]) + 0.5 * y[-1]))


def composite_simpson(f, a, b, n):
    """Approximate the definite integral using composite Simpson's 1/3 rule.

    Parameters: f (callable accepting NumPy arrays), a,b (finite real limits),
        n (even integer number of panels, >= 2).
    Returns: float, approximate signed integral from a to b.
    Raises: ValueError for odd/invalid n, invalid limits or incompatible output shape;
        TypeError for noncallable f; integrand exceptions propagate.
    Example: composite_simpson(lambda x: x**3, 0, 2, 2) returns 4.0.
    """
    _validate(f, a, b, n, 2, even=True)
    h = (float(b) - float(a)) / n
    x = np.linspace(a, b, n + 1, dtype=float)
    y = np.broadcast_to(np.asarray(f(x), dtype=float), x.shape)
    return float(h / 3 * (y[0] + 4 * np.sum(y[1:-1:2])
                          + 2 * np.sum(y[2:-1:2]) + y[-1]))


if __name__ == '__main__':
    import csv
    import matplotlib.pyplot as plt

    output = Path(__file__).resolve().parent
    cases = [('I1: sin(x)', np.sin, 0, np.pi, 2.0),
             ('I2: exp(-x^2)', lambda x: np.exp(-x**2), 0, 1,
              math.sqrt(math.pi) * math.erf(1) / 2),
             ('I3: sqrt(x)', np.sqrt, 0, 1, 2/3)]
    rules = [('Trapezoid', composite_trapezoid), ('Simpson', composite_simpson)]
    print('TEST (i): Validation, n = 64')
    print(f'{"Integral":20} {"Rule":12} {"Exact":>16} {"Approximation":>16} {"Abs error":>13} {"Points":>7}')
    rows = []
    for name, f, a, b, exact in cases:
        for label, rule in rules:
            g = CountedFunction(f)
            value = rule(g, a, b, 64)
            error = abs(value - exact)
            assert g.count == 65
            rows.append([name, label, exact, value, error, g.count])
            print(f'{name:20} {label:12} {exact:16.12f} {value:16.12f} {error:13.6e} {g.count:7d}')
    with (output / 'validation.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['integral', 'rule', 'exact', 'approximation', 'absolute_error', 'evaluations'])
        writer.writerows(rows)

    print('\nTEST (ii): Convergence (fit over n = 16, 32, 64, 128, 256)')
    ns = 2 ** np.arange(1, 11)
    fit = (ns >= 16) & (ns <= 256)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), constrained_layout=True)
    convergence = []
    for ax, (name, f, a, b, exact) in zip(axes, cases):
        hs = (b - a) / ns
        for label, rule in rules:
            errors = np.array([abs(rule(f, a, b, int(n)) - exact) for n in ns])
            mask = fit & (errors > 0)
            p, intercept = np.polyfit(np.log(hs[mask]), np.log(errors[mask]), 1)
            positive = errors > 0
            ax.loglog(hs[positive], errors[positive], 'o-', label=f'{label}: p={p:.3f}')
            print(f'{name:20} {label:12} p = {p:.6f}')
            convergence.extend([name, label, int(n), h, err, p] for n, h, err in zip(ns, hs, errors))
        ax.set_title(name)
        ax.set_xlabel('Step size h (dimensionless)')
        ax.set_ylabel('Absolute error (dimensionless)')
        ax.grid(True, which='both', alpha=0.25)
        ax.legend()
    fig.savefig(output / 'convergence.png', dpi=200)
    plt.close(fig)
    with (output / 'convergence.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['integral', 'rule', 'n', 'h', 'absolute_error', 'fitted_order'])
        writer.writerows(convergence)

    print('\nTEST (iii): Simpson exactness, n = 2, [0, 2]')
    for degree in (3, 4):
        exact = 2**(degree + 1) / (degree + 1)
        value = composite_simpson(lambda x: x**degree, 0, 2, 2)
        print(f'x^{degree}: exact={exact:.12f}, Simpson={value:.12f}, error={abs(value-exact):.12f}')
    print('Cubics are exact because the fourth derivative is zero and odd terms cancel by symmetry.')
    print('sqrt(x) has unbounded derivatives at zero; classical smoothness assumptions fail.')

