import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
REL_ERROR_SAFEGUARD = 1e-10

def bisection(f, a, b, tol=1e-8, max_iter=100, error_type="absolute", func=None, verbose=False):
    """
    Find a root of f on [a, b] using the Bisection Method.
    
    Parameters
    ----------
    
        f : callable 
            A function of one variable, f(x)-> float.
        
        a, b : float
            The endpoints of the interval [a, b] where f(a) and f(b) have opposite signs.
        
        tol : float, optional
            The tolerance for the chosen stopping criterion. Must be > 0.
        
        max_iter : int
            Maximum number of iterations allowed before giving up.
        
        error_type : str
            One of:
                "absolute"-> stop when |p_n-p_{n-1}| < tol
                "relative"-> stop when |p_n-p_{n-1}| / |p_n| < tol
                "residual"-> stop when |f(p_n)| < tol
                "interval"-> stop when (b_n-a_n) < tol
                "all"-> stop only when ALL of the above (with the same tol) are satisfied simultaneously
        
        verbose : bool
            If True, print a formatted iteration table as it runs.
            
    Returns
    -------

        dict
        {
            "root": float,                      # final approximation p_n
            "iterations": int,                  # number of iterations performed
            "converged": bool,                  # True if stopping tol was met before max_iter, False otherwise
            "reason": str,                      # human-readable reason for stopping (e.g. "converged", "max_iter reached", etc.)
            "history": list[dict],              # one dict per iteration with keys: n, a, b, p, f_p, abs_error, rel_error, interval_width 
            "a_priori_iterations": int          # ceil(log2((b-a)/tol)), for absolute error, or ceil(log2((b-a)/(tol*|p_n|))) for relative error, or ceil(log2((b-a)/tol)) for interval width, or ceil(log2(|f(p_n)|/tol)) for residual error
        }
        
    Raises
    ------
        ValueError: If a >= b, tol <= 0, max_iter <= 0, error_type is invalid, or f(a) and f(b) do not have opposite signs (f(a)*f(b) >= 0).
        TypeError: If f is not callable.
        
    Example   #TO DO : REPLACE WITH THE OUTPUT OF THE FUNCTION WHEN RUN WITH THE GIVEN INPUTS
    -------
    >>> def f(x):
    ...     return x**3 - x - 2
    >>> result = bisection(f, 1, 2, tol=1e-6, error_type="interval")
    >>> round(result["root"], 4)
    1.5214
    """#checking the inputs of the function
    if not callable(f):
        raise TypeError("f must be callable.")
    if a >= b:
        raise ValueError("a must be less than b.")
    if tol <= 0:
        raise ValueError("tol must be positive.")
    if not isinstance(max_iter, int) or max_iter <= 0:
        raise ValueError("max_iter must be a positive integer.")
    valid = ("absolute", "relative", "residual", "interval", "all")
    if error_type not in valid:
        raise ValueError(f"error_type must be one of {valid}.")
    fa = f(a)#calculating the function value at a and b to check if they have opposite signs
    fb = f(b)
    if fa != 0 and fb != 0 and fa * fb >= 0:
        raise ValueError("f(a) and f(b) must have opposite signs.")
    if fa == 0:#if either of the endpoints is already a root, return it
        return {
            "root": a,
            "iterations": 0,
            "converged": True,
            "reason": "f(a) is already zero.",
            "history": [],
            "a_priori_iterations": 0,
        }
    if fb == 0:
        return {
            "root": b,
            "iterations": 0,
            "converged": True,
            "reason": "f(b) is already zero.",
            "history": [],
            "a_priori_iterations": 0,
        }
    a_priori_iterations = math.ceil(math.log2((b - a) / tol))
    hist = []
    prev = a
    done = False
    reason = f"Stopped after max_iter={max_iter}."
    mid = None

    if verbose:
        print(f"{'n':>3} | {'a':>14} | {'b':>14} | {'p':>14} | {'f(p)':>13} | {'abs_err':>10} | {'rel_err':>10} | {'width':>10}")
        print("-" * 100)
        
    for n in range(1, max_iter + 1):
        mid = (a + b) / 2.0
        val = f(mid)
        err = abs(mid - prev)
        rel_err = err / max(abs(mid), REL_ERROR_SAFEGUARD)
        width = b - a
        hist.append({#iteration history dictionary
            "n": n,#iteration number
            "a": a,#left endpoint
            "b": b,#right endpoint
            "p": mid,#midpoint
            "f_p": val,#function value at midpoint
            "abs_error": err,#absolute error
            "rel_error": rel_err,#relative error
            "interval_width": width,#interval width
        })

        
        if verbose:
            print(f"{n:>3} | {a:>14.8f} | {b:>14.8f} | {mid:>14.8f} | {val:>13.6e} | {err:>10.2e} | {rel_err:>10.2e} | {width:>10.2e}")
        if error_type == "absolute" and err < tol:
            done = True
            reason = f"Absolute error smaller than tol after {n} steps."
            break
        if error_type == "relative" and rel_err < tol:
            done = True
            reason = f"Relative error smaller than tol after {n} steps."
            break
        if error_type == "residual" and abs(val) < tol:
            done = True
            reason = f"Residual smaller than tol after {n} steps."
            break
        if error_type == "interval" and width < tol:
            done = True
            reason = f"Interval is smaller than tol after {n} steps."
            break
        if error_type == "all" and err < tol and rel_err < tol and abs(val) < tol and width < tol:
            done = True
            reason = f"All criteria satisfied after {n} steps."
            
            break
        if fa * val < 0:#if b is being replaced then b=mid, else a=mid
            b = mid
        else:
            a = mid
            fa = val
        prev = mid
    return {#return every iteration data
        "root": mid,
        "iterations": n,
        "converged": done,
        "reason": reason,
        "history": hist,
        "a_priori_iterations": a_priori_iterations,#how many iterations are needed before interval becomes smaller than tolerance
    }

def plot_convergence(result, error_type="absolute", tol=None, save_path="bisection_convergence.png", title=None):
    history = result["history"]
    if not history:
        raise ValueError("result['history'] is empty — nothing to plot.")
    ns = [row["n"] for row in history]
    plt.figure(figsize=(8, 5))
    if error_type == "all":
        abs_ys = [max(abs(row["abs_error"]), 1e-16) for row in history]
        width_ys = [max(abs(row["interval_width"]), 1e-16) for row in history]
        plt.semilogy(ns, abs_ys, marker="o", markersize=4, linewidth=1.5, label="abs_error")
        plt.semilogy(ns, width_ys, marker="s", markersize=4, linewidth=1.5, label="interval_width")
        w0 = width_ys[0]
        theoretical = [w0 * 0.5 ** (n - ns[0]) for n in ns]
        plt.semilogy(ns, theoretical, "k--", label="Theoretical rate (½ per iteration)")
        ylabel = "Error (log scale)"
    else:
        key_map = {
            "absolute": "abs_error",
            "relative": "rel_error",
            "residual": "f_p",
            "interval": "interval_width",
        }
        key = key_map.get(error_type, "abs_error")
        ys = [max(abs(row[key]), 1e-16) for row in history]
        plt.semilogy(ns, ys, "o-", linewidth=1.5, color="tab:blue", label=key.replace("_", " ").title())
        if error_type == "interval":
            w0 = ys[0]
            theoretical = [w0 * 0.5 ** (n - ns[0]) for n in ns]
            plt.semilogy(ns, theoretical, "k--", label="Theoretical rate (½ per iteration)")
        ylabel = f"{key.replace('_', ' ').title()} (log scale)"
    if tol is not None:
        plt.axhline(tol, color="red", linestyle="--", linewidth=1.5, label=f"tol = {tol:.0e}")
    plt.legend()
    plt.xlabel("Iteration (n)")
    plt.ylabel(ylabel)
    plt.title(title or f"Bisection Convergence ({error_type} error)")
    plt.grid(True, which="both", linestyle="--", alpha=0.5)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()
    return save_path


if __name__ == "__main__":
    def f_test(x):
        return x**3 - x - 2

    for et in ("absolute", "relative", "residual", "interval", "all"):
        result = bisection(f_test, 1, 2, tol=1e-6, error_type=et)
        print("Error type:", et)
        print("Root:", result["root"])
        print("Iterations:", result["iterations"])
        print("A-priori iterations:", result["a_priori_iterations"])
        print("Converged:", result["converged"])
        print("Reason:", result["reason"])
        print()

    print("Verbose run:")
    result = bisection(f_test, 1, 2, tol=1e-6, error_type="interval", verbose=True)
    print("First 3 rows:", result["history"][:3])
    print("Last 3 rows:", result["history"][-3:])
    print()

    print("Near-zero relative-error safeguard check:")
    zero_result = bisection(lambda x: x, -1, 2, tol=1e-6, error_type="relative")
    print("Root:", zero_result["root"])
    print("Iterations:", zero_result["iterations"])
    print("Last 3 rows:", zero_result["history"][-3:])
    print()

    print("Generating plot_convergence output:")
    path = plot_convergence(result, error_type="interval", tol=1e-6, save_path="bisection_convergence.png")
    print("Saved plot to:", path)
    print()

    print("Check bad inputs")
    tests = [
        ("f not callable", lambda: bisection(5, 1, 2)),
        ("a >= b", lambda: bisection(f_test, 2, 1)),
        ("tol <= 0", lambda: bisection(f_test, 1, 2, tol=-1)),
        ("max_iter <= 0", lambda: bisection(f_test, 1, 2, max_iter=0)),
        ("invalid error_type", lambda: bisection(f_test, 1, 2, error_type="foo")),
        ("same sign endpoints", lambda: bisection(lambda x: x**2 - 1, -0.5, 0.5)),
    ]
    for label, call in tests:
        try:
            call()
            print(f"[{label}] ERROR: no exception was raised!")
        except (TypeError, ValueError) as e:
            print(f"[{label}] {type(e).__name__}: {e}")
    print()
    print("Endpoint check")
    res = bisection(lambda x: x - 1, 1, 2)
    print(res)
