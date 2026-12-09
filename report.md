# Assignment 4 Report: Numerical Integration

## Group and files

| Member | Name | ERP | Report section(s) | Code |
| --- | --- | --- | --- | --- |
| 1 | Abdul Ahad | 33478 |Problem 1: validation, convergence, exactness | newton_cotes.py (function rules, CountedFunction) |
| 2 | Arham Shah | 33459 |Problem 1: tabulated-data rules | newton_cotes.py (data rules), final merge |
| 3 | Muhammad Rufile | 33465 | Application A: pendulum clock | applications.py (Part A) |
| 4 | Emaan Shahbaz | 31777 |Application B: cardiac output | applications.py (Part B) |
| 5 | Nayab Mehmood | 33427 |Application C: solar energy | applications.py (Part C) |

Files: `newton_cotes.py`, `applications.py`, `bisection.py` (from Assignment 1), `solar_power.csv`, `figures/` and this report. Run `python newton_cotes.py` and `python applications.py` to get all the numbers and figures.

---

## Problem 1: Composite Newton–Cotes rules

Both rules call f once on the whole array of nodes, so there's no loop over the points. `trapezoid_data` works panel by panel, so the spacing can change. `simpson_data` splits the table into runs of equal spacing and uses Simpson on each run; if a run has an odd number of panels, the last one is done with the trapezoid rule.

### (i) Validation, n = 64

Each run used 65 function evaluations.

| Integral | Exact | Trapezoid | Error | Simpson | Error |
| --- | --- | --- | --- | --- | --- |
| I1 = ∫ sin x, [0, π] | 2 | 1.999598388640 | 4.02e-4 | 2.000000064530 | 6.45e-8 |
| I2 = ∫ e^(−x²), [0, 1] | 0.746824132812 | 0.746809163638 | 1.50e-5 | 0.746824133300 | 4.87e-10 |
| I3 = ∫ √x, [0, 1] | 2/3 | 0.666270811379 | 3.96e-4 | 0.666508103078 | 1.59e-4 |

### (ii) Order of convergence

![Convergence plot](figures/convergence.png)

The slope was fitted through the middle points (n = 16 to 256).

| Integral | p, trapezoid | p, Simpson |
| --- | --- | --- |
| I1 | 2.000 | 4.001 |
| I2 | 2.000 | 4.000 |
| I3 | 1.486 | 1.500 |

I1 and I2 give the expected 2 and 4, but I3 drops to about 1.5 for both. The error formulas assume f″ and f⁽⁴⁾ are bounded on [a, b], and for √x they aren't: f″ = −¼x^(−3/2) blows up at x = 0. Most of the error comes from the first panel next to 0, where the error scales like h^1.5, so both rules get stuck at that order.

### (iii) Exactness

| On [0, 2] | Exact | Simpson, n = 2 | Error |
| --- | --- | --- | --- |
| x³ | 4 | 4.000000 | 0 |
| x⁴ | 6.4 | 6.666667 | 0.266667 |

Simpson's error depends on f⁽⁴⁾, which is 0 for a cubic, so x³ comes out exact. Another way to see it: around the midpoint, the cubic part of the function is odd, so it integrates to zero, and Simpson's symmetric weights also give zero for it. For x⁴, f⁽⁴⁾ = 24 and the formula gives (2/180)(1⁴)(24) = 0.2667, which is exactly the error we got.

---

## Application A: Pendulum clock

We used `composite_simpson` because we can evaluate the integrand anywhere and it's smooth for most angles. Since T/T0 = 2K/π, L and g cancel out.

### (a)

n was doubled until two results in a row agreed to 1e-10.

| θ0 (°) | Final n | T/T0 | % longer than T0 |
| --- | --- | --- | --- |
| 5 | 8 | 1.0004761725 | 0.0476 |
| 10 | 8 | 1.0019071881 | 0.1907 |
| 20 | 16 | 1.0076690258 | 0.7669 |
| 30 | 16 | 1.0174087976 | 1.7409 |
| 45 | 16 | 1.0399733432 | 3.9973 |
| 60 | 32 | 1.0731820071 | 7.3182 |
| 90 | 32 | 1.1803405990 | 18.0341 |
| 120 | 64 | 1.3728805006 | 37.2881 |
| 150 | 128 | 1.7622037295 | 76.2204 |
| 170 | 256 | 2.4393627197 | 143.9363 |
| 179 | 4096 | 3.9010651604 | 290.1065 |

![Pendulum plot](figures/pendulum.png)

For small angles the error follows θ0²/16 closely, but past about 90° it grows much faster.

### (b)

The clock loses 86400(1 − T0/T) seconds a day:

- **10°:** 164.5 s a day, about 19 minutes a week
- **4°:** 26.3 s a day, about 3 minutes a week

A customer would notice either one within a week.

### (c)

Using our bisection code (from Assignment 1, since our Assignment 2 didn't have bisection) on T/T0 − 1.01 over [1°, 90°], the formula is 1% wrong at **θ0 = 22.81°**.

The integration error has to be much smaller than the bisection tolerance because bisection only looks at the sign of T/T0 − 1.01, and near the root that function is very flat (slope about 0.00088 per degree). An integration error of 1e-5 would already move the root by about 0.01°, and it could even flip the sign and send bisection the wrong way. That's why we computed K to 1e-12 inside the bisection.

### (d)

The reference K = 6.127778824527 is from `scipy.special.ellipk`, used only to check.

| Rule | K, n = 16 | Rel. error | n for error < 1e-6 | Evaluations |
| --- | --- | --- | --- | --- |
| Trapezoid | 9.2116530161 | 0.503 | 512 | 513 |
| Simpson | 7.5666367378 | 0.235 | 1024 | 1025 |

![Integrand near pi/2](figures/pendulum_integrand.png)

At 10° the integrand is basically flat (between 1 and 1.004). At 179°, k = 0.99996, and near φ = π/2 it spikes to about 115 over a width of only about 0.009 rad. With n = 16 the points just miss the spike, and you need a much smaller h to capture it.

The trapezoid rule wins because f′(0) = f′(π/2) = 0. Since the integrand is symmetric at both ends, all the odd derivatives there are zero, and those are exactly the terms in the trapezoid error (Euler–Maclaurin). So once h is small enough, the trapezoid rule converges really fast. Simpson is a mix of two trapezoid results, (4T_n − T_(n/2))/3, and the coarser T_(n/2) holds it back, which is why it needed twice as many points.

---

## Application B: Cardiac output

**Method choice:**
I would use simpson_data because each group of readings has equal spacing and an even number of intervals, so Simpson's rule works across both groups.
I also used trapezoid_data to compare the results because it uses the actual time between each pair of readings.

### (a) Integral and CO

| Method | ∫ c dt (mg·s/L) | CO (L/min) |
| --- | --- | --- |
| trapezoid_data | 49.51500 | 6.05877 |
| simpson_data | 49.43000 | 6.06919 |
| Wrong spacing, all 1 s (part b) | 47.86667 | 6.26741 |

Runs detected by `simpson_data`:

| x_start (s) | x_end (s) | h (s) | Panels |
| --- | --- | --- | --- |
| 0 | 12 | 1 | 12 |
| 12 | 24 | 2 | 6 |

Leftover panels done by trapezoid: 0

### (b) Wrong spacing

Assuming 1-second spacing gave a cardiac output of 6.26828 L/min with trapezoid and 6.26741 L/min with Simpson. These were 3.458% and 3.266% above their respective results from part (a), because the shorter intervals made the area smaller. Both results still fall in the normal range of 4–8 L/min, so the mistake would not change that judgment here, although it could for a value near either limit.

### (c) Why simpson_data, not composite_simpson

composite_simpson needs a function it can evaluate at equally spaced times, but the table only gives measurements and the spacing changes from 1 second to 2 seconds. Halving the spacing would require new measurements in between the existing ones, so the monitor would have to record the data more often.

### (d) Rounding

Each reading can be off by at most 0.005 mg/L, and the weights add up to 24 seconds for both rules, so the largest rounding effect is `0.005 × 24 = 0.120 mg·s/L`. The two areas differ by 0.085 mg·s/L, which is smaller than the rounding bound and gives us little reason to prefer one result based on that difference.

---

## Application C: Solar energy

This is measured data, so we used `trapezoid_data` and `simpson_data`. The curve has sharp corners from sunrise, sunset and clouds, so we trust the trapezoid result more.

### (a) and (b)

| Readings | Trapezoid (kWh) | Simpson (kWh) |
| --- | --- | --- |
| 15 min | 42.4500 | 42.6133 |
| 30 min | 41.9600 | 42.2267 |
| Hourly | 41.1600 | 41.3400 |

![Solar plot](figures/solar_power.png)

### (c)

Compared with the 15-minute trapezoid value, the hourly app misses 1.29 kWh a day (about 3%), which is about **38.7 kWh a month**.

This is mostly a sampling problem. Switching the rule on the hourly data only changes the answer by 0.18 kWh, while switching from hourly to 15-minute data changes it by 1.29 kWh. In the plot you can see why: the clouds cause short dips, and the hourly readings land right in two of them (11:00 and 14:00) and miss the one at 15:30 completely. No rule can recover that.

### (d)

Simpson's error is −(b−a)/180 · h⁴ f⁽⁴⁾(μ), which only works if f⁽⁴⁾ is reasonable. This curve has corners at sunrise and sunset and sudden drops of 3–4 kW when clouds pass, so f⁽⁴⁾ is basically undefined there. Simpson fits parabolas through three points, and across a cloud edge the parabola overshoots. That's where the 0.16 kWh gap comes from; the biggest differences are all at cloud edges (around 10:00–11:30 and 13:30–14:30). The trapezoid rule just joins points with straight lines, so it can't overshoot, which makes it the safer choice here.

---

## Design Decisions

- **Runs of equal spacing:** we take all the step sizes with `np.diff(x)`. A run keeps going while each step is within `spacing_rtol` (default 1e-9, relative) of the run's first step. We used a tolerance instead of `==` so floating-point noise doesn't split a run.
- **When doubling n has converged:** we start at n = 2 and keep doubling until two results in a row differ by less than 1e-10 (1e-12 inside the bisection), with a cap of n = 2²² so it can't run forever.
- **Counting evaluations:** `CountedFunction` adds `np.size(x)` to a counter every time it's called, so one call on 65 points counts as 65, not 1.

## Method-Selection Summary

| Situation | Use |
| --- | --- |
| Smooth function you can evaluate anywhere | Simpson |
| Function with a singular derivative at an end (like √x) | Either, both drop to the same order |
| Smooth, symmetric/periodic-like integrand with f′ = 0 at both ends | Trapezoid |
| Measured data, equal spacing, smooth | `simpson_data` |
| Measured data, spacing changes in pieces | `simpson_data` (it finds the runs) |
| Measured data, irregular spacing everywhere | `trapezoid_data` |
| Data with corners, jumps or noise | Trapezoid, and sample more often if you can |
| Expensive evaluations | Whichever reaches the accuracy with fewer points (check with `CountedFunction`) |

## Limitations

- An integrand that's infinite at an endpoint (like 1/√x) gives `inf`/`nan` instead of an error.
- Times with slight jitter (like 0.2499 and 0.2501) get split into lots of tiny runs in `simpson_data` unless you raise `spacing_rtol`.
- A leftover panel is done with the trapezoid rule, so it's less accurate there.
- The doubling stops when two results agree, which could stop early by chance. Near 180° it gets very expensive, and 180° itself isn't allowed.
- The bisection search assumes the 1% angle is between 1° and 90°.
- The rounding bound in B is a worst case, so the real error is probably smaller.
- The solar code expects exactly 97 readings, 15 minutes apart.

## AI Usage Declaration

*Mandatory and must stay the final section. Each member fills their own row. If someone used no AI at all, write in their row: "No AI tools were used at any stage of this assignment."*

| Member | Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- | --- |
| 3 | Claude| report | Asked claude to distribute the workload between the members | 70 |
| 3 | Claude | report | Had it build the skeleton for the report | 60 |
| 1 | ChatGPT | newton | Understanding the sqaure root of x puzzle as to why it was giving that value | 40 |
| 1 | ChatGPT |newton  | Understanding the vectorisation part | 38 |
| 2 | Claude | newton | Double checking to ensure no edge cases were missed | 30 |
| 2 | Claude | newton | Ensuring that the error messages were coorect | 20 |
| 3 | Claude | Application A| Understanding how to set up and how to actually implement the problem | 37 |
| 4 | Chatgpt | Application B | Understanding and experimenting with different bounds to see which fits best | 30 |
| 5 | ChatGPT | Application C | Understanding at which points does Simpson not work as well, also checking the plots | 40 |
|3 | Claude | report | Had it format every answer accordingly so it looks readable | 50 |
