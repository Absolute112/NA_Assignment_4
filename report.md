# Assignment 4 Report: Numerical Integration

Numerical Analysis, Assignment 4: composite trapezoidal and Simpson's rules, applied to horology, cardiology and solar energy.

## Group and files

| Member | Name | ERP | Report section(s) | Code |
| --- | --- | --- | --- | --- |
| 1 | Abdul Ahad | 33478 |Problem 1: validation, convergence, exactness | newton_cotes.py (function rules, CountedFunction) |
| 2 | Arham Shah | 33459 |Problem 1: tabulated-data rules | newton_cotes.py (data rules), final merge |
| 3 | Muhammad Rufile | 33465 | Application A: pendulum clock | applications.py (Part A) |
| 4 | Emaan Shahbaz | 31777 |Application B: cardiac output | applications.py (Part B) |
| 5 | Nayab Mehmood | 33427 |Application C: solar energy | applications.py (Part C) |

Files submitted: `newton_cotes.py`, `applications.py`, `bisection.py`, `solar_power_15min.csv`, `figures/` (`convergence.png`, `pendulum.png`, `pendulum_integrand.png`, `solar_power.png`), `report.md`.

---

## Problem 1: Composite Newton–Cotes rules

*Members 1 and 2. Start with one sentence summing up the result, e.g. both rules hit their expected order on smooth integrands and drop to about 1.5 on √x.*

### Implementation

*Member 2: two or three sentences on `trapezoid_data` and `simpson_data`: varying spacing, how runs are split, what happens to a leftover panel.*

### (i) Validation, n = 64

| Integral | Exact value | Trapezoid | Trapezoid abs. error | Simpson | Simpson abs. error |
| --- | --- | --- | --- | --- | --- |
| I1 = ∫ sin x, [0, π] | 2 |  |  |  |  |
| I2 = ∫ e^(−x²), [0, 1] | 0.746824132812427 |  |  |  |  |
| I3 = ∫ √x, [0, 1] | 2/3 |  |  |  |  |

### (ii) Order of convergence

![Convergence of trapezoid and Simpson on I1, I2, I3](figures/convergence.png)

| Integral | Observed p, trapezoid | Observed p, Simpson | Expected p |
| --- | --- | --- | --- |
| I1 |  |  | 2 / 4 |
| I2 |  |  | 2 / 4 |
| I3 |  |  | 2 / 4 |

*Explain why I3 gives p ≈ 1.5 for both rules: which assumption in the error formulas fails for √x near 0?*

### (iii) Exactness

| Integrand on [0, 2] | Exact | Simpson, n = 2 | Error |
| --- | --- | --- | --- |
| x³ | 4 |  |  |
| x⁴ | 6.4 |  |  |

*Explain why a rule built from a quadratic is still exact for cubics.*

---

## Application A: Pendulum clock

*Member 3. Open with the headline result, e.g. seconds lost per day at 10°.*

**Method choice:** *which rule and why (f can be evaluated anywhere, smooth for small θ0).*

### (a) T/T0 across amplitudes

| θ0 (°) | Final n | T/T0 | % T exceeds T0 |
| --- | --- | --- | --- |
| 5 |  |  |  |
| 10 |  |  |  |
| 20 |  |  |  |
| 30 |  |  |  |
| 45 |  |  |  |
| 60 |  |  |  |
| 90 |  |  |  |
| 120 |  |  |  |
| 150 |  |  |  |
| 170 |  |  |  |
| 179 |  |  |  |

![Percentage by which T exceeds T0 against amplitude](figures/pendulum.png)

### (b) Time lost per day

*Seconds lost per day at 10° and at 4°, and whether a customer would notice within a week.*

### (c) Amplitude where T0 is 1% wrong

*Amplitude to 0.01°, found with bisection from Assignment 2. Explain why the integration error must be much smaller than the bisection tolerance.*

### (d) The hard case, θ0 = 179°

| Rule | K at n = 16 | Relative error, n = 16 | Evaluations for rel. error < 1e-6 |
| --- | --- | --- | --- |
| Trapezoid |  |  |  |
| Simpson |  |  |  |

![Integrand near φ = π/2 at θ0 = 179°](figures/pendulum_integrand.png)

*Explain why 179° is much harder than 10°, and why trapezoid may need fewer evaluations than Simpson (use f′(0) and f′(π/2)).*

---

## Application B: Cardiac output

*Member 4. Open with the CO value and whether it is in the normal 4–8 L/min range.*

**Method choice:** *which rule and why (tabulated data, spacing changes from 1 s to 2 s).*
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

Leftover panels done by trapezoid: 

### (b) Wrong spacing

*Percentage error from treating all readings as 1 s apart, and whether it could change a clinical decision.*
Assuming 1-second spacing gave a cardiac output of 6.26828 L/min with trapezoid and 6.26741 L/min with Simpson.These were 3.458% and 3.266% above their respective results from part (a), because the shorter intervals made the area smaller.Both results still fall in the normal range of 4–8 L/min, so the mistake would not change that judgment here, although it could for a value near either limit.

### (c) Why simpson_data, not composite_simpson

*Why `composite_simpson(f, a, b, n)` can't be applied to this data, and whether halving the spacing is possible.*
composite_simpson needs a function it can evaluate at equally spaced times, but the table only gives measurements and the spacing changes from 1 second to 2 seconds.Halving the spacing would require new measurements in between the existing ones, so the monitor would have to record the data more often.

### (d) Rounding

*Bound on the integral's error from 0.01 mg/L rounding, and whether the trapezoid vs Simpson gap is bigger than that bound.*
Each reading can be off by at most 0.005 mg/L, and the weights add up to 24 seconds for both rules, so the largest rounding effect is `0.005 × 24 = 0.120 mg·s/L`.The two areas differ by 0.085 mg·s/L, which is smaller than the rounding bound and gives us little reason to prefer one result based on that difference.

---

## Application C: Solar energy

*Member 5. Open with the day's energy and how much the hourly app misses per month.*

**Method choice:** *which rule and why (tabulated data with kinks at sunrise, sunset and clouds).*

### (a) and (b) Energy at three sampling rates

| Sampling | Trapezoid E (kWh) | Simpson E (kWh) |
| --- | --- | --- |
| 15 min (97 readings) |  |  |
| 30 min |  |  |
| Hourly |  |  |

![15-minute and hourly solar power over the day](figures/solar_power.png)

### (c) What the hourly app misses

*Energy missed per month (30 days) vs the 15-min trapezoid result. Is it the integration rule or the sampling? Point to the plot.*

### (d) Why higher order isn't better here

*Use Simpson's error formula (f⁽⁴⁾) to explain the trapezoid vs Simpson gap at sunrise, sunset and cloud edges.*

---

## Design Decisions

- **Detecting runs of equal spacing:** *how consecutive h values are compared using `spacing_rtol`, and how a run ends.*
- **Deciding that doubling n has converged:** *the stopping test (two successive results within 1e-10) and any cap on n.*
- **Counting function evaluations:** *how `CountedFunction` counts every point when called on an array.*

## Method-Selection Summary

| Situation | Use | Why |
| --- | --- | --- |
| Function you can evaluate anywhere, smooth |  |  |
| Function with weak derivatives at an end (e.g. √x) |  |  |
| Periodic-like integrand, f′ = 0 at both ends |  |  |
| Tabulated data, equal spacing |  |  |
| Tabulated data, spacing changes |  |  |
| Data with kinks or noise |  |  |
| Each evaluation is expensive |  |  |

## Limitations

- Problem 1: 
- Tabulated-data rules: 
- Application A: 
- Application B: 
- Application C: 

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
