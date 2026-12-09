#Part B:
import numpy as np
from newton_cotes import simpson_data, trapezoid_data
heart_time = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 22, 24])
heart_dye = np.array([0.00, 0.00, 0.00, 2.42, 5.96, 7.79, 7.85, 6.87, 5.49, 4.12,2.96, 2.05, 1.39, 0.59, 0.24, 0.09, 0.03, 0.01, 0.00])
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
    if min(trap, sim["value"], wrong_trap, wrong_sim) <= 0: raise ValueError("The dye integral must be positive.")
    trap_co = 60 * dose / trap
    sim_co = 60 * dose / sim["value"]
    wrong_trap_co = 60 * dose / wrong_trap
    wrong_sim_co = 60 * dose / wrong_sim
    trap_error = (wrong_trap_co - trap_co) / trap_co * 100
    sim_error = (wrong_sim_co - sim_co) / sim_co * 100
    bound = 0.005 * (time[-1] - time[0])
    gap = abs(trap - sim["value"])
    print("Application B - Cardiac output")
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
if __name__ == "__main__": heart(heart_time, heart_dye, heart_dose)
