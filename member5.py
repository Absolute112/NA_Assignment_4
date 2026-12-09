# Member 5 - Application C: Solar Energy

import numpy as np
import matplotlib.pyplot as plt
from newton_cotes import trapezoid_data, simpson_data


def application_c(csv_path="solar_power.csv"):
    """
    Calculate solar energy using trapezoidal and Simpson's rules.

    Parameters:
        csv_path: Path to the solar power CSV file.

    Returns:
        Dictionary containing energy estimates.

    Raises:
        FileNotFoundError: If the CSV file is missing.
        ValueError: If the data is invalid.

    Example:
        application_c("solar_power.csv")
    """

    # Load CSV file
    data = np.loadtxt(csv_path, delimiter=",", skiprows=1)

    time15 = data[:, 0]
    power15 = data[:, 1]

    # Check data
    if len(time15) != 97:
        raise ValueError("Expected 97 readings")

    if not np.allclose(time15, np.arange(97) * 0.25):
        raise ValueError("Incorrect time intervals")

    # Part (a): Hourly readings
    # Extract hourly readings because separate table is unavailable
    time60 = time15[::4]
    power60 = power15[::4]

    T60 = trapezoid_data(time60, power60)["value"]
    S60 = simpson_data(time60, power60)["value"]

    print("Part (a): Hourly Energy")
    print("Trapezoidal:", round(T60, 4), "kWh")
    print("Simpson:", round(S60, 4), "kWh")

    # Part (b): 15-minute and 30-minute readings
    time30 = time15[::2]
    power30 = power15[::2]

    T30 = trapezoid_data(time30, power30)["value"]
    S30 = simpson_data(time30, power30)["value"]

    T15 = trapezoid_data(time15, power15)["value"]
    S15 = simpson_data(time15, power15)["value"]

    print("\nPart (b): Energy Comparison")
    print("Interval       Trapezoidal     Simpson")
    print("60 minutes    ", round(T60, 4), "       ", round(S60, 4))
    print("30 minutes    ", round(T30, 4), "       ", round(S30, 4))
    print("15 minutes    ", round(T15, 4), "       ", round(S15, 4))

    # Plot hourly and 15-minute readings
    plt.figure(figsize=(10, 5))

    plt.plot(time15, power15, label="15-minute readings")
    plt.plot(time60, power60, "o--", label="Hourly readings")

    plt.xlabel("Time (hours)")
    plt.ylabel("Solar Power (kW)")
    plt.title("Solar Power vs Time")
    plt.legend()
    plt.grid()
    plt.savefig("solar_energy_plot.png", dpi=300)
    plt.show()

    # Part (c): Monthly energy missed
    daily_missed = T15 - T60
    monthly_missed = daily_missed * 30
    percentage_error = (daily_missed / T15) * 100

    print("\nPart (c): Energy Missed")
    print("Best estimate:", round(T15, 4), "kWh")
    print("Daily energy missed:", round(daily_missed, 4), "kWh")
    print("Monthly energy missed:", round(monthly_missed, 4), "kWh")
    print("Percentage error:", round(percentage_error, 4), "%")

    # Part (d): Difference between both methods
    difference = abs(S15 - T15)

    print("\nPart (d): Comparison of Methods")
    print("Difference:", round(difference, 4), "kWh")

    print("Simpson's rule requires smooth data.")
    print("Sunrise, sunset and clouds cause sharp changes.")
    print("Therefore, Simpson's rule is not always more accurate.")

    return {
        "hourly_trapezoid": T60,
        "hourly_simpson": S60,
        "30min_trapezoid": T30,
        "30min_simpson": S30,
        "15min_trapezoid": T15,
        "15min_simpson": S15,
        "monthly_missed": monthly_missed
    }


# Run Application C
if __name__ == "__main__":
    application_c()
