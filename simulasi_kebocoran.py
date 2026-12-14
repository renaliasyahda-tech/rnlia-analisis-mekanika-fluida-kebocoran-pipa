"""
PIPE LEAKAGE ANALYSIS
Effect of leak diameter on pressure and flow rate.

Based on the user's report:
"Analisis Pengaruh Diameter Kebocoran terhadap Penurunan Tekanan
dan Perubahan Debit Aliran pada Sistem Perpipaan Menggunakan
Persamaan Bernoulli dan Simulasi Python"

Run:
    pip install -r requirements.txt
    python simulasi_kebocoran.py

Outputs are saved in the folder: hasil_simulasi/

Model assumptions:
- Steady, incompressible water flow in a horizontal pipe.
- One circular leak at the midpoint of a 50 m pipe.
- Gauge pressures are used; atmospheric gauge pressure is zero.
- Baseline: constant Darcy friction factor and discharge coefficient.
- Enhanced: friction factor is recalculated using Reynolds number and
  Colebrook-White for turbulent flow.
- In the transition range (2300 <= Re < 4000), friction factor is
  linearly interpolated between the laminar and turbulent boundary values.
  This is a numerical convention because the report does not specify
  a unique transition-regime correlation.
"""

from pathlib import Path
import csv
import math

import matplotlib.pyplot as plt


# ---------------------------- PARAMETERS ------------------------------------
RHO = 1000.0          # kg/m^3, water density
MU = 0.001            # Pa.s, dynamic viscosity
PIPE_D = 0.05         # m, internal pipe diameter
PIPE_LENGTH = 50.0    # m, total pipe length
L1 = PIPE_LENGTH / 2  # m, upstream segment length
L2 = PIPE_LENGTH / 2  # m, downstream segment length
SUPPLY_PRESSURE = 200_000.0  # Pa, gauge pressure
ATM_GAUGE = 0.0       # Pa
F_BASELINE = 0.02     # Darcy friction factor
CD_BASELINE = 0.62    # discharge coefficient
LEAK_DIAMETERS_MM = [0, 1, 2, 3, 4, 5]
ROUGHNESS_SCENARIOS = [0.0, 5e-6, 50e-6]  # m: 0, 5, 50 micrometres

OUTPUT_DIR = Path("hasil_simulasi")
OUTPUT_DIR.mkdir(exist_ok=True)


# ---------------------------- BASIC EQUATIONS -------------------------------
def pipe_area(diameter_m):
    return math.pi * diameter_m**2 / 4.0


def leak_flow_area(leak_diameter_m):
    return math.pi * leak_diameter_m**2 / 4.0


def reynolds_number(flow_m3_s, diameter_m=PIPE_D):
    velocity = flow_m3_s / pipe_area(diameter_m)
    return RHO * velocity * diameter_m / MU


def friction_colebrook(reynolds, diameter_m, roughness_m):
    """Darcy friction factor with laminar/transition/turbulent treatment."""
    if reynolds <= 0:
        return 0.0
    if reynolds < 2300:
        return 64.0 / reynolds

    relative_roughness = roughness_m / diameter_m

    # Solve Colebrook-White by fixed-point iteration for Re >= 4000.
    def turbulent_colebrook(re):
        f = 0.02
        for _ in range(200):
            rhs = -2.0 * math.log10(
                relative_roughness / 3.7 + 2.51 / (re * math.sqrt(f))
            )
            new_f = 1.0 / (rhs * rhs)
            if abs(new_f - f) < 1e-12:
                return new_f
            f = new_f
        return f

    if reynolds >= 4000:
        return turbulent_colebrook(reynolds)

    # Transition region: linear interpolation between Re=2300 and Re=4000.
    f_laminar_edge = 64.0 / 2300.0
    f_turbulent_edge = turbulent_colebrook(4000.0)
    fraction = (reynolds - 2300.0) / (4000.0 - 2300.0)
    return f_laminar_edge + fraction * (f_turbulent_edge - f_laminar_edge)


def pressure_loss_coefficient(friction_factor, length_m, diameter_m):
    """Delta P = K * Q^2, with Q in m^3/s and pressure in Pa."""
    area = pipe_area(diameter_m)
    return friction_factor * length_m * RHO / (
        2.0 * diameter_m * area**2
    )


# ---------------------------- BASELINE MODEL -------------------------------
def solve_baseline(leak_diameter_mm, supply_pressure=SUPPLY_PRESSURE,
                   pipe_diameter=PIPE_D, cd=CD_BASELINE,
                   friction_factor=F_BASELINE):
    d_leak = leak_diameter_mm / 1000.0
    a_leak = leak_flow_area(d_leak)
    k1 = pressure_loss_coefficient(friction_factor, L1, pipe_diameter)
    k2 = pressure_loss_coefficient(friction_factor, L2, pipe_diameter)

    alpha = cd * a_leak * math.sqrt(2.0 * k2 / RHO)
    q_out = math.sqrt(
        max(supply_pressure - ATM_GAUGE, 0.0)
        / (k1 * (1.0 + alpha)**2 + k2)
    )
    q_leak = alpha * q_out
    q_in = q_out + q_leak
    p_junction = ATM_GAUGE + k2 * q_out**2

    return {
        "d_mm": leak_diameter_mm,
        "q_in_L_s": q_in * 1000.0,
        "q_out_L_s": q_out * 1000.0,
        "q_leak_L_s": q_leak * 1000.0,
        "p_junction_kPa": p_junction / 1000.0,
        "Re": reynolds_number(q_out, pipe_diameter),
    }


# ---------------------------- ENHANCED MODEL -------------------------------
def solve_enhanced(leak_diameter_mm, supply_pressure=SUPPLY_PRESSURE,
                   pipe_diameter=PIPE_D, roughness=50e-6,
                   cd=CD_BASELINE):
    d_leak = leak_diameter_mm / 1000.0
    a_leak = leak_flow_area(d_leak)
    area_pipe = pipe_area(pipe_diameter)

    def state_for_qout(q_out):
        re2 = RHO * (q_out / area_pipe) * pipe_diameter / MU
        f2 = friction_colebrook(re2, pipe_diameter, roughness)
        k2 = pressure_loss_coefficient(f2, L2, pipe_diameter)
        p_j = ATM_GAUGE + k2 * q_out**2

        q_leak = cd * a_leak * math.sqrt(
            max(2.0 * (p_j - ATM_GAUGE) / RHO, 0.0)
        )
        q_in = q_out + q_leak

        re1 = RHO * (q_in / area_pipe) * pipe_diameter / MU
        f1 = friction_colebrook(re1, pipe_diameter, roughness)
        k1 = pressure_loss_coefficient(f1, L1, pipe_diameter)
        residual = supply_pressure - p_j - k1 * q_in**2

        return residual, q_in, q_leak, p_j, f1, f2, re1, re2

    # Bisection for positive physical outlet flow.
    low = 1e-12
    high = 0.1  # m^3/s; expanded if required
    while state_for_qout(high)[0] > 0 and high < 10.0:
        high *= 2.0

    for _ in range(250):
        mid = (low + high) / 2.0
        residual = state_for_qout(mid)[0]
        if residual > 0:
            low = mid
        else:
            high = mid
        if high - low < 1e-13:
            break

    q_out = (low + high) / 2.0
    _, q_in, q_leak, p_j, f1, f2, re1, re2 = state_for_qout(q_out)

    return {
        "d_mm": leak_diameter_mm,
        "q_in_L_s": q_in * 1000.0,
        "q_out_L_s": q_out * 1000.0,
        "q_leak_L_s": q_leak * 1000.0,
        "p_junction_kPa": p_j / 1000.0,
        "f1": f1,
        "f2": f2,
        "Re1": re1,
        "Re2": re2,
    }


# ---------------------------- OUTPUT HELPERS --------------------------------
def save_csv(filename, rows):
    if not rows:
        return
    path = OUTPUT_DIR / filename
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved: {path}")


def save_plot(filename, x, series, xlabel, ylabel, title):
    plt.figure(figsize=(8, 5))
    for label, y in series:
        plt.plot(x, y, marker="o", linewidth=2, label=label)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    path = OUTPUT_DIR / filename
    plt.savefig(path, dpi=300)
    plt.close()
    print(f"Saved: {path}")


def main():
    diameters = LEAK_DIAMETERS_MM

    baseline = [solve_baseline(d) for d in diameters]
    enhanced = [solve_enhanced(d, roughness=50e-6) for d in diameters]

    save_csv("hasil_baseline.csv", baseline)
    save_csv("hasil_enhanced_roughness_50um.csv", enhanced)

    # Comparison plots: baseline vs enhanced (epsilon = 50 micrometres).
    save_plot(
        "01_debit_kebocoran_vs_diameter.png", diameters,
        [("Baseline", [r["q_leak_L_s"] for r in baseline]),
         ("Enhanced, ε = 50 µm", [r["q_leak_L_s"] for r in enhanced])],
        "Leak diameter (mm)", "Leak flow rate (L/s)",
        "Effect of Leak Diameter on Leakage Flow Rate"
    )
    save_plot(
        "02_tekanan_vs_diameter.png", diameters,
        [("Baseline", [r["p_junction_kPa"] for r in baseline]),
         ("Enhanced, ε = 50 µm", [r["p_junction_kPa"] for r in enhanced])],
        "Leak diameter (mm)", "Junction pressure (kPa)",
        "Junction Pressure versus Leak Diameter"
    )
    save_plot(
        "03_debit_outlet_vs_diameter.png", diameters,
        [("Baseline", [r["q_out_L_s"] for r in baseline]),
         ("Enhanced, ε = 50 µm", [r["q_out_L_s"] for r in enhanced])],
        "Leak diameter (mm)", "Outlet flow rate (L/s)",
        "Outlet Flow Rate versus Leak Diameter"
    )

    # Supply pressure sensitivity, d = 3 mm.
    pressure_rows = []
    for ps_kpa in [100, 150, 200, 250]:
        result = solve_enhanced(3, supply_pressure=ps_kpa * 1000,
                                roughness=50e-6)
        result["supply_pressure_kPa"] = ps_kpa
        pressure_rows.append(result)
    save_csv("sensitivitas_tekanan_suplai.csv", pressure_rows)
    save_plot(
        "04_sensitivitas_tekanan_suplai.png",
        [r["supply_pressure_kPa"] for r in pressure_rows],
        [("Leak flow", [r["q_leak_L_s"] for r in pressure_rows])],
        "Supply pressure (kPa)", "Leak flow rate (L/s)",
        "Supply Pressure Sensitivity (leak diameter = 3 mm)"
    )

    # Pipe diameter sensitivity, d = 3 mm.
    pipe_rows = []
    for dp_mm in [40, 50, 60, 70]:
        result = solve_enhanced(3, pipe_diameter=dp_mm / 1000,
                                roughness=50e-6)
        result["pipe_diameter_mm"] = dp_mm
        pipe_rows.append(result)
    save_csv("sensitivitas_diameter_pipa.csv", pipe_rows)
    save_plot(
        "05_sensitivitas_diameter_pipa.png",
        [r["pipe_diameter_mm"] for r in pipe_rows],
        [("Outlet flow", [r["q_out_L_s"] for r in pipe_rows]),
         ("Leak flow", [r["q_leak_L_s"] for r in pipe_rows])],
        "Pipe diameter (mm)", "Flow rate (L/s)",
        "Pipe Diameter Sensitivity (leak diameter = 3 mm)"
    )

    # Absolute roughness sensitivity, d = 3 mm.
    roughness_rows = []
    for eps in ROUGHNESS_SCENARIOS:
        result = solve_enhanced(3, roughness=eps)
        result["roughness_um"] = eps * 1e6
        roughness_rows.append(result)
    save_csv("sensitivitas_kekasaran.csv", roughness_rows)

    # Discharge coefficient sensitivity, d = 5 mm.
    cd_rows = []
    for cd in [0.60, 0.62, 0.67, 0.75, 0.85]:
        result = solve_enhanced(5, roughness=50e-6, cd=cd)
        result["Cd"] = cd
        cd_rows.append(result)
    save_csv("sensitivitas_koefisien_debit.csv", cd_rows)

    print("\nBaseline results:")
    print("d (mm) | Qleak (L/s) | Qout (L/s) | Pj (kPa)")
    for row in baseline:
        print(f'{row["d_mm"]:>6.1f} | {row["q_leak_L_s"]:>11.5f} | '
              f'{row["q_out_L_s"]:>10.5f} | {row["p_junction_kPa"]:>8.5f}')

    print("\nDone. Check the 'hasil_simulasi' folder.")
    print("Note: numerical simulation results are model predictions,")
    print("not experimental validation.")


if __name__ == "__main__":
    main()
