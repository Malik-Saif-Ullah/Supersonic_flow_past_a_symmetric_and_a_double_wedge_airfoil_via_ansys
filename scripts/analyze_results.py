"""
Post-processing of the Fluent force reports.

Reads  data/forces_summary.csv  (values transcribed from the Fluent report
screenshots in images/results/*/*_force.png) and produces:

  results/force_coefficients.csv     drag / lift forces and coefficients
  results/force_coefficients.md      the same table, ready to paste in a README
  results/drag_force_vs_mach.png     raw drag force vs Mach number
  results/drag_coefficient_vs_mach.png   Cd vs Mach number
  results/ackeret_check.txt          theory check of the double-wedge at M = 2 (Ackeret, shock-expansion)
  results/wedge_M1.0_force_history.png   fx / fy history of the saved Fluent run

Reference quantities (EDIT HERE if your setup differs):
  p_inf = 101325 Pa   operating pressure and 0 Pa gauge far-field pressure
  gamma = 1.4         ratio of specific heats of air
  chord = 1.0 m       both airfoils are about 1 m long (see mesh/*.msh)
Fluent 2D forces are per metre of span, so Cd = D / (q_inf * chord).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

P_INF = 101325.0
GAMMA = 1.4
CHORD = 1.0
WEDGE_THICKNESS_RATIO = 0.10      # t/c of the double wedge (0.1 m thick over ~1 m chord)

df = pd.read_csv(ROOT / "data" / "forces_summary.csv")

# dynamic pressure q = 0.5 * rho * U^2 = 0.5 * gamma * p * M^2
df["q_inf_Pa"] = 0.5 * GAMMA * P_INF * df["mach"] ** 2
df["Cd"] = df["drag_fx_N_per_m"] / (df["q_inf_Pa"] * CHORD)
df["Cl"] = df["lift_fy_N_per_m"] / (df["q_inf_Pa"] * CHORD)
df["lift_to_drag_percent"] = 100 * df["lift_fy_N_per_m"].abs() / df["drag_fx_N_per_m"]

# ratio of the two airfoils at each Mach number
piv = df.pivot(index="mach", columns="airfoil", values="drag_fx_N_per_m")
piv["wedge_vs_symmetric_drag_percent"] = 100 * (piv["double_wedge"] / piv["symmetric"] - 1)
piv_cd = df.pivot(index="mach", columns="airfoil", values="Cd")

df.round(5).to_csv(OUT / "force_coefficients.csv", index=False)

with open(OUT / "force_coefficients.md", "w", encoding="utf-8") as f:
    f.write("| M | Airfoil | Drag Fx (N/m) | Lift Fy (N/m) | q_inf (Pa) | Cd | Cl | |Lift|/Drag (%) |\n")
    f.write("|---|---|---:|---:|---:|---:|---:|---:|\n")
    for _, r in df.iterrows():
        f.write(f"| {r.mach:.1f} | {r.airfoil.replace('_','-')} | {r.drag_fx_N_per_m:,.1f} | "
                f"{r.lift_fy_N_per_m:,.3f} | {r.q_inf_Pa:,.0f} | {r.Cd:.4f} | {r.Cl:+.5f} | "
                f"{r.lift_to_drag_percent:.2f} |\n")
print(df.round(4).to_string(index=False))
print("\nDrag ratio (double-wedge vs symmetric):")
print(piv.round(2).to_string())

style = {"symmetric": ("tab:blue", "o", "Symmetric airfoil"),
         "double_wedge": ("tab:red", "s", "Double-wedge airfoil")}

def line_plot(col, ylabel, fname, log=False):
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
    for name, g in df.groupby("airfoil"):
        c, m, lab = style[name]
        ax.plot(g["mach"], g[col], marker=m, color=c, label=lab, lw=1.8)
    ax.set_xlabel("Free-stream Mach number, $M_\\infty$")
    ax.set_ylabel(ylabel)
    ax.set_xticks([0.3, 0.8, 1.0, 2.0])
    if log:
        ax.set_yscale("log")
    ax.grid(alpha=0.3, which="both")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / fname)
    plt.close(fig)

line_plot("drag_fx_N_per_m", "Drag force per unit span (N/m)", "drag_force_vs_mach.png", log=True)
line_plot("Cd", "Drag coefficient, $C_d$", "drag_coefficient_vs_mach.png")

# ---------------------------------------------------------------------------
# Theory check for the double wedge at M = 2, alpha = 0
#   * Ackeret (linear) theory:    Cd_wave = 4 (t/c)^2 / sqrt(M^2 - 1)
#   * Shock-expansion theory:     oblique shock on the front facets, Prandtl-Meyer
#                                 expansion (2 x wedge half angle) onto the rear facets
#   * Skin friction:              turbulent flat plate, Cf = 0.455 / (log10 Re)^2.58,
#                                 two faces, used only as an upper-bound estimate
# ---------------------------------------------------------------------------
def shock_expansion(M1, half_angle, g=GAMMA):
    def tbm(b):
        return 2 / np.tan(b) * ((M1**2 * np.sin(b)**2 - 1) / (M1**2 * (g + np.cos(2 * b)) + 2)) - np.tan(half_angle)
    bs = np.linspace(np.arcsin(1 / M1) + 1e-9, np.pi / 2 - 1e-9, 400000)
    v = tbm(bs)
    i = np.where(v[:-1] * v[1:] < 0)[0][0]
    lo, hi = bs[i], bs[i + 1]
    for _ in range(80):                                  # weak-shock root by bisection
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if tbm(lo) * tbm(mid) <= 0 else (mid, hi)
    beta = 0.5 * (lo + hi)
    Mn1 = M1 * np.sin(beta)
    p2 = 1 + 2 * g / (g + 1) * (Mn1**2 - 1)              # p2 / p_inf
    Mn2 = np.sqrt((1 + (g - 1) / 2 * Mn1**2) / (g * Mn1**2 - (g - 1) / 2))
    M2 = Mn2 / np.sin(beta - half_angle)
    nu = lambda M: (np.sqrt((g + 1) / (g - 1)) * np.arctan(np.sqrt((g - 1) / (g + 1) * (M**2 - 1)))
                    - np.arctan(np.sqrt(M**2 - 1)))
    target = nu(M2) + 2 * half_angle
    lo, hi = 1.0001, 10.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if nu(mid) < target else (lo, mid)
    M3 = 0.5 * (lo + hi)
    pr = lambda M: (1 + (g - 1) / 2 * M**2) ** (-g / (g - 1))
    p3 = p2 * pr(M3) / pr(M2)                            # p3 / p_inf
    return np.degrees(beta), M2, M3, p2, p3

M = 2.0
tc = WEDGE_THICKNESS_RATIO
half_angle = np.arctan(tc / 2 / 0.5)                     # facet half angle, about 5.7 deg
beta, M2, M3, p2, p3 = shock_expansion(M, half_angle)
cd_ackeret = 4 * tc**2 / np.sqrt(M**2 - 1)
cd_se = (p2 - p3) * tc / (0.5 * GAMMA * M**2)            # (p_front - p_rear) * thickness / (q * c)
T_INF = 300.0                                            # ASSUMED far-field static temperature
rho = P_INF / (287.05 * T_INF)
mu = 1.716e-5 * (T_INF / 273.11) ** 1.5 * (273.11 + 110.56) / (T_INF + 110.56)
Re = rho * M * np.sqrt(GAMMA * 287.05 * T_INF) * CHORD / mu
cd_fric = 2 * 0.455 / np.log10(Re) ** 2.58
cd_cfd = float(df[(df.airfoil == "double_wedge") & (df.mach == 2.0)]["Cd"].iloc[0])
with open(OUT / "ackeret_check.txt", "w", encoding="utf-8") as f:
    f.write("Double-wedge, M = 2.0, alpha = 0 deg, t/c = %.2f, facet half angle = %.2f deg\n\n" % (tc, np.degrees(half_angle)))
    f.write(f"Attached oblique shock angle (theory)      : {beta:.1f} deg\n")
    f.write(f"Mach number behind shock / after expansion : {M2:.2f} / {M3:.2f}\n")
    f.write(f"Front-facet static pressure p/p_inf        : {p2:.3f}  (about {p2*P_INF/1000:.0f} kPa)\n")
    f.write(f"Rear-facet static pressure  p/p_inf        : {p3:.3f}  (about {p3*P_INF/1000:.0f} kPa)\n\n")
    f.write(f"Cd, Ackeret linear theory (wave drag)      : {cd_ackeret:.4f}\n")
    f.write(f"Cd, shock-expansion theory (wave drag)     : {cd_se:.4f}\n")
    f.write(f"Cd, flat-plate friction, upper estimate    : {cd_fric:.4f}   (Re = {Re:.2e}, T_inf = {T_INF:.0f} K assumed)\n")
    f.write(f"Cd, theory total (shock-expansion + friction): {cd_se + cd_fric:.4f}\n")
    f.write(f"Cd, Fluent (pressure + friction)           : {cd_cfd:.4f}\n")
    f.write(f"Fluent minus theory total                  : {100*(cd_cfd/(cd_se+cd_fric)-1):+.1f} %\n")
print("\n" + open(OUT / "ackeret_check.txt", encoding="utf-8").read())

# force history of the saved Fluent run (double wedge, M = 1.0, 2000 iterations)
hist = ROOT / "workbench_project/Mesh2/Mesh2_files/dp0/FFF/Fluent"
def read_rfile(p):
    rows = []
    for line in open(p):
        t = line.split()
        if len(t) == 2:
            try:
                rows.append((int(t[0]), float(t[1])))
            except ValueError:
                pass
    return np.array(rows)

if (hist / "fx-rfile.out").exists():
    fx, fy = read_rfile(hist / "fx-rfile.out"), read_rfile(hist / "fy-rfile.out")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), dpi=200)
    ax[0].plot(fx[:, 0], fx[:, 1], color="tab:red", lw=1.2)
    ax[0].set_title("Drag force fx (double-wedge, $M_\\infty$ = 1.0)")
    ax[1].plot(fy[:, 0], fy[:, 1], color="tab:green", lw=1.2)
    ax[1].set_title("Lift force fy (double-wedge, $M_\\infty$ = 1.0)")
    for a in ax:
        a.set_xlabel("Iteration"); a.set_ylabel("Force (N/m)"); a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "wedge_M1.0_force_history.png")
    plt.close(fig)
    tail = fx[-200:, 1]
    print(f"fx last 200 its: mean {tail.mean():.3f}, std {tail.std():.4f}, final {fx[-1,1]:.3f}")
    tail = fy[-200:, 1]
    print(f"fy last 200 its: mean {tail.mean():.3f}, std {tail.std():.4f}, final {fy[-1,1]:.3f}")
