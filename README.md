# Supersonic Flow Past a Symmetric and a Double-Wedge Airfoil using ANSYS Fluent

**SYSE 822 Applied Aerodynamics, Group 4.** A compressible, turbulent, 2D CFD comparison of a rounded symmetric airfoil and a sharp double-wedge airfoil at four free-stream Mach numbers, from subsonic to supersonic.

![ANSYS Fluent](https://img.shields.io/badge/ANSYS%20Fluent-2023%20R2-orange)
![Solver](https://img.shields.io/badge/solver-pressure--based%2C%20steady%2C%202D-blue)
![Turbulence](https://img.shields.io/badge/turbulence-k--omega%20SST-green)
![Analysis](https://img.shields.io/badge/post--processing-Python%203-yellow)

![Pressure contours, all eight cases](images/composites/pressure_comparison.png)

## Contents

1. [Overview and headline results](#1-overview-and-headline-results)
2. [Repository structure](#2-repository-structure)
3. [Problem definition](#3-problem-definition)
4. [Methodology and setup](#4-methodology-and-setup)
5. [Results](#5-results)
6. [Critical assessment: limitations and next steps](#6-critical-assessment-limitations-and-next-steps)
7. [How to reproduce](#7-how-to-reproduce)
8. [Documents](#8-documents)
9. [Team and credits](#9-team-and-credits)

---

## 1. Overview and headline results

An airfoil that is excellent at one Mach number can be a poor choice at another. This project makes that concrete. Two shapes are simulated at the same angle of attack (0 degrees), with identical solver settings, at **M = 0.3, 0.8, 1.0 and 2.0**, giving **eight steady simulations**. For each one we compare velocity, pressure and temperature contours, the drag and lift forces reported by Fluent, and the shock waves that form.

* **Symmetric airfoil:** rounded nose, thickest near the front, structured C-type quadrilateral mesh.
* **Double-wedge airfoil:** sharp leading and trailing edges, two flat faces meeting at a mid-chord shoulder, unstructured triangular mesh with inflation layers.

What the simulations show:

| M | Regime | Symmetric drag (N/m) | Cd | Double-wedge drag (N/m) | Cd | Wedge vs symmetric |
|:---:|---|---:|---:|---:|---:|---:|
| 0.3 | Subsonic | 51.0 | 0.0080 | 49.3 | 0.0077 | -3 % |
| 0.8 | Transonic | 696.8 | 0.0154 | 1,806.9 | 0.0398 | +159 % |
| 1.0 | Sonic | 7,800.2 | 0.1100 | 6,489.7 | 0.0915 | -17 % |
| 2.0 | Supersonic | 27,374.7 | 0.0965 | 8,281.8 | 0.0292 | -70 % |

(Forces are per metre of span, straight from the Fluent `fx` and `fy` report definitions. Cd uses q∞ = 0.5 γ p∞ M² and a 1 m chord, see [Section 5.1](#51-lift-and-drag).)

1. **M = 0.3:** no shocks, and both shapes give about 50 N/m (Cd about 0.008). Shape barely matters.
2. **M = 0.8:** local supersonic pockets end in shocks. The rounded airfoil is far better: the double wedge has 2.6 times the drag, because its sharp shoulder produces strong normal shocks.
3. **M = 1.0:** the shocks sweep back to the trailing edge and drag climbs steeply. Cd peaks here for both shapes. The wedge is 17 % lower.
4. **M = 2.0:** the rounded nose forces a detached bow shock, while the wedge keeps attached oblique shocks and expansion fans. The wedge has **70 % less drag** (8.3 kN/m against 27.4 kN/m).
5. **Sanity check:** the double-wedge Cd at M = 2 is 0.0292. Shock-expansion theory gives 0.0232 wave drag plus at most about 0.005 of skin friction, so Fluent is within roughly 4 % of the theoretical total ([Section 5.5](#55-sanity-check-against-theory)).

**Take away:** rounded noses suit subsonic and transonic flight, sharp thin edges are needed for supersonic flight.

---

## 2. Repository structure

```
.
├── README.md                          this file
├── docs/
│   ├── Report.pdf                     LaTeX report (setup, meshes, contours, force reports)
│   └── Applied_Aero_Airfoil_Comparison.pptx   16 slide presentation with the shock analysis
├── geometry/
│   └── Supersonic.scdoc               SpaceClaim geometry of the double-wedge domain
├── mesh/
│   ├── airfoil.msh                    symmetric airfoil, structured C-mesh (Fluent format)
│   └── DobuleWedge.msh                double-wedge, unstructured mesh (original file name kept)
├── workbench_project/
│   └── Mesh2/                         ANSYS Workbench project (Mesh2.wbpj + Mesh2_files)
│       └── Mesh2_files/dp0/FFF/Fluent/
│           ├── FFF.cas.h5, FFF-2.cas.h5, FFF-Setup-Output.cas.h5   Fluent case files
│           ├── FFF-2-02000.dat.h5     solution data, double-wedge M = 1.0, iteration 2000
│           ├── fx-rfile.out, fy-rfile.out   drag and lift histories of that run
│           └── SolutionMonitor.gz     residual monitor data
├── data/
│   └── forces_summary.csv             the eight lift and drag values read from Fluent
├── results/                           tables and plots made by scripts/analyze_results.py
├── images/
│   ├── mesh/                          mesh screenshots
│   ├── setup/                         Fluent setup dialogs
│   ├── convergence/                   residual history
│   ├── results/symmetric, double_wedge/   32 contour and force screenshots
│   └── composites/                    side by side comparison figures
└── scripts/
    ├── analyze_results.py             Cd, drag ratios, theory check, plots
    ├── make_composites.py             builds the comparison figures
    ├── mesh_stats.py                  cell counts and domain size from the .msh files
    └── requirements.txt
```

> **What is and is not stored.** The Fluent case and data files saved in `workbench_project` belong to the **double-wedge at M = 1.0** (2000 iterations). The other seven cases use the same setup with a different `MachNo` value and are regenerated by following [Section 7](#7-how-to-reproduce). For the symmetric airfoil the repository holds the mesh (`airfoil.msh`) and every screenshot of its results, but no saved case file.

---

## 3. Problem definition

| Item | Value |
|---|---|
| Geometry 1 | Symmetric airfoil, rounded leading edge, chord about 1 m |
| Geometry 2 | Double-wedge airfoil, chord about 1 m, thickness 0.1 m (t/c about 10 %), facet half angle about 5.7 degrees |
| Angle of attack | 0 degrees (flow direction x = 1, y = 0) |
| Free-stream Mach numbers | 0.3 (subsonic), 0.8 (transonic), 1.0 (sonic), 2.0 (supersonic) |
| Free-stream pressure | 101,325 Pa absolute (operating pressure 101,325 Pa, gauge far-field pressure 0 Pa) |
| Free-stream temperature | 300 K, the Fluent default, assumed here because the Thermal tab was not captured in the report |
| Fluid | Air as an ideal gas, γ = 1.4 |
| Flow model | 2D planar, steady, compressible, fully turbulent RANS |
| Quantities compared | Velocity, static pressure and static temperature contours, drag (fx) and lift (fy), shock structure |

Estimated flow conditions (T∞ = 300 K, chord 1 m, Sutherland viscosity):

| M | Velocity (m/s) | Reynolds number | Dynamic pressure q∞ (Pa) | Stagnation temperature (K) |
|:---:|---:|---:|---:|---:|
| 0.3 | 104 | 6.6 × 10⁶ | 6,383 | 305 |
| 0.8 | 278 | 1.8 × 10⁷ | 45,394 | 338 |
| 1.0 | 347 | 2.2 × 10⁷ | 70,928 | 360 |
| 2.0 | 694 | 4.4 × 10⁷ | 283,710 | 540 |

---

## 4. Methodology and setup

### 4.1 Workflow

1. **Geometry:** airfoil and flow domain drawn in ANSYS SpaceClaim (`geometry/Supersonic.scdoc` for the double wedge).
2. **Mesh:** structured C-mesh for the symmetric airfoil and unstructured triangles with inflation layers for the double wedge (the double-wedge file was written by ANSYS Meshing). Named selections: the airfoil wall and the outer boundary.
3. **Setup:** ANSYS Fluent 2023 R2 launched from a Workbench *Fluid Flow* system (the session journal shows 32 processes).
4. **Boundary condition:** one pressure far-field boundary whose Mach number is the input parameter **`MachNo`**. One case file serves all four Mach numbers, only the parameter changes.
5. **Solve:** steady solution, residuals and the `fx` and `fy` force histories monitored.
6. **Post-process:** contours of velocity, pressure and temperature, force reports, Python analysis for coefficients and theory checks.

### 4.2 Computational domains

| | Symmetric airfoil | Double-wedge airfoil |
|---|---|---|
| Domain x range | -20 to 25 | -6.57 to 18.43 |
| Domain y range | -30 to 30 | -6 to 6 |
| Extent in chords (approx.) | 20 upstream, 24 downstream, ±30 | 6.6 upstream, 17.4 downstream, ±6 |
| Outer boundary | `pressure-far-field`, 350 faces | `farfield`, 148 faces, set to pressure far-field in Fluent |
| Airfoil surface | `wall-top` and `wall-bottom`, 100 faces each | `airfoil`, 3,932 faces |

### 4.3 Meshing

![Mesh overview](images/composites/mesh_overview.png)

| | Symmetric airfoil | Double-wedge airfoil |
|---|---|---|
| File | `mesh/airfoil.msh` | `mesh/DobuleWedge.msh` |
| Topology | Structured C-type quadrilaterals, clustered at the wall and along the wake | Unstructured triangles, densely refined around the airfoil, quad inflation layers on the wall |
| Nodes | 10,075 | 98,326 |
| Cells | 9,800 | 113,932 |
| Faces | 19,875 | 212,258 |

Run `python scripts/mesh_stats.py` to print these numbers from the files.

Two practical notes when importing the meshes into Fluent yourself:

* In `DobuleWedge.msh` the outer boundary is imported as a **wall**. Change its type to **pressure-far-field** before solving.
* In `airfoil.msh` the airfoil is split into `wall-top` and `wall-bottom`. Select **both** zones in the lift and drag report definitions (the report in this project used a single zone called `airfoil`).

### 4.4 Fluent setup

The same settings were used for all eight runs. Only `MachNo` changes.

| Step | Setting | Screenshot |
|---|---|---|
| **General** | Pressure-based solver, absolute velocity formulation, steady, 2D planar, gravity off | <img src="images/setup/setup_general.png" width="200"> |
| **Energy** | Energy equation on (needed for compressible flow), two-temperature model off | <img src="images/setup/setup_energy.png" width="200"> |
| **Turbulence** | k-ω SST, production limiter on, viscous heating on, near-wall treatment "correlation", curvature and corner-flow corrections off, transition model none. Model constants left at their defaults (α*∞ = 1, α∞ = 0.52, β*∞ = 0.09, a1 = 0.31, β_i inner 0.075, β_i outer 0.0828) | <img src="images/setup/setup_turbulence.png" width="260"> |
| **Air properties** | Density: ideal gas. cp = 1006.43 J/(kg K). Thermal conductivity = 0.0242 W/(m K). Molecular weight = 28.966 kg/kmol | <img src="images/setup/setup_air_properties.png" width="300"> |
| **Viscosity** | Sutherland, three-coefficient method: μ₀ = 1.716 × 10⁻⁵ kg/(m s), T₀ = 273.11 K, S = 110.56 K | <img src="images/setup/setup_sutherland.png" width="300"> |
| **Boundary condition** | `pressure_far_field`: gauge pressure 0 Pa, Mach number = parameter `MachNo`, flow direction (1, 0), turbulence by intensity (5 %) and viscosity ratio (10) | <img src="images/setup/setup_bc_farfield.png" width="300"> |
| **Lift report** | `fy`: lift force on zone `airfoil`, force vector (0, 1), report file and plot on, output parameter created | <img src="images/setup/setup_report_definitions.png" width="260"> |
| **Drag report** | `fx`: drag force on zone `airfoil`, force vector (1, 0), report file and plot on, output parameter created | <img src="images/setup/setup_report_drag.png" width="260"> |
| **Residual monitors** | continuity, x-velocity, y-velocity, energy, k and omega, absolute criteria 10⁻⁶, convergence check on, 1000 iterations plotted and stored | <img src="images/setup/setup_residuals.png" width="300"> |

**Why these choices**

* **Energy equation and ideal gas.** Density changes with temperature and pressure once the flow is compressible, so the energy equation and an ideal-gas density law are essential.
* **Sutherland viscosity.** At M = 2 the stagnation temperature reaches about 540 K and viscosity changes noticeably with temperature.
* **k-ω SST.** It handles boundary layers and adverse pressure gradients well, and it is the usual starting turbulence model for airfoil work (Menter, AIAA Journal 32(8), 1994).
* **Pressure far-field.** It is the standard compressible boundary condition for external flow because it is based on characteristics and accepts the Mach number directly.
* **`MachNo` as a parameter.** A single case file guarantees that the four Mach numbers differ in nothing else.

**Settings that were not documented in the original report.** Spatial discretisation, pressure-velocity coupling and relaxation or Courant settings, the initialisation method, the far-field static temperature and the solver iteration count of each case are not captured in the screenshots. They can be read from the saved case (`FFF-2.cas.h5`, Solution Methods and Boundary Conditions panels). For a shock-dominated problem it is worth stating them explicitly when you rebuild the cases.

### 4.5 Running the eight cases

1. Open the case, set `MachNo` in the Workbench Parameter Set (or in the far-field dialog) to 0.3, 0.8, 1.0 or 2.0.
2. Initialise the solution from the far-field values and run. The residual plot in this project covers 1000 iterations, and the saved double-wedge M = 1.0 run was continued to 2000.
3. Check that the `fx` and `fy` histories have flattened, not only the residuals.
4. Export velocity, static pressure and static temperature contours and the force report for each case.

### 4.6 Post-processing

* Contours of velocity magnitude, static pressure and static temperature (blue = low, red = high) with the mesh displayed.
* Force reports for `fx` (drag) and `fy` (lift), transcribed into `data/forces_summary.csv`.
* `scripts/analyze_results.py` turns those forces into coefficients, ratios, plots and a theory check.

---

## 5. Results

### 5.1 Lift and drag

Drag (Fluent `fx`) and lift (`fy`), per metre of span:

| M | Regime | Symmetric drag (N/m) | Symmetric Cd | Double-wedge drag (N/m) | Double-wedge Cd | Wedge vs symmetric |
|:---:|---|---:|---:|---:|---:|---:|
| 0.3 | Subsonic | 51.0 | 0.0080 | 49.3 | 0.0077 | -3 % |
| 0.8 | Transonic | 696.8 | 0.0154 | 1,806.9 | 0.0398 | +159 % |
| 1.0 | Sonic | 7,800.2 | 0.1100 | 6,489.7 | 0.0915 | -17 % |
| 2.0 | Supersonic | 27,374.7 | 0.0965 | 8,281.8 | 0.0292 | -70 % |

| M | Symmetric lift (N/m) | Lift / drag | Double-wedge lift (N/m) | Lift / drag |
|:---:|---:|---:|---:|---:|
| 0.3 | -0.009 | 0.02 % | -0.863 | 1.75 % |
| 0.8 | +10.182 | 1.46 % | +14.358 | 0.79 % |
| 1.0 | -0.494 | 0.01 % | +42.915 | 0.66 % |
| 2.0 | +0.394 | 0.00 % | +53.034 | 0.64 % |

Both shapes are symmetric and sit at zero angle of attack, so the true lift is zero. The reported lift is below 2 % of the drag in every case, which is most likely numerical noise from mesh asymmetry (see [Section 6](#6-critical-assessment-limitations-and-next-steps)). Full numbers: [`results/force_coefficients.csv`](results/force_coefficients.csv).

| Drag force against Mach number | Drag coefficient against Mach number |
|:---:|:---:|
| ![Drag force](results/drag_force_vs_mach.png) | ![Drag coefficient](results/drag_coefficient_vs_mach.png) |

Reading these two plots together is the most useful insight in the project. Raw force grows with dynamic pressure, which scales with M². For the symmetric airfoil the force rises 3.5 times between M = 1 and M = 2, yet its Cd actually falls from 0.110 to 0.097. Only the coefficient tells you what the *shape* is doing. The coefficient view also shows that both airfoils peak in Cd at M = 1.0, where the shocks are strongest relative to the dynamic pressure.

### 5.2 Contours

Each panel has its own colour scale, so compare patterns and not colours across panels.

**Velocity**

![Velocity comparison](images/composites/velocity_comparison.png)

**Pressure**

![Pressure comparison](images/composites/pressure_comparison.png)

**Temperature**

![Temperature comparison](images/composites/temperature_comparison.png)

Speed rises sharply over the surface as M∞ grows. At M = 2 the double-wedge flow accelerates through expansion fans at its shoulder. Temperature follows pressure: hottest at the stagnation point and behind shocks, coolest in the expansion regions. Compression through a shock heats the air, expansion cools it.

### 5.3 Shock waves by regime

| M | Symmetric airfoil | Double-wedge airfoil |
|:---:|---|---|
| 0.3 | None. Smooth flow, stagnation point at the nose | None. Smooth flow |
| 0.8 | A supersonic pocket near maximum thickness ends in weak normal shocks on both surfaces | Flow accelerates sharply around the mid-chord shoulder, strong normal shocks stand just behind it on both surfaces |
| 1.0 | Shocks move back to the trailing edge in a fishtail pattern, a weak disturbance spreads upstream of the nose | Oblique shocks at the trailing edge, expansion at the shoulder accelerates flow over the rear faces |
| 2.0 | Detached, curved bow shock ahead of the nose | Attached oblique shocks at the leading edge, Prandtl-Meyer expansion fans at the shoulder, oblique shocks at the trailing edge |

**Why the winner changes with Mach number**

* **M = 0.8.** Nothing in the free stream is supersonic, but the flow over the surface speeds up until it becomes locally supersonic and then shocks back down. The rounded airfoil accelerates the flow gently, so its shocks are weak. The wedge accelerates the flow abruptly at the shoulder, so its shocks are strong. That is why the wedge has 2.6 times the drag.
* **M = 1.0.** The shock system moves from the surface to the trailing edge, and drag rises by an order of magnitude compared with M = 0.8 for the symmetric airfoil.
* **M = 2.0.** A rounded nose cannot turn a supersonic stream gradually, so a curved bow shock stands ahead of it. Behind its near-normal part the flow is subsonic and very hot at the nose, and a normal shock costs far more total pressure than an oblique one. The wedge keeps its shocks attached and oblique, which is why its drag is 70 % lower.

### 5.4 Convergence

| Residual history, double-wedge, M = 0.3 | Drag and lift history, double-wedge, M = 1.0 |
|:---:|:---:|
| ![Residuals](images/convergence/residuals_wedge_m03.png) | ![Force history](results/wedge_M1.0_force_history.png) |

* **Residuals (M = 0.3, 1000 iterations).** Velocity residuals fall to about 10⁻⁹ and energy to about 10⁻⁷. Continuity and k level off near 10⁻⁵ after about 600 iterations, and omega keeps oscillating near 10⁻⁴, a common sign of a steady solver working on a flow with a slightly unsteady wake. The solution has stopped changing even though not every equation reached the 10⁻⁶ target.
* **Forces (M = 1.0, 2000 iterations).** Drag is steady to within ±0.05 N/m on 6,490 N/m over the last 200 iterations. Lift still wobbles by about ±1.4 N/m around 44 N/m, so the reported lift is one snapshot of a small oscillation. Both force histories are in `workbench_project/.../Fluent/`.

### 5.5 Sanity check against theory

For the double wedge at M = 2 and zero incidence, classical theory can be compared with Fluent directly (`results/ackeret_check.txt`, produced by `scripts/analyze_results.py`):

| Quantity | Theory | Notes |
|---|---:|---|
| Attached oblique shock angle | 35.0 degrees | Weak solution, facet half angle 5.71 degrees |
| Mach number behind the shock / after expansion | 1.80 / 2.21 | |
| Front facet pressure p / p∞ | 1.366 (about 138 kPa) | Compare with the pressure contour |
| Rear facet pressure p / p∞ | 0.717 (about 73 kPa) | After the Prandtl-Meyer expansion |
| Wave drag Cd, Ackeret linear theory | 0.0231 | 4 (t/c)² / √(M² − 1) |
| Wave drag Cd, shock-expansion theory | 0.0232 | Exact for this geometry |
| Skin friction Cd, flat plate upper estimate | 0.0048 | Re = 4.4 × 10⁷, two faces |
| **Theory total** | **0.0280** | |
| **Fluent** | **0.0292** | about 4 % above theory |

That agreement is strong evidence that the pressure distribution on the wedge at M = 2 is right, even with a pressure-based solver. The same check cannot be made at M = 0.8 or 1.0, where linear theory fails. The theoretical shock angle of 35 degrees and the facet pressures are good targets to measure on your own contour plots.

### 5.6 Every case individually

Click a case to expand its four screenshots.

<details>
<summary><b>Symmetric airfoil, M = 0.3</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/symmetric/sym_m03_velocity.png" width="240"> | <img src="images/results/symmetric/sym_m03_pressure.png" width="240"> | <img src="images/results/symmetric/sym_m03_temperature.png" width="240"> | <img src="images/results/symmetric/sym_m03_force.png" width="240"> |

</details>

<details>
<summary><b>Symmetric airfoil, M = 0.8</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/symmetric/sym_m08_velocity.png" width="240"> | <img src="images/results/symmetric/sym_m08_pressure.png" width="240"> | <img src="images/results/symmetric/sym_m08_temperature.png" width="240"> | <img src="images/results/symmetric/sym_m08_force.png" width="240"> |

</details>

<details>
<summary><b>Symmetric airfoil, M = 1.0</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/symmetric/sym_m10_velocity.png" width="240"> | <img src="images/results/symmetric/sym_m10_pressure.png" width="240"> | <img src="images/results/symmetric/sym_m10_temperature.png" width="240"> | <img src="images/results/symmetric/sym_m10_force.png" width="240"> |

</details>

<details>
<summary><b>Symmetric airfoil, M = 2.0</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/symmetric/sym_m20_velocity.png" width="240"> | <img src="images/results/symmetric/sym_m20_pressure.png" width="240"> | <img src="images/results/symmetric/sym_m20_temperature.png" width="240"> | <img src="images/results/symmetric/sym_m20_force.png" width="240"> |

</details>

<details>
<summary><b>Double-wedge airfoil, M = 0.3</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/double_wedge/wedge_m03_velocity.png" width="240"> | <img src="images/results/double_wedge/wedge_m03_pressure.png" width="240"> | <img src="images/results/double_wedge/wedge_m03_temperature.png" width="240"> | <img src="images/results/double_wedge/wedge_m03_force.png" width="240"> |

</details>

<details>
<summary><b>Double-wedge airfoil, M = 0.8</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/double_wedge/wedge_m08_velocity.png" width="240"> | <img src="images/results/double_wedge/wedge_m08_pressure.png" width="240"> | <img src="images/results/double_wedge/wedge_m08_temperature.png" width="240"> | <img src="images/results/double_wedge/wedge_m08_force.png" width="240"> |

</details>

<details>
<summary><b>Double-wedge airfoil, M = 1.0</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/double_wedge/wedge_m10_velocity.png" width="240"> | <img src="images/results/double_wedge/wedge_m10_pressure.png" width="240"> | <img src="images/results/double_wedge/wedge_m10_temperature.png" width="240"> | <img src="images/results/double_wedge/wedge_m10_force.png" width="240"> |

</details>

<details>
<summary><b>Double-wedge airfoil, M = 2.0</b></summary>

| Velocity | Pressure | Temperature | Force report |
|:---:|:---:|:---:|:---:|
| <img src="images/results/double_wedge/wedge_m20_velocity.png" width="240"> | <img src="images/results/double_wedge/wedge_m20_pressure.png" width="240"> | <img src="images/results/double_wedge/wedge_m20_temperature.png" width="240"> | <img src="images/results/double_wedge/wedge_m20_force.png" width="240"> |

</details>


---

## 6. Critical assessment: limitations and next steps

This section is deliberately candid. The results are internally consistent and the M = 2 wedge case checks out against theory, but several choices limit how far the *comparison between airfoils* can be pushed. Each point comes with a concrete fix.

1. **The two meshes are not comparable.** The symmetric airfoil has 9,800 quadrilateral cells and only 100 surface faces per side, while the double wedge has 113,932 cells and 3,932 surface faces. Differences in drag can come from resolution as well as shape, and a 9,800 cell mesh is thin for resolving a bow shock at M = 2. *Fix:* use the same domain size and a similar cell budget for both, then run three refinement levels and report the grid convergence of Cd.
2. **The double-wedge far field is close.** The outer boundary lies only 6 chords above and below and 6.6 chords upstream. At M = 0.3 and 0.8 a nearby pressure far-field boundary can visibly change forces. *Fix:* extend to 20 chords or more for subsonic and transonic cases.
3. **Solver choice for shocks.** A pressure-based solver can run supersonic flow, but a density-based coupled solver with a Roe or AUSM flux and second-order discretisation is the usual choice when shocks matter. *Fix:* repeat M = 0.8, 1.0 and 2.0 with the density-based solver and compare Cd.
4. **Raw forces hide the physics.** Forces scale with q∞, which grows 4 times from M = 1 to M = 2. Coefficients (provided here in Section 5.1) are the fair comparison, and the presentation should lead with them.
5. **Non-zero lift.** Zero lift is expected for both shapes. The residual lift (up to about 1.7 % of drag) most likely comes from mesh asymmetry, especially the unstructured wedge mesh. It can also be physical: symmetric airfoils at transonic speeds are known to be able to develop asymmetric shock positions. *Fix:* use a mirrored, symmetric mesh and see whether lift disappears.
6. **Convergence evidence covers one case.** Only the M = 0.3 wedge residual plot is shown, and continuity, k and omega did not reach the 10⁻⁶ target there. *Fix:* include the force plateau of all eight cases, since forces are what the conclusions rest on.
7. **Shocks are hard to see.** The contours are drawn on the mesh with a separate colour scale per panel. *Fix:* use filled contours of Mach number and density gradient magnitude (a numerical schlieren) with one colour scale per row.
8. **Fluid model.** A constant cp of 1006 J/(kg K) is used while the stagnation temperature at M = 2 reaches 540 K, where real cp is a few percent higher. The effect is small, but a temperature dependent cp is easy to add.
9. **Near-wall resolution.** No y+ plots are included. A k-ω SST model with the selected wall treatment still needs a sensible first-cell height. *Fix:* plot wall y+ for the M = 2 cases, which are the most demanding.
10. **Stored data.** Only one of the eight solutions is saved as case and data files. *Fix:* save a `.cas.h5` and `.dat.h5` pair for each case so every contour can be regenerated.

---

## 7. How to reproduce

### 7.1 Open the saved double-wedge M = 1.0 solution

1. Install **ANSYS Fluent 2023 R2** or newer.
2. Start Fluent in **2D** (the saved case was run in single precision), then use *File > Read > Case* and choose `workbench_project/Mesh2/Mesh2_files/dp0/FFF/Fluent/FFF-2.cas.h5`. Next use *File > Read > Data* and choose `FFF-2-02000.dat.h5` from the same folder. The names differ, so Fluent will not load the data automatically.
3. The project can also be opened through Workbench with `workbench_project/Mesh2/Mesh2.wbpj`. The geometry link inside it was created with an absolute path from the original machine, so if Workbench complains, replace the geometry with `geometry/Supersonic.scdoc` or simply use the `.cas.h5` route above.

### 7.2 Rebuild any of the eight cases

1. Start Fluent (2D, single or double precision) and read `mesh/airfoil.msh` or `mesh/DobuleWedge.msh`.
2. Check the mesh (*General > Check*, *Report Quality*) and confirm the units are metres.
3. Apply the settings in the table of [Section 4.4](#44-fluent-setup).
4. In the far-field dialog click the Mach number drop-down, choose *New Input Parameter*, name it `MachNo` and set the value to 0.3, 0.8, 1.0 or 2.0.
5. Create the `fx` and `fy` report definitions on the airfoil wall zone(s).
6. Initialise and run until the force histories are flat.
7. Create the contour plots and record the force report.

### 7.3 Run the analysis scripts

```bash
pip install -r scripts/requirements.txt
python scripts/analyze_results.py      # coefficients, plots, theory check  ->  results/
python scripts/make_composites.py      # comparison figures                 ->  images/composites/
python scripts/mesh_stats.py           # mesh statistics from the .msh files
```

If you re-run any case, update `data/forces_summary.csv` and run `analyze_results.py` again. The reference values (`P_INF`, `GAMMA`, `CHORD`) sit at the top of that script.

---

## 8. Documents

| File | What it contains |
|---|---|
| [`docs/Report.pdf`](docs/Report.pdf) | LaTeX report with the meshes, the Fluent setup screenshots, contours and force reports for all eight cases |
| [`docs/Applied_Aero_Airfoil_Comparison.pptx`](docs/Applied_Aero_Airfoil_Comparison.pptx) | 16 slide presentation: setup, convergence, force comparison, contour grids, shock analysis and conclusions |

---

## 9. Team and credits

* **Course:** SYSE 822 Applied Aerodynamics
* **Group 4:** Hafsa B., Asad S. and Malik Saif Ullah
* **Submitted to:** Dr. Ammar Mushtaq
* **Date:** December 2026

Malik Saif Ullah: [LinkedIn](https://www.linkedin.com/in/maliksaifullah-wali) | [Portfolio](https://sites.google.com/view/malik-saif-ullah/home)

**References for the methods used**

* Menter, F. R. (1994). Two-equation eddy-viscosity turbulence models for engineering applications. *AIAA Journal*, 32(8), 1598 to 1605.
* Anderson, J. D. *Fundamentals of Aerodynamics* and *Modern Compressible Flow*. McGraw-Hill. (Oblique shocks, Prandtl-Meyer expansion, shock-expansion and Ackeret theory.)

This is an educational coursework project. If you reuse figures or data, please credit the authors.
