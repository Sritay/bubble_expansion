# Ammonia Nanodroplet Equilibrium Solver

This project calculates the equilibrium volume and stability of a system containing a liquid ammonia nanodroplet surrounded by hydrogen gas at a fixed temperature and total pressure.

Unlike standard bulk calculations, this solver accounts for the **Kelvin Equation**, which describes how surface tension increases the vapor pressure of curved liquid interfaces (nanodroplets). This effect is critical at the nanoscale (radii < 10 nm) and significantly alters the partial pressure balance between the liquid and gas phases.

## The Physics

### 1. The "Forced Volume" Effect

In a system with a fixed total pressure ($P_{total} = 1 \text{ MPa}$), the gas phase volume is not arbitrary. It is mathematically forced by the partial pressure of the hydrogen gas ($P_{H2}$):

$$
P_{H2} = P_{total} - P_{sat, NH3}(r)
$$

$$
V_{gas} = \frac{N_{H2} k_B T}{P_{H2}}
$$

If the ammonia vapor pressure ($P_{sat, NH3}$) rises, the hydrogen partial pressure ($P_{H2}$) must drop to maintain equilibrium. This forces the gas volume to expand significantly.

### 2. The Kelvin Correction

For bulk liquids, saturation pressure is constant. For nanodroplets, it depends on the radius ($r$):

$$
P_{sat}(r) = P_{sat, bulk} \cdot \exp\left( \frac{2 \gamma V_m}{r R T} \right)
$$

* **Small** $r$ $\rightarrow$ High Vapor Pressure $\rightarrow$ Low $P_{H2}$ $\rightarrow$ **Large System Volume**.
* **Critical Stability:** If $P_{sat}(r) > P_{total}$, the droplet is unstable and will boil away completely.

## Improvements Over Original Script

1. **Iterative Solver:** The script uses a `solve_system` loop to find the radius where the droplet size, vapor pressure, and gas volume are self-consistent.

2. **Kelvin Equation:** Dynamically calculates vapor pressure based on droplet curvature.

3. **Low-Pressure Accuracy:** Replaces dangerous extrapolation of high-pressure NIST tables for Hydrogen with the Ideal Gas Law (which is highly accurate for H2 at $\sim 0.1 \text{ MPa}$).

4. **Stability Detection:** Automatically flags cases where the droplet is too small to exist at the given pressure.

## Requirements

* Python 3.x
* `pandas`
* `numpy`

## Input Files

The script expects the following files in the working directory:

1. **`input_20.txt`**: A text file containing blocks of atom counts.

   ```text
   Directory 0.11/:
     Nitrogen atoms: 155991
     Hydrogen atoms: 34052
   ```

2. **`ammonia_nist.txt`**: Tab-delimited NIST data for Ammonia (Temperature, Pressure, Density, etc.).

## Usage

Run the script from the command line:

```bash
python corrected_script.py
```

## Output Interpretation

The script prints a table with the following columns:

* **Case:** The directory identifier.
* **Status:** `Stable` or `Unstable`.
* **Cube Side (nm):** The edge length of a cube containing the total volume ($V_{liq} + V_{gas}$).
* **Droplet r (nm):** The radius of the liquid ammonia droplet.
* **P_H2 (MPa):** The partial pressure of the hydrogen gas.

**Example Output:**

```text
Case            Status          Cube Side       Droplet r       P_H2 (MPa)     
--------------------------------------------------------------------------------
Directory 0.11/ Stable          43.1025         5.2100          0.1254         
Directory 0.12/ Unstable (Boiling) --              --              --             
```
