# Jupyter Notebook Adaptation (single-cell friendly)
# --------------------------------------------------
# Purpose:
# - Read NIST property tables for NH3 and H2 (tab-delimited)
# - Parse an input file listing per-directory atom counts
# - Convert counts to NH3 and H2 molecule counts (1 N -> 1 NH3, 2 H -> 1 H2)
# - Compute volumes using species-specific pressures:
#       NH3 at system_pressure
#       H2  at max(system_pressure - ammonia_vapour_pressure, tiny_positive)
#
# Units:
# - Pressure inputs/columns in MPa
# - Temperature inputs/columns in K
# - Specific volume column is "Volume (m3/kg)"
# - Outputs in m^3; cube side reported in nm

import os
import pandas as pd
import numpy as np

# ------------------------- Constants -------------------------
AVOGADRO = 6.02214076e23  # molecules per mol

# Molecular weights in g/mol
MOLECULAR_WEIGHTS = {
    'NH3': 17.031,   # g/mol
    'H2':  2.01588,  # g/mol
}

# ------------------------- I/O Helpers -------------------------
def read_nist_data(file_path: str) -> pd.DataFrame:
    """Read tab-delimited NIST data file into a DataFrame."""
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"NIST data file not found: {file_path}")
    df = pd.read_csv(file_path, sep='\t')
    return df


def parse_input(file_path: str):
    """
    Parse input file with blocks like:
      Directory 0.11/:
        Nitrogen atoms: 155991
        Hydrogen atoms: 34052

    Returns a list of tuples: (dir_name, nh3_molecules, h2_molecules)
    Conversion rules:
      - 1 N atom -> 1 NH3 molecule (stoichiometric assumption)
      - 2 H atoms -> 1 H2 molecule
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Input file not found: {file_path}")

    cases = []
    with open(file_path, 'r', encoding='utf-8') as f:
        current_dir = None
        n_atoms = None
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.endswith(':') and 'atoms' not in line:
                current_dir = line.rstrip(':')
            elif line.startswith('Nitrogen atoms'):
                n_atoms = int(line.split(':', 1)[1])
            elif line.startswith('Hydrogen atoms'):
                h_atoms = int(line.split(':', 1)[1])
                # convert: 1 N → 1 NH3, 2 H → 1 H2
                nh3 = n_atoms
                h2  = h_atoms / 2.0
                cases.append((current_dir, nh3, h2))
    return cases

# ------------------------- Thermo Helpers -------------------------
def get_volume_per_mass(df: pd.DataFrame, temperature: float, pressure: float) -> float:
    """
    Interpolate/extrapolate specific volume (m³/kg) at given T (K) and P (MPa)
    using rows at matching temperature and varying pressure.
    """
    for col in ('Temperature (K)', 'Pressure (MPa)', 'Volume (m3/kg)'):
        if col not in df.columns:
            raise KeyError(f"Missing column '{col}' in NIST data")

    df_t = df[df['Temperature (K)'] == temperature].sort_values('Pressure (MPa)')
    if df_t.empty:
        raise ValueError(f"No data for temperature {temperature} K")

    pressures = df_t['Pressure (MPa)'].to_numpy()
    volumes   = df_t['Volume (m3/kg)'].to_numpy()

    if pressure < pressures[0]:
        # Linear extrapolation below range
        slope = (volumes[1] - volumes[0]) / (pressures[1] - pressures[0])
        return float(volumes[0] + slope * (pressure - pressures[0]))
    elif pressure > pressures[-1]:
        # Linear extrapolation above range
        slope = (volumes[-1] - volumes[-2]) / (pressures[-1] - pressures[-2])
        return float(volumes[-1] + slope * (pressure - pressures[-1]))
    else:
        # Interpolation within range
        return float(np.interp(pressure, pressures, volumes))


def calculate_species_volume(n_molecules: float,
                             species: str,
                             df_nist: pd.DataFrame,
                             temperature: float,
                             pressure_for_species: float) -> float:
    """
    Compute bulk volume (m³) for n_molecules of given species at temperature (K)
    and species-specific pressure (MPa).
    """
    if species not in MOLECULAR_WEIGHTS:
        raise KeyError(f"Unknown species '{species}' in MOLECULAR_WEIGHTS")

    mw_kg_per_mol = MOLECULAR_WEIGHTS[species] / 1000.0  # kg/mol
    moles = n_molecules / AVOGADRO
    mass_kg = moles * mw_kg_per_mol
    spec_vol = get_volume_per_mass(df_nist, temperature, pressure_for_species)  # m^3/kg
    return mass_kg * spec_vol  # m^3


def compute_volumes(nh3_df: pd.DataFrame,
                    h2_df: pd.DataFrame,
                    cases,
                    system_pressure: float,
                    temperature: float,
                    ammonia_vapour_pressure: float):
    """
    Calculate volumes per case with species-specific pressures:
      - NH3 at system_pressure (MPa)
      - H2  at max(system_pressure - ammonia_vapour_pressure, MIN_P) (MPa)
    """
    MIN_P = 1e-6  # MPa, to avoid zero/negative pressure
    h2_pressure = max(system_pressure - ammonia_vapour_pressure, MIN_P)

    results = {}
    for d, nh3, h2 in cases:
        vol_nh3 = calculate_species_volume(nh3, 'NH3', nh3_df, temperature, system_pressure)
        vol_h2  = calculate_species_volume(h2,  'H2',  h2_df,  temperature, h2_pressure)
        total   = vol_nh3 + vol_h2
        side_nm = (total ** (1/3.0)) * 1e9  # cube edge length from volume (m^3) → nm

        results[d] = {
            'NH3 count': nh3,
            'H2 count' : h2,
            'Vol NH3 (m³)': vol_nh3,
            'Vol H2  (m³)': vol_h2,
            'Total (m³)'  : total,
            'Cube side (nm)': side_nm
        }
    return results

# ------------------------- Parameters -------------------------
# Set your file paths & conditions here
nh3_nist_file = 'ammonia_nist.txt'        # tab-delimited NIST data for NH3
h2_nist_file  = 'hydrogen_nist_2.txt'     # tab-delimited NIST data for H2
input_file    = 'input_20.txt'            # text input as shown in your example

system_pressure = 1.0      # MPa
temperature     = 293.15   # K

# IMPORTANT: Provide ammonia vapour pressure at the SAME temperature (MPa)
# Replace this with your value/source. (No Antoine fit included here.)
ammonia_vapour_pressure = 0.86  # MPa  <-- EXAMPLE placeholder; set appropriately

# ------------------------- Execution -------------------------
if __name__ == '__main__':
    nh3_df = read_nist_data(nh3_nist_file)
    h2_df  = read_nist_data(h2_nist_file)

    cases = parse_input(input_file)
    results = compute_volumes(
        nh3_df, h2_df, cases,
        system_pressure=system_pressure,
        temperature=temperature,
        ammonia_vapour_pressure=ammonia_vapour_pressure
    )

    # Pretty print
    for d, res in results.items():
        print(f"\n{d}:")
        for k, v in res.items():
            if isinstance(v, (int, float)):
                unit = 'nm' if 'side' in k else 'm³' if ('Vol' in k or 'Total' in k) else ''
                # Molecule counts can be large; avoid scientific format for counts
                if 'count' in k:
                    print(f"  {k:<15}: {int(v)}")
                else:
                    print(f"  {k:<15}: {v:.6e} {unit}")
            else:
                print(f"  {k:<15}: {v}")
