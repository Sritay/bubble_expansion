import os
import pandas as pd
import numpy as np

# ------------------------- Constants -------------------------
AVOGADRO = 6.02214076e23
kB = 1.380649e-23  # J/K
R_GAS = 8.314462618 # J/(mol K)

# Ammonia Properties at 293.15 K
MOLAR_MASS_NH3 = 17.031e-3  # kg/mol
MOLAR_MASS_H2  = 2.016e-3   # kg/mol

# Saturation Pressure of Bulk Ammonia at 293.15 K (0.8575 MPa)
P_SAT_BULK_PA = 0.8575e6 

# Surface Tension of Ammonia at 293.15 K (~0.021 N/m)
SIGMA_NH3 = 0.021 

# ------------------------- I/O Helpers -------------------------
def read_nist_data(file_path: str) -> pd.DataFrame:
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"NIST data file not found: {file_path}")
    return pd.read_csv(file_path, sep='\t')

def parse_input(file_path: str):
    """
    Parses input_20.txt for atom counts.
    Assumes: 
      - 'Nitrogen atoms' count -> Total Ammonia molecules
      - 'Hydrogen atoms' count -> Total Hydrogen molecules (H2)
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
                cases.append((current_dir, n_atoms, h_atoms / 2.0))
    return cases

# ------------------------- Physics Engine -------------------------
def get_liquid_nh3_density(df: pd.DataFrame, T_K: float, P_MPa: float) -> float:
    """
    Look up liquid ammonia density (kg/m3). 
    Uses linear interpolation from the NIST table provided.
    """
    df_t = df[df['Temperature (K)'] == T_K]
    if df_t.empty:
        # Fallback to standard value if table lookup fails for T
        return 610.5 
    
    # Interpolate density vs Pressure
    return np.interp(P_MPa, df_t['Pressure (MPa)'], df_t['Density (kg/m3)'])

def solve_system(nh3_total, h2_total, nh3_df, T_sys, P_sys_Pa):
    """
    Iteratively solves for the equilibrium state of the droplet + gas.
    
    Logic:
    1. Guess droplet radius (r).
    2. Calc Kelvin Pressure P_sat(r).
    3. Calc H2 Partial Pressure P_H2 = P_sys - P_sat(r).
    4. Calc Gas Volume required to hold H2 at P_H2 (Ideal Gas Law).
    5. Calc NH3 vapor count required to fill Gas Volume at P_sat(r).
    6. Remaining NH3 is liquid -> Calc new Liquid Volume -> New r.
    7. Repeat until r converges.
    """
    
    # 1. Get Liquid Density (assume liquid is at P_sys approx)
    rho_liq = get_liquid_nh3_density(nh3_df, T_sys, P_sys_Pa/1e6)
    vol_per_molecule_liq = MOLAR_MASS_NH3 / (rho_liq * AVOGADRO)
    
    # Initial Guess: 90% of ammonia is liquid
    n_liq = nh3_total * 0.9
    
    # Iteration Parameters
    max_iter = 50
    tolerance = 1e-4 # relative tolerance
    
    results = {}
    
    for i in range(max_iter):
        # A. Calculate Droplet Geometry
        if n_liq <= 0:
            return {"status": "Evaporated", "V_total": np.inf}
            
        V_liq = n_liq * vol_per_molecule_liq
        r = (3 * V_liq / (4 * np.pi))**(1/3)
        
        # B. Kelvin Equation (Modified Vapor Pressure)
        # Vm = M / rho
        Vm = MOLAR_MASS_NH3 / rho_liq
        kelvin_term = (2 * SIGMA_NH3 * Vm) / (R_GAS * T_sys * r)
        P_sat_r = P_SAT_BULK_PA * np.exp(kelvin_term)
        
        # C. Stability Check
        if P_sat_r >= P_sys_Pa:
            return {"status": "Unstable (Boiling)", "r_nm": r*1e9, "P_sat": P_sat_r}
            
        # D. Gas Phase Physics
        P_H2 = P_sys_Pa - P_sat_r
        
        # Calculate Gas Volume using Ideal Gas Law
        # (Ideal Gas is safer than extrapolating NIST tables to ~0.1 MPa)
        V_gas = (h2_total * kB * T_sys) / P_H2
        
        # E. Ammonia Partitioning
        # How many NH3 molecules are needed to saturate this V_gas at P_sat_r?
        n_gas_nh3 = (P_sat_r * V_gas) / (kB * T_sys)
        
        # F. Update Liquid Count
        n_liq_new = nh3_total - n_gas_nh3
        
        # Check Convergence
        if abs(n_liq_new - n_liq) < (tolerance * nh3_total):
            # Converged
            V_total = V_liq + V_gas
            side_nm = (V_total**(1/3)) * 1e9
            return {
                "status": "Stable",
                "r_nm": r * 1e9,
                "Cube side (nm)": side_nm,
                "V_total (m3)": V_total,
                "V_liq (m3)": V_liq,
                "V_gas (m3)": V_gas,
                "P_H2 (MPa)": P_H2 / 1e6,
                "P_NH3 (MPa)": P_sat_r / 1e6,
                "NH3_liq_frac": n_liq_new / nh3_total
            }
        
        # Relax / Update
        n_liq = 0.5 * n_liq + 0.5 * n_liq_new # Damping to prevent oscillation

    return {"status": "Did not converge"}

# ------------------------- Main Execution -------------------------
if __name__ == '__main__':
    # Load Data
    try:
        nh3_df = read_nist_data('ammonia_nist.txt')
        cases  = parse_input('input_20.txt')
    except FileNotFoundError as e:
        print(e)
        exit()

    print(f"{'Case':<15} {'Status':<15} {'Cube Side':<15} {'Droplet r':<15} {'P_H2 (MPa)':<15}")
    print("-" * 80)

    for case_name, nh3_count, h2_count in cases:
        res = solve_system(nh3_count, h2_count, nh3_df, T_sys=293.15, P_sys_Pa=1.0e6)
        
        if res['status'] == 'Stable':
            print(f"{case_name:<15} {res['status']:<15} {res['Cube side (nm)']:<15.4f} {res['r_nm']:<15.4f} {res['P_H2 (MPa)']:<15.4f}")
        else:
            print(f"{case_name:<15} {res['status']:<15} {'--':<15} {'--':<15} {'--':<15}")
