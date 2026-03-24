import numpy as np
'''
def get_grb_shell_state(t_obs_days, gamma_0=200, theta_obs=0.0):
    """
    Calculates the macroscopic state of the GRB shell at a given observer time.
    """
    # Convert time to seconds
    t_obs_sec = t_obs_days * 86400
    c = 2.9979e10  # cm/s

    # 1. Radius (Approximation for a highly relativistic shell R ~ 2 * gamma^2 * c * t_obs)
    R_sh = 2 * (gamma_0 ** 2) * c * t_obs_sec

    # 2. Comoving Shell Width (h for Katu's disk shape)
    # The lab frame width is R / 4*gamma^2.
    # In the comoving frame, it is multiplied by gamma.
    h_comoving = R_sh / (4 * gamma_0)

    # 3. Doppler Factor (delta)
    # How much the light is boosted towards the observer
    beta = np.sqrt(1 - 1 / (gamma_0 ** 2))
    delta = 1 / (gamma_0 * (1 - beta * np.cos(theta_obs)))

    # 4. Magnetic Field (Simplified placeholder - you will upgrade this later)
    # Assuming B drops as the shell expands
    B_field = 0.1 * (1e16 / R_sh)

    return R_sh, h_comoving, B_field, delta


def apply_doppler_boost(epsilon_comoving, flux_comoving, delta, redshift=0.0):
    """
    Transforms Katu's comoving output to the observer frame.
    """
    # Shift the photon energy (frequency)
    # E_obs = E_comoving * delta / (1 + z)
    epsilon_obs = epsilon_comoving * delta / (1 + redshift)

    # Boost the flux
    # Flux scales roughly with delta^3 for a steady blob
    flux_obs = flux_comoving * (delta ** 3) / (1 + redshift)

    return epsilon_obs, flux_obs


import pandas as pd
import subprocess

# 1. Load your 1D Kilonova output
kn_data = pd.read_csv("kilonova_output.csv")  # Assuming columns: time_days, L_bol, T_eff

vhe_lightcurve = []

# 2. Loop through the snapshots
for index, row in kn_data.iterrows():
    t_days = row['time_days']
    L_KN = row['L_bol']
    T_KN = row['T_eff']

    # Get GRB shell properties for this time
    R_sh, h_comoving, B_field, delta = get_grb_shell_state(t_days)

    # Generate the TOML file (using the function we discussed in previous turns)
    # Remember to set [volume] shape = "disk" and h = h_comoving
    generate_katu_toml(h_comoving, B_field, L_KN, T_KN)

    # Run the compiled Release build of Katu
    print(f"Running Katu for t = {t_days} days...")
    result = subprocess.run(["./example_simple", "default.toml"], capture_output=True, text=True)

    # Extract comoving data from Katu's stdout (You will write this parser next)
    eps_comoving, flux_comoving = parse_katu_output(result.stdout)

    # Apply Doppler boosting to get the telescope view
    eps_obs, flux_obs = apply_doppler_boost(eps_comoving, flux_comoving, delta)

    # Save the 100 GeV or 1 TeV flux point for your final light curve
'''