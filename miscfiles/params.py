# Macroscopic Jet Parameters
gamma_0 = 200.0         # Core Lorentz factor
theta_c = 0.056         # Core opening angle (rad)
theta_obs = 0.1         # Observer viewing angle (rad)

# Cosmological Parameters
#redshift = 0.01
d_L_cm = 1.24e26        # Luminosity distance in cm (~40 Mpc)

# KATU Microphysics Parameters
plasma_density = 1e-26
magnetic_field = 0.1

DEFAULT_PARAMS = {
    'M_ej': 0.01,              # Ejecta mass in Solar Masses
    'v_0_c': 0.1,              # Velocity as a fraction of c
    'kappa': 1.0,              # Opacity in cm^2/g
    'Y_e': 0.2,                # Electron fraction
    'beta': 3.0,               # Power law index
    'R_0': 100.0 * 1e3,        # Initial radius in meters
    'M_n_frac': 0.01,          # Fraction of mass that is free neutrons
    't_min_days': 1e-6,        # Simulation start time in days
    'timescale_days': 100,     # Simulation end time in days
    'N_steps': 100,           # Number of time steps
    'N_shells': 100            # Number of velocity shells
}
