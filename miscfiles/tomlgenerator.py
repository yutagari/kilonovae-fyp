import numpy as np
import subprocess
import scipy.constants 

def generate_katu_toml(R_shell, B_field, L_KN, T_KN_kelvin, filename="default.toml"):
    """
    Generates the default.toml file for a specific time snapshot.
    """
    # Convert ke temps to katu electron rest mass units
    T_norm = (scipy.constants.k * T_KN_kelvin) / (scipy.constants.m_e * scipy.constants.c**2)
    
    toml_string = f"""
[general]
density = 1e-22
magnetic_field = {B_field}
eta = 1
cfe_ratio = 1
t_acc = 1e100
dt = 0.1
dt_max = 1e3
t_max = 1e5
tol = 1e-8  # Forces Katu to stop when steady-state is reached

[volume]
shape = "sphere"
R = {R_shell}

[electrons]
gamma_min = 1e1
gamma_max = 1e5
size      = 256
distribution_type = "broken_power_law"
break_point  = 1e4
first_slope  = 2.15
second_slope = 4.00

[photons]
epsilon_min = 1e-12
epsilon_max = 1e5
size        = 160

[external_injection.photons]
luminosity = {L_KN}
epsilon_min = 1e-12
epsilon_max = 1e5
distribution_type = "black_body"
temperature = {T_norm}
"""
    with open(filename, "w") as f:
        f.write(toml_string)