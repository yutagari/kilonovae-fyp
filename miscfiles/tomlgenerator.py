import numpy as np
import subprocess
import pandas as pd
import scipy.constants
from kilonovae.kilonova2 import run_simulation
import os
#import sys
import io

import params
#import hashlib


def generate_katu_toml(L_KN, T_KN, filename="default.toml"):


    toml_string = f"""
[general]
density = 1e-22
magnetic_field = 0.1
eta = 1
cfe_ratio = 1
t_acc = 1e100

dt = 0.1
dt_max = 1e3
t_max = 1e5

tol = 1e-8  # stops when converges around changes of 1e-8 (steady state)

[volume]
shape = "sphere"
R = 1e16
h = 1e16


[electrons]
gamma_min = 1e1
gamma_max = 1e5
size      = 256

distribution_type = "broken_power_law"
break_point  = 1e4
first_slope  = 2.15
second_slope = 4.00

[protons]
gamma_min = 10
gamma_max = 1e5
size      = 256

distribution_type = "power_law"
slope = 2

[photons]
epsilon_min = 1e-12
epsilon_max = 1e5
size        = 160


[external_injection]
    luminosity = {1.0 if ((L_KN > 0)and(T_KN >0)) else 0.0}
    eta        = 1.0

    [external_injection.electrons]
    gamma_min = 1e1
    gamma_max = 1e5

    distribution_type = "broken_power_law"
    break_point  = 1e4
    first_slope  = 2.15
    second_slope = 4.00

    [external_injection.protons]
    gamma_min = 10
    gamma_max = 1e5

    distribution_type = "power_law"
    slope = 2

    
    [external_injection.photons]
    luminosity = {L_KN:.6e}
    
    epsilon_min = 1e-12
    epsilon_max = 1e5
    
    distribution_type = "black_body"
    temperature = {T_KN:.6e}
    
"""
    with open(filename, "w") as f:
        f.write(toml_string)


KATU_EXEC = "/Users/yusuftagari/Library/Mobile Documents/com~apple~CloudDocs/Notes/Final Year Project/katu/cmake-build-release/examples/example_simple"

KATU_DIR = "/Users/yusuftagari/Library/Mobile Documents/com~apple~CloudDocs/Notes/Final Year Project/katu/cmake-build-release"


def run_katu_with_kn_injection(kilonova_csv):


    kn_df = pd.read_csv(kilonova_csv)
    master_spectra =[]



    beta = np.sqrt(1 - 1/(params.gamma_0**2))



    for index, row in kn_df.iterrows():
        t_days = row['time_days']
        L_KN = row['L_bol']
        T_KN = row['T_eff']
        # Convert ke temps to katu electron rest mass units
        T_KN_NORM = (scipy.constants.k * T_KN) / (scipy.constants.m_e * scipy.constants.c ** 2)
        L_KN_ERG = L_KN * 1e7
        #L_KN_EFFECTIVE_ERG = L_KN_ERG * (1 - beta)


        #i removed effective erg here, dont forget it
        toml_name = f"config.toml"
        generate_katu_toml(L_KN_ERG, T_KN_NORM, filename=os.path.join(KATU_DIR, toml_name))
        #print(f"t_days={t_days:.3e}, L_KN={L_KN:.3e}, L_KN_ERG={L_KN_ERG:.3e}, T_KN={T_KN:.3e}, T_KN_NORM={T_KN_NORM:.3e}")
        result = subprocess.run(
            [KATU_EXEC, toml_name],
            capture_output=True,
            text=True,
            cwd=KATU_DIR
        )

        print(f"{index} Running Katu...")

        if result.returncode != 0:
            print(f"KATU crashed with error code {result.returncode} output:")
            print("--- STDERR ---")
            print(result.stderr)
            print("--- STDOUT ---")
            print(result.stdout)
            continue


        #print(hashlib.md5(result.stdout.encode()).hexdigest())

        #print(result.stdout)
        df_step = pd.read_csv(io.StringIO(result.stdout),
                              sep=r'\s+',
                              names=['epsilon', 'population'])
        df_step['time_days'] = t_days
        master_spectra.append(df_step)

    master_df = pd.concat(master_spectra, ignore_index=True)
    master_df.to_csv("../csvs/katu_spectra_evolution_injection.csv", index=False)




def run_katu_without_kn_injection():
    generate_katu_toml(0, 0, filename=os.path.join(KATU_DIR, "config.toml"))

    result = subprocess.run(
        [KATU_EXEC, "config.toml"],
        capture_output=True,
        text=True,
        cwd=KATU_DIR
    )


    print("Running Katu...")

    if result.returncode != 0:
        print(f"KATU crashed with error code {result.returncode} output:")
        print("--- STDERR ---")
        print(result.stderr)
        print("--- STDOUT ---")
        print(result.stdout)
        return None

    #print(result.stdout)
    df_step = pd.read_csv(io.StringIO(result.stdout),
                          sep=r'\s+',
                          names=['epsilon', 'population'])


    df_step.to_csv("../csvs/katu_spectra_evolution_without_injection.csv", index=False)



if __name__ == "__main__":
    run_simulation(params.DEFAULT_PARAMS,bookkeeping=True)
    run_katu_with_kn_injection("kilonova_output.csv")
    run_katu_without_kn_injection()