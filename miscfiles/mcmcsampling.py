import numpy as np
import matplotlib.pyplot as plt
import scipy.constants
import pandas as pd
import pymultinest
import os
#from scipy import stats
#from scipy.optimize import curve_fit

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

from kilonovae.kilonova2 import run_simulation


def prior(cube, ndim, nparams):
    #  ejecta mass: log-distro in solar masses
    cube[0] = 10.0 ** (-4.0 + 1.0 * cube[0])

    # initial velocity v_0_c : uniform
    cube[1] = 0.05 + 0.25 * cube[1]

    # kappa : log-distro 0.1 - 10
    cube[2] = 10.0 ** (-1.0 + 2.0 * cube[2])

    # systematic uncertainty or sigma_sys : uniform 0 - 2 mag (CHANGE LATER TO REFINE)!!!!!!!!
    cube[3] = 2.0 * cube[3]

    # flat magnitude correction as mu : uniform -5 - +5 mag
    cube[4] = -5.0 + 10.0 * cube[4]









def loglike(cube, ndim, nparams):
    M_ej, v_0_c, kappa, sigma_sys,mu = cube[0], cube[1], cube[2], cube[3], cube[4]
    params = DEFAULT_PARAMS.copy()
    params['M_ej'] = M_ej
    params['v_0_c'] = v_0_c
    params['kappa'] = kappa

    try:
        #was bands needed
        bands_to_fit = list(obs_data.keys())
        model_days, model_mags_dict = run_simulation(params, bands_to_fit=bands_to_fit)
    except Exception:
        return -np.inf

    '''
    model_days = np.asarray(model_days)
    if model_days.ndim != 1 or model_days.size < 2 or np.any(np.diff(model_days) <= 0):
        return -np.inf
    '''

    logL = 0.0
    used_points = 0

    for band, data in obs_data.items():
        if band not in model_mags_dict:
            continue

        obs_t = data['times']
        obs_m = data['mags']
        obs_e = data['errors']
        used_points += obs_t.size


        # Reject if obs times outside model time coverage (avoid np.interp clamping)
        if obs_t.min() < model_days.min() or obs_t.max() > model_days.max():
            return -np.inf

        model_m = np.interp(obs_t, model_days, np.asarray(model_mags_dict[band])) + mu

        var = obs_e**2 + sigma_sys**2
        if np.any(var <= 0):
            return -np.inf

        resid2 = (obs_m - model_m)**2
        logL += -0.5 * np.sum(resid2 / var + np.log(2.0 * np.pi * var))
    if used_points == 0:
        return -np.inf

    return float(logL)






EXTINCTION = {
    'u': 0.42, 'g': 0.33, 'r': 0.22, 'i': 0.16, 'z': 0.12, 'Y': 0.11,
    'H': 0.06, 'Ks': 0.04
}

MJD0 = 57982.528  # merger MJD time since merger basically


decam_df = pd.read_csv("../../../observed_data/kn_data/decam_photometry.csv")
gemini_df  = pd.read_csv("../../../observed_data/kn_data/gemini_photometry.csv")

gemini_df['dzpt'] = 0.0

df = pd.concat([decam_df, gemini_df], ignore_index=True)

df["t_days"] = df["mjd"] - MJD0

# extinction correction
df["A_band"] = df["band"].map(EXTINCTION)
unknown = df.loc[df["A_band"].isna(), "band"].unique()
if len(unknown) > 0:
    #was sorted
    raise ValueError(f"Unknown band(s) with no extinction value: {unknown.tolist()}")

df["mag_corr"] = df["mag"] - df["A_band"]

# per-point known error (random + zeropoint systematic)
df["err_known"] = np.sqrt(df["dmag"]**2 + df["dzpt"]**2)

# cleanup
df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=["t_days", "band", "mag_corr", "err_known"])
df = df[df["t_days"] >= 0].copy()

obs_data = {}
for band, g in df.groupby("band"):
    g = g.sort_values("t_days")
    obs_data[band] = {
        "times": g["t_days"].to_numpy(),
        "mags": g["mag_corr"].to_numpy(),
        "errors": g["err_known"].to_numpy()
    }




'''
print("Data bands:", sorted(obs_data.keys()))
test_days, test_dict = run_simulation(DEFAULT_PARAMS, bands_to_fit=sorted(obs_data.keys()))
print("Model bands:", sorted(test_dict.keys()))
print("Model time range:", float(np.min(test_days)), "to", float(np.max(test_days)))
print("Data time range:", float(df["t_days"].min()), "to", float(df["t_days"].max()))
'''



# make sure the output directory exists
output_dir = "out_mcmc/"
os.makedirs(output_dir, exist_ok=True)





pymultinest.run(
    LogLikelihood=loglike,
    Prior=prior,
    n_dims=5,  # free parameters, rn M, v, kappa, sigma_sys and mu which is distance, note tHEES down
    n_live_points=100,  # Number of walkers
    outputfiles_basename=os.path.join(output_dir, 'kilonova_fit_'),
    resume=False,  # Set to True if restarting a stopped run
    verbose=True,  # Prints progress to the terminal
)

print("Results saved to", output_dir)


