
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


# KATU paths
KATU_EXEC = (
    "/Users/yusuftagari/Library/Mobile Documents/"
    "com~apple~CloudDocs/Notes/Final Year Project/"
    "katu/cmake-build-release/examples/example_simple"
)
KATU_DIR = (
    "/Users/yusuftagari/Library/Mobile Documents/"
    "com~apple~CloudDocs/Notes/Final Year Project/"
    "katu/cmake-build-release"
)

# Default GRB parameters




GRB_DEFAULT_PARAMS = {
    'E_iso'   : 1e52,   # isotropic-equivalent energy [erg]
    'n_ext'   : 1e-3,   # ISM number density [cm^-3]
    'eps_e'   : 0.1,    # fraction of internal energy to electrons
    'eps_B'   : 0.01,   # fraction of internal energy to B field
    'p'       : 2.15,   # electron power-law index
    'eta_acc' : 1.0,    # acceleration efficiency (Eq 16 Hope et al)
    'k'       : 0,      # density profile: 0 = ISM, 2 = wind
}

#Default KN paramters
KILONOVA_DEFAULT_PARAMS = {
    'M_ej': 0.01,              # Ejecta mass in Solar Masses
    'v_0_c': 0.1,              # Velocity as a fraction of c
    'kappa': 1.0,              # Opacity in cm^2/g
    'Y_e': 0.2,                # Electron fraction
    'beta': 3.0,               # Power law index
    'R_0': 100.0 * 1e3,        # Initial radius in meters
    'M_n_frac': 0.01,          # Fraction of ejecta mass that is free neutrons
    't_min_days': 1e-6,        # Simulation start time in days
    'timescale_days': 100,     # Simulation end time in days
    'N_steps': 100,           # Number of time steps
    'N_shells': 100            # Number of velocity shells
}


#Band values
bands = {
    'U':  {'lambda':0.36e-6, 'fwhm':0.15,'color':'magenta'},
    'B':  {'lambda':0.44e-6, 'fwhm':0.22},
    'G': {'lambda': 0.46e-6, 'fwhm': 0.28},
    'V':  {'lambda':0.55e-6, 'fwhm':0.16,'color':'lime'},
    'R':  {'lambda':0.64e-6, 'fwhm':0.23,'color':'red'},
    'I':  {'lambda':0.79e-6, 'fwhm':0.19,'color':'sienna'},
    'Z': {'lambda': 0.9e-6, 'fwhm': 0.17},
    'Y': {'lambda': 1.02e-6, 'fwhm': 0.12},
    'J':  {'lambda':1.26e-6, 'fwhm':0.16,'color':'maroon'},
    'H':  {'lambda':1.60e-6, 'fwhm':0.23},
    'K':  {'lambda':2.22e-6, 'fwhm':0.23,'color':'black'}
    }

#different sources of data have different band names that match the same wavelengths
band_alias = {
    # Lowercase optical - uppercase canonical
    'u': 'U',
    'g': 'G',
    'r': 'R',
    'i': 'I',
    'z': 'Z',
    # Already matching
    'U': 'U',
    'B': 'B',
    'G': 'G',
    'V': 'V',
    'R': 'R',
    'I': 'I',
    'Z': 'Z',
    'Y': 'Y',
    'J': 'J',
    'H': 'H',
    'K': 'K',
    # Near-IR variants
    'Ks': 'K',
    'KS': 'K',
    'k': 'K',
}

