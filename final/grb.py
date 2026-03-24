import numpy as np
import scipy.constants
import scipy.integrate
import scipy.optimize
import pandas as pd

import params


sigma_T = scipy.constants.physical_constants['Thomson cross section'][0]  # m^2



def ejecta_mass(E_iso, gamma_0):
    '''
    Returns the ejecta mass from the coasting phase energy condition.
    Assumes cold relativistic outflow before deceleration (Eq. 7, Hope+2025):
        E_iso = (gamma_0 - 1) * M_ej * c^2

    Args:
        E_iso (float): isotropic-equivalent energy [J]
        gamma_0 (float): initial bulk Lorentz factor

    Returns:
        float: ejecta mass M_ej [kg]
    '''
    return E_iso / ((gamma_0 - 1) * scipy.constants.c**2)


def swept_mass(R_sh, n_ext):
    '''
    Returns the swept-up ISM mass at radius R_sh, assuming constant density (k=0).

    Args:
        R_sh (float): shell radius [m]
        n_ext (float): ISM number density [m^-3]

    Returns:
        float: swept-up mass M_sw [kg]
    '''
    return (4.0 * np.pi / 3.0) * R_sh**3 * n_ext * scipy.constants.m_p


def gamma_from_energy(R_sh, E_iso, M_ej, n_ext):
    '''
    Solves for the bulk Lorentz factor gamma at a given radius R_sh
    using energy conservation (Eqs. 6-8, Hope+2025):
        E_iso = (gamma-1) M_ej c^2 + (beta^2/3)(4 gamma^2 - 1) M_sw c^2

    Solved numerically with Brent's method.

    Args:
        R_sh (float): shell radius [m]
        E_iso (float): isotropic-equivalent energy [J]
        M_ej (float): ejecta mass [kg]
        n_ext (float): ISM number density [m^-3]

    Returns:
        float: bulk Lorentz factor gamma (>= 1)
    '''
    M_sw = swept_mass(R_sh, n_ext)
    c2   = scipy.constants.c**2

    def residual(gamma):
        beta2 = 1.0 - 1.0 / gamma**2
        return ((gamma - 1) * M_ej + (beta2 / 3.0) * (4.0 * gamma**2 - 1) * M_sw) * c2 - E_iso

    try:
        gamma = scipy.optimize.brentq(residual, 1.0 + 1e-12, params.gamma_0 * 2.0, xtol=1e-8)
    except ValueError:
        # Swept mass negligible — still in coasting phase
        gamma = params.gamma_0

    return gamma


def shell_width(R_sh, gamma):
    '''
    Returns the shell width delta_R (Eq. 9, Hope+2025).

    Args:
        R_sh (float): shell radius [m]
        gamma (float): bulk Lorentz factor

    Returns:
        float: shell width delta_R [m]
    '''
    return R_sh / (12.0 * gamma**2)


def escape_timescale(R_sh, gamma):
    '''
    Returns the photon escape timescale tau_esc (Eq. 10, Hope+2025).

    Args:
        R_sh (float): shell radius [m]
        gamma (float): bulk Lorentz factor

    Returns:
        float: escape timescale tau_esc [s]
    '''
    delta_R = shell_width(R_sh, gamma)
    return np.pi * gamma * delta_R / (4.0 * scipy.constants.c)


def magnetic_field(gamma, n_ext, eps_B):
    '''
    Returns the post-shock magnetic field strength (Eq. 14, Hope+2025):
        B^2 / (2 mu_0) = eps_B * e_int

    Args:
        gamma (float): bulk Lorentz factor
        n_ext (float): ISM number density [m^-3]
        eps_B (float): fraction of internal energy in B field

    Returns:
        float: magnetic field B [T]
    '''
    rho_ext = n_ext * scipy.constants.m_p
    e_int   = 4.0 * gamma * (gamma - 1.0) * rho_ext * scipy.constants.c**2
    return np.sqrt(2.0 * scipy.constants.mu_0 * eps_B * e_int)


def gamma_min(gamma, n_ext, eps_e, p):
    '''
    Returns the minimum electron injection Lorentz factor (Eq. 15, Hope+2025).

    Args:
        gamma (float): bulk Lorentz factor
        n_ext (float): ISM number density [m^-3]
        eps_e (float): fraction of internal energy given to electrons
        p (float): electron power-law index

    Returns:
        float: minimum electron Lorentz factor
    '''
    rho_ext = n_ext * scipy.constants.m_p
    e_int   = 4.0 * gamma * (gamma - 1.0) * rho_ext * scipy.constants.c**2
    n_e     = 4.0 * gamma * n_ext
    return (p - 2.0) / (p - 1.0) * eps_e * e_int / (n_e * scipy.constants.m_e * scipy.constants.c**2)


def gamma_max(B, eta_acc=1.0):
    '''
    Returns the maximum electron Lorentz factor set by the synchrotron
    cut-off energy (Eq. 16, Hope+2025).

    The factor 90 is the SI equivalent of the paper's Gaussian CGS formula,
    arising from the unit conversion of charge (C -> statC) and B field (T -> Gauss).

    Args:
        B (float): magnetic field [T]
        eta_acc (float): acceleration efficiency, order unity

    Returns:
        float: maximum electron Lorentz factor
    '''
    return eta_acc * np.sqrt(90.0 * scipy.constants.e / (sigma_T * B))


def gamma_c(B, t_obs_s):
    '''
    Returns the cooling break Lorentz factor — electrons that cool
    within the observer time t_obs_s.

    Args:
        B (float): magnetic field [T]
        t_obs_s (float): observer time [s]

    Returns:
        float: cooling break Lorentz factor
    '''
    return (3.0 * scipy.constants.mu_0 * scipy.constants.m_e * scipy.constants.c) / (2.0 * sigma_T * B**2 * t_obs_s)


def evolve_shell(t_obs_days, grb_p=None):
    '''
    Integrates the GRB blastwave ODE and returns microphysical parameters
    at each requested observer-frame time (Hope & van Eerten 2025, sec 2.1.2).

    Only R_sh is integrated as the state variable. gamma is solved analytically
    from energy conservation at each step, avoiding a stiff coupled ODE system.

    ODE (observer frame, on-axis):
        dR_sh / dt_obs = c * beta / (1 - beta)

    Uses RK45 with adaptive step size — same order as the paper's RK4 but
    automatically handles the 8-decade timescale span from early to late afterglow.

    Input parameters follow the same convention as kilonova.py — natural
    astrophysical units in the params dict, converted to SI internally.

    Args:
        t_obs_days (array-like): observer-frame times [days]
        grb_p (dict): GRB parameters. Defaults to GRB_DEFAULT_PARAMS.
                      E_iso in erg, n_ext in cm^-3, all others dimensionless.

    Returns:
        pd.DataFrame: columns t_days, gamma, R_sh [m], B [T], rho [kg/m^3],
                      gamma_min, gamma_c, gamma_max, tau_esc [s]
    '''
    if grb_p is None:
        grb_p = params.GRB_DEFAULT_PARAMS.copy()

    # Convert to SI — same pattern as kilonova.py
    E_iso   = grb_p['E_iso'] * 1e-7        # erg -> J
    n_ext   = grb_p['n_ext'] * 1e6         # cm^-3 -> m^-3
    eps_e   = grb_p['eps_e']
    eps_B   = grb_p['eps_B']
    p       = grb_p['p']
    eta_acc = grb_p['eta_acc']

    M_ej  = ejecta_mass(E_iso, params.gamma_0)
    R_dec = (3.0 * M_ej / (4.0 * np.pi * n_ext * scipy.constants.m_p * params.gamma_0))**(1.0 / 3.0)
    R_0   = R_dec * 1e-4   # start well before deceleration

    def dRdt_obs(t_obs, state):
        R    = state[0]
        g    = gamma_from_energy(R, E_iso, M_ej, n_ext)
        beta = np.sqrt(1.0 - 1.0 / g**2)
        # on-axis: dt_obs = dt_lab * (1 - beta)  =>  dR/dt_obs = c*beta / (1 - beta)
        return [scipy.constants.c * beta / (1.0 - beta)]

    t_arr   = np.sort(np.asarray(t_obs_days, dtype=float)) * 86400.0
    t_start = max(t_arr[0] * 0.01, 1.0)
    t_end   = t_arr[-1] * 1.01

    sol = scipy.integrate.solve_ivp(
        dRdt_obs,
        t_span=(t_start, t_end),
        y0=[R_0],
        method='RK45',
        t_eval=t_arr,
        rtol=1e-6,
        atol=1e-6,
    )

    rows = []
    for i, t_s in enumerate(sol.t):
        R_sh = sol.y[0, i]
        g    = gamma_from_energy(R_sh, E_iso, M_ej, n_ext)
        B    = magnetic_field(g, n_ext, eps_B)
        rho  = 4.0 * g * n_ext * scipy.constants.m_p

        rows.append({
            't_days'   : t_s / 86400.0,
            'gamma'    : g,
            'R_sh'     : R_sh,
            'B'        : B,
            'rho'      : rho,
            'gamma_min': gamma_min(g, n_ext, eps_e, p),
            'gamma_c'  : gamma_c(B, t_s),
            'gamma_max': gamma_max(B, eta_acc),
            'tau_esc'  : escape_timescale(R_sh, g),
        })

    return pd.DataFrame(rows)
