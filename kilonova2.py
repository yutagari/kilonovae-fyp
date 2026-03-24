import numpy as np
import matplotlib.pyplot as plt
import scipy.constants
import pandas as pd
#from scipy import stats
#from scipy.optimize import curve_fit



'''
Bands and the central wavelegnth values,
sourced from https://lweb.cfa.harvard.edu/~dfabricant/huchra/ay145/mags.html
'''


from typing import NamedTuple, Any
#just for formatting
'''plt.rcParams.update({
    "font.size": 14,
    "axes.labelsize": 16,
    "axes.titlesize": 18,
    "legend.fontsize": 13,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14
})'''

#just because its nice
class StationaryResult(NamedTuple):
    eigenvalues: Any
    eigenvectors: Any
    bound_states: Any
    V: Any
    xi: Any
    delta_xi: Any
    H: Any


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

band_alias = {
    # Lowercase optical → uppercase canonical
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



def mass_v(M,v,v_0,beta):
    '''
    Returns cumulative ejecta mass with velocity greater than v.

    Args:
        M (float): total mass [kg]
        v (float): velocity threshold [m/s]
        v_0 (float): minimum ejecta velocity scale [m/s]
        beta (float): power-law index

    Returns:
        float: cumulative mass M(>v) [kg]
    '''
    return M* ((v/v_0)**-beta)

def delta_mass_v(M,v,dv,v_0,beta):
    '''
    Returns the mass contained in the velocity shell [v, v+dv].
    Args:
        M (float): total  mass [kg]
        v (float): shell velocity [m/s]
        dv (float): shell width [m/s]
        v_0 (float): minimum ejecta velocity scale [m/s]
        beta (float): power-law index
    Returns:
        float: shell mass delta M([kg]
    '''
    return beta * M * (v_0/v)**(beta+1) * (dv/v_0)


def diffusion_time(M_v, R_v, beta, kappa):
    '''
    returns time for radiation to diffuse
    Args:
        M_v (float): shell mass [kg]
        R_v (float): shell radius [m]
        beta (float): power-law index
        kappa (float): opacity [m^2/kg]
    Returns:
        float: diffusion time [s]
    '''

    if R_v <= 0:
        return np.inf
    return (3.0 * kappa * M_v) / (4.0 * np.pi * beta * R_v * scipy.constants.c)



def light_crossing_time(R_v):
    '''
    returns time for lightcrossing (optically thin boundary)
    Args:
         R_v (float): shell radius [m]
    Returns:
        float: light_crossing time [s]
    '''
    return R_v/scipy.constants.c

def luminosity_shell(de, diffusion_time, light_crossing_time):
    '''
    Returns the luminosity of a shell
    Args:
        de (float): internal energy in the shell [J]
        diffusion_time (float): diffusion timescale [s]
        light_crossing_time (float): light-crossing time R/c [s]
    Returns:
        float: shell luminosity L [W]
    '''
    sum = diffusion_time + light_crossing_time
    if sum <= 0:
        return 0.0
    return de / sum




#------------------------------------ heating processes -------------------------------------
#--------------------------------------------------------------------------------------------




def neutron_mass_fraction(M_v, Y_e, M_n):
    '''
    Returns the free-neutron mass fraction X_n as a function of cumulative mass at the start of simulation.
    Args:
        M_v (float): cumulative mass above velocity v [kg]
        Y_e (float): electron fraction (dimensionless)
        M_n (float): neutron-rich mass scale [kg]
    Returns:
        float: free-neutron mass fraction (dimensionless) will be X_n outside
    '''
    return 2.0 / np.pi * (1.0 - Y_e) * np.arctan(M_n / M_v)

def e_dot_n(t, tau=900):
    '''
    returns the specific heating rate from free neutron decay (NOT R PROCESS!!!)
    Args:
           t (float): time since merger [s]
        tau (float): free neutron decay timescale, accepted value is 900 [s]
    Returns:
        float: free neutron specific heating rate e_n(t) [J kg^-1 s^-1] will be e_n outside
    '''
    return 3.2e14 * np.exp(-t / tau) * 1e-4

def Q_n_shell(dM_v,X_n,e_n):
    '''
    Returns the  neutron-decay heating power per mass shell M_v.
    Args:
        dM_v (float): shell mass [kg]
        X_n (float): free-neutron mass fraction (dimensionless)
        e_n (float): free neutron specific heating rate e_n(t) [J kg^-1 s^-1]
    Returns:
        float: neutron-decay heating rate per shell Q_n (outside) [W]
    '''
    return dM_v * e_n * X_n


def Q_r_shell(dM_v,X_r,e_r):
    '''
    Returns the r-process heating power per mass shell M_v.
    Args:
        dM_v (float): shell mass [kg]
        X_n (float): free-neutron mass fraction (dimensionless)
        e_r (float): r-process specific heating rate [J kg^-1 s^-1]
    Returns:
        float: r-process heating power per mass shell Q_r (outside) [W].
    '''
    return dM_v * X_r * e_r


def e_dot_r(t):
    '''
        Returns the r-process specific heating rate.
        Args:
            t (float): time since merger [s]
            e_th
        Returns:
            float: r-process specific heating rate e_r(t) [J kg^-1 s^-1]
        '''
    e_th = epsilon_th(t)
    t_day = t/86400.0
    return 2e10 * e_th * t_day ** -1.3 * 1e-4

def korobkin_e_dot_r(t,t0=1.3,sigma=0.11):
    '''
            Returns the r-process specific heating rate but with korobkin fitting instead
            Args:
                t (float): time since merger [s]
                e_th
            Returns:
                float: r-process specific heating rate e_r(t) [J kg^-1 s^-1]
            '''

    e_th = epsilon_th(t)  # dimensionless

    f = np.clip(0.5 - (1.0 / np.pi) * np.arctan((t - t0) / sigma),0.0,1.0)

    e_cgs = 4.0e18 * e_th * (f ** 1.3)
    return e_cgs * 1e-4

def epsilon_th(t,a=0.56,b=0.17,c=0.74):
    '''
        Returns the thermalisation efficiency used in r-process heating
        Args:
            t (float): time since merger [s]
            a (float):  parameter
            b (float):  parameter
            c (float): parameter
        Returns:
            float: thermalisation efficiency epsilon(t) (dimensionless)
        '''
    t_day = t / 86400.0
    return 0.36*(np.exp(-a*t_day)+np.log(1+2*b*t_day**c) / (2*b*t_day**c))





#------------------------------------MAGNETAR--------------------------------------------
#----------------------------------------------------------------------------------------

def t_sd(I, B, R_ns, p_0):
    '''
    Returns the spin-down timescale of the magnetar.

    Args:
        I (float): Moment of inertia [kg m^2]
        B (float): Magnetic field strength [T]
        R_ns (float): Neutron star radius [m]
        p_0 (float): Initial spin period [s]

    Returns:
        float: Spin-down timescale t_sd [s]
    '''
    c = scipy.constants.c
    Omega = 2.0 * np.pi / p_0
    return I * c ** 3 / (B ** 2 * R_ns ** 6 * Omega ** 2)


def L_sd(t, I, B, R_ns, p_0):
    '''
    Returns the spin-down luminosity at time t.

    Args:
        t (float/array): Time since merger [s]
        I, B, R_ns, p_0: Magnetar parameters (see t_sd)

    Returns:
        float/array: Luminosity [W]
    '''
    c = scipy.constants.c
    Omega = 2.0 * np.pi / p_0
    tsd = t_sd(I, B, R_ns, p_0)

    # Initial spin-down luminosity in SI (Watts)
    # Note: 6.0 factor assumes vacuum dipole; force-free is different but this form is standard
    L0 = (B ** 2 * R_ns ** 6 * Omega ** 4) / (6.0 * c ** 3)

    # Time evolution from big MG
    L = L0 * (1.0 + t / tsd) ** (-2)

    return L


def Q_sd_shell(L_sd_total, dM_v, M_tot, epsilon_sd):
    '''
    Returns the spin-down heating power absorbed by a specific shell.
    Assumes energy is distributed by mass fraction (simplification).

    Args:
        L_sd_total (float): Total spin-down luminosity [W]
        dM_v (float): Mass of the current shell [kg]
        M_tot (float): Total ejecta mass [kg]
        epsilon_sd (float): Thermalization efficiency for SD radiation (0 to 1)

    Returns:
        float: Heating rate for this shell [W]
    '''
    return epsilon_sd * L_sd_total * (dM_v / M_tot)


#----------------------------------- magnitude calculations --------------------------------
#-------------------------------------------------------------------------------------------


def temperature(L_bol, R_ph):
    '''
    Returns blackbody temperature from bolometric luminosity and photospheric radius
    '''
    return (L_bol / (4 * np.pi * (R_ph ** 2) * scipy.constants.sigma)) ** 0.25


def compute_planck(T, wavelength, frequency=False):
    '''
    Returns the blackbody spectral radiance at a chosen wavelength λ.
    Args:
        T (float): temperature [K]
        wavelength (float): wavelength lambda [m]
        frequency (bool): returns in different formats
    Returns:
        float: spectral radiance B_lambda or B_nu depending on frequency var.
    '''
    T_temp = np.where(T>0,T,np.inf)

    if frequency == False:
        exponent = (scipy.constants.h * scipy.constants.c) / (wavelength * scipy.constants.k * T_temp)
        B =  (2.0 * scipy.constants.h * scipy.constants.c**2 / wavelength**5) / (np.exp(exponent) - 1.0)
    else:
        nu = scipy.constants.c / wavelength
        exponent = (scipy.constants.h * nu) / (scipy.constants.k * T_temp)
        exponent = np.clip(exponent, 0.0, 700.0)
        B = (2.0 * scipy.constants.h * nu**3 / scipy.constants.c**2) / (np.exp(exponent) - 1.0)
    B = np.where(T>0,B,0.0)

    return B

def apparent_magnitude_ab(flux_nu):
    '''
    Converts flux density F_nu in Jansky to AB magnitude.
    Args:
        Flux (float): flux density F_nu [Jy]
    Returns:
        float: AB magnitude
    '''
    flux_nu = np.asarray(flux_nu)
    flux_nu = np.maximum(flux_nu, 1e-300)  # avoid log10(0)

    return -2.5 * np.log10(flux_nu / 3631.0)

def compute_mags(L_bol, R_ph, band_key, d = 100*scipy.constants.parsec * 1e6):
    '''
    Computes the AB magnitude light curve in a given band using the
    central-frequency approximation to Eq. (19)
    Args:
        L_bol (array): bolometric luminosity as a function of time [W]
        t (array): time grid [s]
        v_ph (float): photospheric velocity [m/s]
        d (float): distance to source [m]
        band_key (str): band identifier, used to look up central wavelength

    Returns:
        np.ndarray: AB magnitudes m_AB(t) in the chosen band.
    '''

    band_key = band_alias.get(band_key, band_key)

    T = temperature(L_bol, R_ph)
    B_nu = compute_planck(T, bands[band_key]['lambda'], frequency=True)
    F_nu = np.pi* B_nu * (R_ph ** 2 / d ** 2)
    F_nu_jy = F_nu * 1e26

    m_ab = apparent_magnitude_ab(F_nu_jy)

    return m_ab







#----------- main loop-------------

def de_shell(t, M_v, dM_v, Y_e, M_n):

    X_n = neutron_mass_fraction(M_v, Y_e, M_n)
    X_r = 1.0 - X_n

    #e_r = e_dot_r(t)
    e_r = korobkin_e_dot_r(t)
    Q_r = Q_r_shell(dM_v, X_r, e_r)  # W

    # e_n = e_dot_n(t)
    # Q_n = Q_n_shell(dM_v, X_n, e_n)
    Q_n = 0.0

    Q_sd = 0.0

    return Q_r + Q_n + Q_sd

def compute_photospheric_radius(t, v_list, M, v_0, beta, kappa, R_0):
    '''
    Computes the photospheric radius R_ph(t) with an optical depth
    condition using  cumulative mass.
    Args:
        t (np.ndarray): time grid [s], shape (N,)
        v_list (np.ndarray): shell velocities [m/s], shape (N_shells,)
        M (float): total ejecta mass [kg]
        v_0 (float): minimum ejecta velocity scale [m/s]
        beta (float): power-law index for the mass-velocity distribution
        kappa (float): opacity [m^2 kg^-1]
        R_0 (float): initial radius [m]

    Returns:
        np.ndarray: photospheric radius R_ph(t) [m], shape (N,)
    '''
    N_times   = len(t)
    N_shells  = len(v_list)

    # Precompute cumulative mass M(>v_i) for each shell (time independent)
    M_v_array = np.zeros(N_shells)
    for i in range(N_shells):
        M_v_array[i] = mass_v(M, v_list[i], v_0, beta)

    R_ph = np.zeros(N_times)

    for j in range(N_times):
        R_shells = R_0 + v_list * t[j]  # shape (N_shells,)

        tau = kappa * M_v_array / (4.0 * np.pi * R_shells**2)
        # Find shells that are still optically thick
        thick_index = np.where(tau >= 1.0)[0]
        if thick_index.size > 0:
            i_ph = thick_index[-1]
        #else:
            #i_ph = N_shells - 1  # Entire ejecta profile optically thin and use outermost shell radius
        R_ph[j] = R_shells[i_ph]

    return R_ph


def L_peak_estimate(eps_th=0.5, M_ej=1e-2, v_frac=0.1, kappa=1.0, to_SI=False):
    # Base normalisation: 1e41 erg/s
    L0 = 1e41  # erg/s

    # Dimensionless scaling factors
    factor_eps = (eps_th / 0.5)**0.5
    factor_M   = (M_ej / 1e-2)**0.35
    factor_v   = (v_frac / 0.1)**0.65
    factor_k   = (kappa / 1.0)**(-0.65)

    L_peak_erg = L0 * factor_eps * factor_M * factor_v * factor_k  # erg/s

    if to_SI:
        # 1 erg = 1e-7 J
        return L_peak_erg * 1e-7  # W
    else:
        return L_peak_erg







# ----------------------------------------------------------------------------------------
# ----------------------------------------------------------------------------------------




if __name__ == '__main__':
    #about 86400 seconds (24 hours)
    timescale = 86400*100
    N = 1000

    t_min = 1e-6 * 86400


    t = np.geomspace(t_min, timescale, N)
    delta_t = np.diff(t)                         # length N-1
    days = t / 86400.0

    Y_e= 0.2
    kappa = 1 * 0.1 #opacity conversion to SI
    beta = 3.0

    v_0  = 0.1*scipy.constants.c
    M = 1e-2 * 1.989 * 1e30
    M_n = 0.01 * M
    R_0 = 100.0 * 1e3
    parsec = scipy.constants.parsec


    B_mag = 1e11       # Magnetic field in Tesla (1e15 Gauss = 1e11 Tesla)
    P0_mag = 1e-3      # Initial period in seconds (1 ms)
    R_ns = 12e3        # Neutron star radius in meters (12 km)
    I_ns = 1.0e38      # Moment of inertia [kg m^2] (approx 10^45 g cm^2)
    eps_mag = 0.5



    v_list = np.linspace(v_0,2.5*v_0,100)
    N_shells = len(v_list)
    delta_v = v_list[1] - v_list[0]


    Total_L = []
    Final_L = np.zeros(N)


    R_1 = R_0



    dE_values = []
    dM_v_values = np.zeros(N_shells)
    e_n_values = []
    T_DV = []

    for i in range(N_shells - 1, -1, -1):

        v = v_list[i]

        M_v = mass_v(M,v_list[i],v_0,beta)
        dM_v = delta_mass_v(M,v_list[i],delta_v,v_0,beta)
        dM_v_values[i] = dM_v


        R_v = R_1

        de = [0.5 * dM_v * (v**2)]

        t_d0 = diffusion_time(M_v, R_v, beta, kappa)
        t_lc0 = light_crossing_time(R_v)
        L_part0 = 0.0 if (not np.isfinite(t_d0 + t_lc0) or (t_d0 + t_lc0) <= 0.0) else 1.0 / (t_d0 + t_lc0)

        L_v = [L_part0 * de[0]]
        Final_L[0] += L_v[0]

        #Final_L[0] += L_v[0] not necessary, as its just the physical state of the system
        for j in range(1, N):
            dt = delta_t[j - 1]

            R_v += v * dt
            t_d = diffusion_time(M_v,R_v,beta,kappa)
            t_lc = light_crossing_time(R_v)  # s
            total_timescale = t_d + t_lc

            if not np.isfinite(total_timescale) or total_timescale <= 0.0:
                L_part = 0.0
            else:
                L_part = 1.0 / total_timescale

            Q = de_shell(t[j], M_v, dM_v, Y_e, M_n)  # W

            loss_rate = 0.0
            if R_v > 0:
                loss_rate += v / R_v
            loss_rate += L_part

            E_next = (de[j - 1] + Q * dt) / (1.0 + loss_rate * dt)
            de.append(E_next)

            # luminosity at n+1
            L_next = L_part * E_next
            L_v.append(L_next)

            Final_L[j] += L_next

        Total_L.append(L_v)




    T_values = np.zeros(len(Final_L))

    R_ph = compute_photospheric_radius(t, v_list, M, v_0, beta, kappa, R_0)

    L_peak_estimate(eps_th=0.5, M_ej=1e-2)

    bands_to_plot = ['U', 'V', 'R', 'I', 'J', 'K']
    mag_curves = {}

    for band in bands_to_plot:
        mag_curves[band] = compute_mags(Final_L,R_ph, band)








    # pd.DataFrame(Final_L, columns=["L"]).to_csv("L_red.csv", index=False)
    # red_df = pd.read_csv('L_final_run1.csv')
    fig = plt.figure(figsize=(10, 6))
    ax1 = fig.add_subplot(111)

    ax1.plot(days, Final_L, label='Blue Kilonova', color='blue')
    # ax1.plot(days,red_df["L"],label='Red Kilonova', color='red')
    ax1.grid(True)
    plt.title('Luminosities of Red & Blue-type Kilonova')
    ax1.set_xlabel("Time (days)")
    ax1.set_ylabel("Bolometric Luminosity (W)")
    ax1.set_yscale("log")
    ax1.set_xscale("log")
    plt.legend(loc='best')
    ax1.set_xlim(right=10)
    plt.tight_layout()

    plt.show()

    fig2 = plt.figure(figsize=(10, 6))
    ax2 = fig2.add_subplot(111)
    for band in bands_to_plot:
        ax2.plot(t / 86400, mag_curves[band], label=band, color=bands[band].get('color') or None)

    ax2.set_xscale('log')
    ax2.set_xlabel('Time (days)')
    ax2.set_ylabel('AB magnitude @ 100 Mpc')
    plt.title(rf'Magnitudes of Blue-type Kilonova $(\kappa = 1 cm^2 g⁻¹)$')
    ax2.legend()
    ax2.grid(True)
    ax2.set_xlim([1e-2, 20])
    ax2.set_ylim([19, 35])
    ax2.invert_yaxis()
    plt.tight_layout()

    plt.show()


def run_simulation(p,bands_to_fit=None,bookkeeping = False):
    """
    Runs the kilonova simulation for given parameters
    """
    # npack and Convert Parameters to SI
    Y_e = p['Y_e']
    kappa = p['kappa'] * 0.1  # Opacity conversion to SI (m^2/kg) since it do be in cgs
    beta = p['beta']
    v_0 = p['v_0_c'] * scipy.constants.c
    M = p['M_ej'] * 1.989e30  # Solar masses to kg
    M_n = p['M_n_frac'] * M
    R_0 = p['R_0']

    # Time grid setup
    t_min = p['t_min_days'] * 86400.0
    timescale = p['timescale_days'] * 86400.0
    N = p['N_steps']
    t = np.geomspace(t_min, timescale, N)
    delta_t = np.diff(t)
    days = t / 86400.0

    # Velocity grid setup
    N_shells = p['N_shells']
    v_list = np.linspace(v_0, 2.5 * v_0, N_shells)
    delta_v = v_list[1] - v_list[0]

    # Initialize arrays
    Final_L = np.zeros(N)

    for i in range(N_shells - 1, -1, -1):
        v = v_list[i]
        M_v = mass_v(M, v, v_0, beta)
        dM_v = delta_mass_v(M, v, delta_v, v_0, beta)
        R_v = R_0

        # Initial conditions for this shell
        de = [0.5 * dM_v * (v ** 2)]

        t_d0 = diffusion_time(M_v, R_v, beta, kappa)
        t_lc0 = light_crossing_time(R_v)
        L_part0 = 0.0 if (not np.isfinite(t_d0 + t_lc0) or (t_d0 + t_lc0) <= 0.0) else 1.0 / (t_d0 + t_lc0)

        L_v = [L_part0 * de[0]]
        Final_L[0] += L_v[0]

        # Time evolution for this shell
        for j in range(1, N):
            dt = delta_t[j - 1]
            R_v += v * dt

            t_d = diffusion_time(M_v, R_v, beta, kappa)
            t_lc = light_crossing_time(R_v)
            total_timescale = t_d + t_lc

            if not np.isfinite(total_timescale) or total_timescale <= 0.0:
                L_part = 0.0
            else:
                L_part = 1.0 / total_timescale

            Q = de_shell(t[j], M_v, dM_v, Y_e, M_n)

            loss_rate = 0.0
            if R_v > 0:
                loss_rate += v / R_v
            loss_rate += L_part

            E_next = (de[j - 1] + Q * dt) / (1.0 + loss_rate * dt)
            de.append(E_next)

            L_next = L_part * E_next
            L_v.append(L_next)
            Final_L[j] += L_next

    # 3. Post-processing (Magnitudes)
    R_ph = compute_photospheric_radius(t, v_list, M, v_0, beta, kappa, R_0)
    if bands_to_fit is None:
        bands_to_fit = ['U', 'V', 'R', 'I', 'J', 'K']


    mag_curves = {}
    for band in bands_to_fit:
        mag_curves[band] = compute_mags(Final_L, R_ph, band)

    T_eff = temperature(Final_L, R_ph)


    if bookkeeping == True:
        kn_df = pd.DataFrame({
            'time_days': days,
            'L_bol': Final_L,
            'T_eff': T_eff
        })

        kn_df.to_csv("kilonova_output.csv", index=False)

    # Return both the time array (in days) and the magnitude dictionary
    return days, mag_curves



























