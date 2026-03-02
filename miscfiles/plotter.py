import numpy as np
import matplotlib.pyplot as plt
import scipy.constants
import pandas as pd
#from scipy import stats
#from scipy.optimize import curve_fit
# -------------------------------------
#about 86400 seconds (24 hours)
timescale = 86400*100
N = 100000
timestep = timescale/N

t = np.linspace(timestep,timescale,N)
days = np.linspace(0,timescale/86400,N)


'''t = np.logspace(-6, 0, N) * timescale
delta_t = np.diff(t)'''
Y_e= 0.2
kappa = 20 * 0.1 #opacity conversion to SI
beta = 3.0

v_0  = 0.1*scipy.constants.c
M = 1e-2 * 1.989 * 1e30
M_n = 0.01 * M
R_0 = 100.0 * 1e3
parsec = scipy.constants.parsec


v_list = np.linspace(v_0,2.5*v_0,100)
N_shells = len(v_list)
delta_v = v_list[1] - v_list[0]



red_df = pd.read_csv('../csvs/L_red.csv')
blue_df = pd.read_csv('../csvs/L_blue.csv')
#red_freen_df = pd.read_csv('L_red_freen.csv')
#blue_freen_df = pd.read_csv('L_blue_freen.csv')

fig = plt.figure(figsize=(10, 6))
ax1 = fig.add_subplot(111)


ax1.plot(days,red_df["L"],label='"Red" Kilonova', color='red')
ax1.plot(days,blue_df["L"],label='"Blue" Kilonova', color='blue')
ax1.plot(days,blue_df["L"]+red_df["L"],label='"Mixed" Kilonova', color='purple', linestyle='dashed')
ax1.grid(True)
plt.title('Luminosities of Red & Blue-type Kilonova')
ax1.set_xlabel("Time (days)")
ax1.set_ylabel("Bolometric Luminosity (W)")
ax1.set_yscale("log")
#ax1.set_xscale("log")
plt.legend(loc='best')
ax1.set_xlim(right =10)
plt.tight_layout()

plt.show()