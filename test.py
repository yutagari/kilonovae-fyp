# -*- coding: utf-8 -*-
"""
Created on Fri Oct 17 12:05:38 2025

@author: ts2683
"""

import numpy as np
import matplotlib.pyplot as plt
import scipy.constants

#about 86400 seconds (24 hours)
timescale = 86400*10
length = 10000
timestep = timescale/length
t = np.linspace(timestep,timescale,length)
days = np.linspace(0,timescale/86400,length)


#0.01 to avoid / 0 errors
L= []

kappa = 3
c = scipy.constants.c
v_0  = 0.1*c
M = 0.01 * 1.989 *10**30
R_0 = 100 * 10 ** 3
R = R_0
dE = [1 / 2 * M * v_0 ** 2]

# model expansion
t_dv = (M * kappa) / (4 * np.pi *R* c)
t_lc = R / c
L.append(dE[0] / (t_dv + t_lc))


for i in range(1,len(t)) :
    t_dv = (M * kappa) / (4 * np.pi *R* c)
    t_lc = R / c

    dde_dt = -1*(dE[i-1]/R * v_0) - L[i-1]
    dE.append(dE[i-1]+dde_dt)

    R += v_0 * timestep
    L.append(dE[i] / (t_dv + t_lc))





a = plt.figure(figsize =(10,6))
ax = a.add_subplot(1,1,1)
ax.plot(t, L)
ax.set_yscale('log')
ax.set_xscale('log')
ax.set_xlabel('Time (s)')

plt.show()
