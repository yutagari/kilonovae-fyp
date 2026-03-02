#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# -*- coding: utf-8 -*-
"""
Created on Mon Nov  3 16:14:34 2025

@author: ts2683
"""

import numpy as np
import matplotlib.pyplot as plt
import scipy.constants
import pandas as pd
#about 86400 seconds (24 hours)
timescale = 86400 *10
length = 10000
timestep = timescale/length
t = np.linspace(timestep,timescale,length)
days = np.linspace(0,timescale/86400,length)

Y_e= 0.2
kappa = 30 *0.1
c = scipy.constants.c
v_0  = 0.1*c
M = 0.01 * 1.989 *10**30
M_n = 0.01 * M
R_0 = 100 * 10**3

v_list = np.linspace(v_0,2.5*v_0,100)


#t = np.logspace(-6, 0, length) * timescale
#delta_t = np.diff(t)
#print(t)

#9.015254377203643e+38
#9.015254377203643e+38
#2.6233736312370218e+39

def m_v(v):
    return M* ((v/v_0)**-3)
'''
def M_v2(v):
    return (M*3) / (v_0) * (v/v_0)**2
'''
def M_v2(v):
    return 3 * M /(v_0)*((v/v_0)**-4)

#error in radius calc, wasnt using mass of layer was instead using total mass
def r_v(M_v):
    density = M/(4/3*np.pi*R_0**3)
    return np.cbrt(3/4*np.pi * ((M-M_v) / density)) # new radius, after shell discarded
   

def r_v1(M_v):
    return np.sqrt(kappa * M_v/ (np.pi**2 * 4))
   

def t_dv1(M_v,R_v):
   
    if R_v == 0:
        return np.inf
    return ((3*M_v*kappa) /(4*np.pi*3*R_v*c ))

def t_dv2(M_v,t):
    return ((M_v**(4/3)) * kappa )/  (4*np.pi* (M**(1/3))  * v_0*t * c)

def t_lc(R_v):
    return R_v/c

def L(de,t_dv,t_lc):
    return de/(t_dv + t_lc)

def De(de,R_v,v,L_v,M_v,t,dM_v):
    dE_values.append(-1*(de/R_v) * v - L_v)
    Q_values.append( Q1(dM_v,M_v,t))
    return (  (-1*(de/R_v) * v) - L_v + Q1(dM_v,M_v,t))

def Q2(M_v,t):
    e = e_n(t)
    X__n = X_n(M_v)
    return M_v * e * X__n

def X_n(M_v):
    return 2/np.pi * (1-Y_e)*np.arctan(M_n / M_v)

def e_n(t):
    tau = 900
    return (3.2*10**14 * np.exp(-t/tau)) * 10**-4


def Q1(dM_v,M_v,t):
    X_r  = 1 -X_n(M_v)
    E_r = e_r(t)
    return dM_v*X_r*E_r

def e_r(t):
    eth = e_th(t)
    return 2*10**10 * eth * ((t)/(86400))**-1.3 * 10**-4

def e_th(t):
    a = 0.56
    b = 0.17
    d = 0.74
   
    t_day = t/86400
    return 0.36 * (
        np.exp(-a * t_day)
        + np.log(1 + 2 * b * t_day**d) / (2 * b * t_day**d)
    )
   



def Temp(L,R):
    sigma = 5.67*10**(-8)
    return ((L)/(4*np.pi*(R**2)*sigma) )**(0.25)

def Planck_law(T,wavelength):
    h = scipy.constants.h
    k = scipy.constants.k
    if T == 0:
        return 0
    return ( (2*np.pi*h*c**2)/(wavelength**5) )* ( (1)/(np.exp((h*c) / (wavelength * k * T )) -1))

def L_band(R,wavelengths,T_values):
    B = []
    for i in range(len(wavelengths)):
        B.append(Planck_law(T_values[i],wavelengths[i])*4* np.pi* R**2)
    return B

def flux_nu(L,d,wavelength):
    return ((L/(4*np.pi*d**2)) * (wavelength **2 / c) )*10**26

def m_ab(Flux):
    return -2.5 * np.log10(Flux/ 3631)
       
def M_ab(band):
    L_Band = L_band(R,U_band,T_values)
    flux = np.zeros(len(Final_L))
    M_ab = []
    for i in range(len(Final_L)-2):
        flux[i] = flux_nu(L_Band[i],100 * 3.086 * 10**22,band[i]) #error with b values, not an array?
        M_ab.append(m_ab(flux[i]))
    return M_ab


Total_L = []
Final_L = [0]*length
R_1  =R_0
Q_values = []
dE_values = []
M_v_values = []
e_n_values = []
T_DV=[]
d_v = v_list[1]-v_list[0]
for i in range(len(v_list)-1,-1,-1):
    v = v_list[i]
    #error in mass layers, wasnt taking away mass of each layer from total mass?
    M_v = m_v(v)
    dM_v = M_v2(v)
    #dM_v = M_v2(v)*d_v

    M_v_values.append(dM_v)
    R_v = R_1
   
    de= [1/2 * dM_v* (v**2)]
    L_v = [L(de[0],t_dv1(M_v,0),t_lc(0))]
    for j in range(1,length):

        #dt = delta_t[j-1]
        if j<2:
            T_DV.append(t_dv1(M_v,R_v))
        R_v += v * timestep
        dde = De(de[j-1],R_v,v,L_v[j-1],M_v,t[j],dM_v)*timestep
        de.append(de[j-1]+dde)
       
        L_v.append(L(de[j],t_dv1(M_v,R_v),t_lc(R_v)))
        Final_L[j]+=L_v[-1]
    Total_L.append(L_v)
   
T_values = np.zeros(len(Final_L))


#Values of central wavelength and delta obtained from https://lweb.cfa.harvard.edu/~dfabricant/huchra/ay145/mags.html
U_band = np.linspace((360-54 )*10**-9,(360+54)*10**-9,len(T_values)-2)
I_band = np.linspace((790-150 ) *10**-9, (790+150) *10**-9,len(T_values-2))
J_band = np.linspace((1260-202)*10**-9,(1260+202)*10**-9,len(T_values)-2)
K_band = np.linspace((2220 - 510)*10**-9,(2220+510)*10**-9,len(T_values)-2)
R_band = np.linspace((640 - 147)*10**-9,(640+147)*10**-9,len(T_values)-2)
V_band = np.linspace((550 - 88)*10**-9,(550+88)*10**-9,len(T_values)-2)

#Find temperature Values at each value of luminosity using stefan-boltzman law
R=R_0
for i in range(len(Final_L)):
    T_values[i] = Temp(Final_L[i],R)
    R+= 0.25 *c
   
T_values = T_values[2:]


m_ab_U = M_ab(U_band)
m_ab_I = M_ab(I_band)
m_ab_J = M_ab(J_band)
m_ab_K = M_ab(K_band)
m_ab_R = M_ab(R_band)
m_ab_V = M_ab(V_band)

   


a = plt.figure(figsize =(10,6))
ax = a.add_subplot(1,1,1)
'''
for i in range(10):
    ax.plot(t,Total_L[i],label = f'{i}')'''

ax.plot(days,Final_L)
ax.set_yscale('log')
ax.set_xscale('log')
ax.set_xlabel('days')
ax.set_ylabel('Luminosity')
ax.set_xlabel('time (s)')
plt.show()

b = plt.figure(figsize=(10,6))
ax = b.add_subplot(111)

ax.plot(days[2:],m_ab_U,label='U_band',color ='magenta' )
ax.plot(days[2:],m_ab_J,label='J_band',color ='maroon' )
ax.plot(days[2:],m_ab_K,label='K_band',color ='black' )
ax.plot(days[2:],m_ab_I,label='I_band',color ='sienna' )
ax.plot(days[2:],m_ab_R,label='R_band',color ='red' )
ax.plot(days[2:],m_ab_V,label='V_band',color ='lime' )
ax.set_xscale('log')
ax.set_ylim([15,30])
ax.invert_yaxis()
plt.show()


print(max(Final_L))