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

#about 86400 seconds (24 hours)
timescale = 86400*10
length = 1000
timestep = timescale/length
t = np.linspace(timestep,timescale,length)
days = np.linspace(0,timescale/86400,length)

Y_e= 0.2
kappa = 3
c = scipy.constants.c
v_0  = 0.1*c
M = 0.01 * 1.989 *10**30
M_n = 0.01 * M
R_0 = 100 * 10**3

v_list = np.linspace(v_0,2.5*v_0,100)

#9.015254377203643e+38
#9.015254377203643e+38
#2.6233736312370218e+39



def m_v(v):
    return M* ((v/v_0)**-3)

#error in radius calc, wasnt using mass of layer was instead using total mass
def r_v(M_v):
    density = M/(4/3*np.pi*R_0**3)
    return np.cbrt(3/4*np.pi * ((M-M_v) / density)) # new radius, after shell discarded
    
def r_v1(M_v):
    return np.sqrt(kappa * M_v/ (np.pi**2 * 4))
    

def t_dv1(M_v,t,R_v):
    return ((3*M_v*kappa) /(4*np.pi*3*R_v*c ))

def t_dv2(M_v,t):
    return ((M_v**(4/3)) * kappa )/  (4*np.pi* (M**(1/3))  * v_0*t * c)

def t_lc(R_v):
    return R_v/c

def L(de,t_dv,t_lc):
    return de/(t_dv + t_lc)

def De(de,R_v,v,L_v,M_v,t):
    E_values.append(-1*de/R_v * v - L_v )
    return (  -1*de/R_v * v - L_v + Q(M_v,t))

def Q(M_v,t):
    e = e_n(t)
    X__n = X_n(M_v)
    Q_values.append(M_v * e * X__n)
    return M_v * e * X__n

def X_n(M_v):
    return 2/np.pi * (1-Y_e)*np.arctan(M_n / M_v)

def e_n(t):
    tau = 900
    return 3.2*10**14 * np.exp(-t/tau) * 10**-4


def e_r(t):
    t0=1.3
    sigma =0.11
    eth = e_th(t)
    return 4*10**18 * eth * (0.5-1/np.pi*np.arctan((t-t0)/sigma))**1.3 * 10**-4

def e_th(t):
    a = 0.56
    b = 0.17
    d = 0.74
    
    t_day = t/86400
    return 0.36*(np.exp(-1*a*t_day) + np.log(1+2*b*t_day**d)/2*b*t_day**d)
    



def Temp(L,R):
    sigma = 5.67*10**-8
    return ((L)/(4*np.pi*(R**2)*sigma) )**(1/4)

def Planck_law(T,wavelength):
    h = scipy.constants.h
    k = scipy.constants.k
    return ( (2*np.pi*h*c**2)/(wavelength**5) )* ( (1)/(np.exp((h*c) / (wavelength * k * T )) -1)) 

def L_band(R,wavelengths,T_values):
    B = 0
    for i in range(len(wavelengths)):
        B += Planck_law(T_values[i],wavelengths[i])
    return 4* np.pi* R**2 * B

def flux_nu(L,d,wavelength):
    return (L/4*np.pi*d**2 * (wavelength **2 / c) )*10**26

def m_ab(Flux):
    return -2.5 * np.log10(Flux/ 3631)
        
    


Total_L = []
Final_L = [0]*length
R_1  =R_0
Q_values = []
E_values = []
M_v_values = []
mass_ran_through = 0
for i in range(len(v_list)-1,-1,-1):
    v = v_list[i]
    #error in mass layers, wasnt taking away mass of each layer from total mass?
    M_v = m_v(v) - mass_ran_through
    mass_ran_through+=M_v
    M_v_values.append(M_v)
    R_v = R_1
    R_1 = r_v1(M_v)
    de= [1/2 * M_v* v**2]
    L_v = [L(de[0],t_dv2(M_v,timestep),t_lc(R_v))]
    for j in range(1,length):
        
        dde = De(de[j-1],R_v,v,L_v[j-1],M_v,t[j])*timestep
        de.append(de[j-1]+dde)
        
        L_v.append(L(de[j],t_dv2(M_v,t[j]),t_lc(R_v)))
        
        R_v += v * timestep
        Final_L[j]+=L_v[-1]
    Total_L.append(L_v)
    
T_values = np.zeros(len(Final_L))
U_band = np.linspace((365-24 )*10**-9,(365+24)*10**-9,len(T_values))



for i in range(len(Final_L)):
    T_values[i] = Temp(Final_L[i],R_0)
L_U = L_band(R_0,U_band,T_values)

flux_U = np.zeros(len(Final_L))
m_ab_U = []
for i in range(len(Final_L)):
    flux_U[i] = flux_nu(L_U[i],100 * 3.086 * 10**22,U_band[i]) #error with b values, not an array?
    m_ab_U.append(m_ab(flux_U[i]))
    
    
    
    
                            
a = plt.figure(figsize =(10,6))
ax = a.add_subplot(1,1,1)
'''
for i in range(10):
    ax.plot(t,Total_L[i],label = f'{i}')'''
ax.plot(days[1:],Final_L[1:])
ax.set_xlabel('days')
ax.set_ylabel('Watts m^-1')
ax.set_xlabel('time (s)')
plt.show()

     

#number of shells, peak values of luminosity
#10, 1.6969196490383533e+45
#100, 1.6992509525788897e+45
#1000, 1.722970715346375e+45
#10000, 1.9680140630344708e+45
print(max(Final_L))
print(sum(M_v_values),M)