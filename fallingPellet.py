#!/usr/bin/env python3
#-*- coding: utf-8 -*-
"""
Created on Wed Oct 13 17:17:18 2021

@author: Geordie Zapalac

Numerical solution for falling dry ice pellet.  Units are g, cm, s.

Reference:
Kochtubajda and Lozowski (1985).  The sublimation of dry ice pellets used 
for cloud seeding.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import math
from scipy.interpolate import interp1d
#from IPython.display import set_matplotlib_formats
#set_matplotlib_formats('svg')

Ta = -16. # Temperature of cloud (C)
Ts = -100. # Surface temperature of the pellet (C)
#Ts = -100. 
D0 = 0.2 # Initial diameter of pellet
L = 1.0 # Length of pellet (never changes)
dt = 0.1
nt = 500
#nt = 1050

pi = 3.14159
g = 980.665 # Acceleration of gravity (cm/s2)
Cd = 0.82 # Drag coefficient for a long cylinder
rhoa = 0.001293 # Density of air at 0 C (g/cm3)
rhoc = 1.4 # Density of dry ice (g/cm3) (1.6)
P = 97700 # Air pressure at 1 km (Pa)
Cp = 1.005 # Specific heat capacity of air at 0 C (J g-1 k-1)
Pr = 0.69 # Prandtl number for air (Carlos)
Sc = 0.61 # Schmidt number for air (Carlos)
eps = 0.622 # Ratio of water to air molecular weights
Lsd = 571 # Latent heat of sublimation for dry ice (J g-1)
massPellet = math.pi*L*D0*D0*rhoc/4 # g

# Air thermal conductivity (W cm-1 C-1)
def ka(Ta):
    return 0.01*( 2.43e-2 + Ta*7.3e-5 )

# Kinematic viscosity of air (cm2 s-1)
def nua(Ta):
    mua = 1.718e-4 + 5.1e-7*Ta # Dynamic viscosity of air (g cm-1 s-1)
    return mua/rhoa

# Latent heat of sublimation of water (J/g)
def Lsw(Ts):
    a0 = 2.834e6
    a1 = -2.84827e2
    a2 = -5.05899
    a3 = -2.16924e-2
    a4 = 1.04359e-4
    Ls = a0 + Ts*( a1 + Ts*( a2 + Ts*( a3 + Ts*a4 ) ) )
    return 1e-3*Ls

# Saturation vapor pressure of water (Pa)
def ea(Ta):
    a0 = 6.107799961
    a1 = 4.436518521e-1
    a2 = 1.428945805e-2
    a3 = 2.650648471e-4
    a4 = 3.031240396e-6
    eSat = a0 + Ta*( a1 + Ta*( a2 + Ta*( a3 + Ta*a4 ) ) )
    return 100*eSat    

def Dt(ts,Di,Ta,Ts,vs):
    #vs = 1400 # Compare to Kochtubajda reference.
    eta = 0.73*ts*ka(Ta)*vs**0.6/(rhoc*Lsd*nua(Ta)**0.6)
    psi = eps*Lsw(Ts)*ea(Ta)*(Pr/Sc)**0.63/(P*Cp)
    #print('eta = ', eta)
    #print('psi = ', psi)
    beta = Di**1.4 - eta*(Ta-Ts+psi)
    D = 0
    if (beta > 0):
        D = beta**(1/1.4)
    return D

#vt = math.sqrt( 4*g*rhoc*L / (3*rhoa*Cd) )
D = np.zeros(nt)
D[0] = D0
Lfall = np.zeros(nt) # cm
dMdx = np.zeros(nt) # g/cm
v = np.zeros(nt)
t = np.zeros(nt)
vnext = 0
for i in range (1, nt):    
    v[i] = vnext 
    vt = math.sqrt( pi*D[i-1]*rhoc*g / (2*rhoa*Cd) )
    print('vt = ', vt)
    vnext = v[i] + ( 1 - v[i]*v[i]/(vt*vt) )*g*dt;
    t[i] = t[i-1] + dt;
    vAvg = (vnext + v[i])/2
    D[i] = Dt(t[i], D0, Ta, Ts, vAvg)
    Lfall[i] = Lfall[i-1] + vAvg*dt 
    dx = Lfall[i] - Lfall[i-1]
    dMdx[i] = math.pi*( D[i-1]**2 - D[i]**2 )*L*rhoc/(4*dx)   
    
# Integral of dMdx (g/cm)
Msum = 0
for i in range(1, len(dMdx)):
    dx = Lfall[i] - Lfall[i-1]
    Msum += dMdx[i]*dx
    
# Interpolate dMdx onto a uniform grid.
f = interp1d(Lfall, dMdx)
#Lfalli = np.linspace(0, 55000, 551)
#Lfalli = np.linspace(0, 52900, 529)
Lfalli = np.linspace(0, 22500, 225)
dMdxi = f(Lfalli)

# Integral of dMdxi (g/cm)
Msumi = 0
for i in range(1, len(dMdxi)):
    dx = Lfalli[i] - Lfalli[i-1]
    Msumi += dMdxi[i]*dx

""" Mass lost into every DeltaX meters. """
# Define grid of DeltaX intervals
DeltaX = 20 # m
L = 500
n = int(L/DeltaX)
Xmin = np.zeros(n)
Xmax = np.zeros(n)
Xavg = np.zeros(n)
for i in range(n):
    Xmin[i] = DeltaX*i
    Xmax[i] = DeltaX*(i+1)
    Xavg[i] = (Xmin[i]+Xmax[i])/2

# Fill DeltaM using the interpolated array
DeltaM = np.zeros(n) # g
for i in range(1, len(Lfalli)):
    dM = dMdxi[i]*( Lfalli[i] - Lfalli[i-1] )
    Lfm = 0.01*Lfalli[i] # m
    for k in range(n):
        if (Lfm > Xmin[k] and Lfm < Xmax[k]):
            DeltaM[k] = DeltaM[k] + dM
        
print('Lfall (m) = ', 0.01*Lfall[nt-1])
print('t (s) = ', t[nt-1])
print('v (m/s) = ', 0.01*v[nt-1])
print('vt (m/s) = ', 0.01*vt)

plt.plot(t, 0.01*Lfall)
plt.title('Pellet Fall Distance')
plt.xlabel('t (s)')
plt.ylabel('X (m)')
plt.grid()
plt.show()

plt.plot(t, 0.01*v)
plt.title('Pellet Velocity')
plt.xlabel('t (s)')
plt.ylabel('v (m/s)')
plt.grid()
plt.savefig('pellet_Velocity.png', dpi=300)
plt.show()

plt.plot(t, 10*D)
plt.title('Pellet Diameter')
plt.xlabel('t (s)')
plt.ylabel('D (mm)')
plt.grid()
plt.show()

plt.plot(0.01*Lfall, 10*D)
plt.title('Pellet Diameter vs Fall Distance')
plt.xlabel('Distance Fallen (m)')
plt.ylabel('Pellet Diam (mm)')
plt.grid()
plt.savefig('images/pellet_Diam_vs_Fall_Distance.png', dpi=300)
plt.show()

plt.scatter(0.01*Lfall, 100*dMdx, color='black',s=2)
plt.title('Rate of Mass Lost vs Fall Distance')
plt.xlabel('Distance Fallen (m)')
plt.ylabel('dM/dx (g/m)')
plt.grid()
plt.savefig('images/pellet_Rate_Mass_Lost.png', dpi=300)
plt.show()

plt.scatter(Xavg, DeltaM, color='black')
plt.title('Mass lost to 20 m intervals')
plt.xlabel('Distance Fallen (m)')
plt.ylabel('deltaM (g)')
plt.grid()
plt.savefig('images/Pellet_mass_lost_to_20m_intervals.png', dpi=300)
plt.show()

sumDeltaM = np.sum(DeltaM)
FracM = []
for i in range(len(DeltaM)):
    FracM.append(100*DeltaM[i]/sumDeltaM)
    
FracM_Diff = []
for i in range(len(DeltaM)):
    FracM_Diff.append( 1e-4*(int(100*FracM[i])) )
    
plt.scatter(Xavg, FracM, color='black')
plt.title('Percent mass lost to 20 m intervals')
plt.xlabel('Distance Fallen (m)')
plt.ylabel('% Mass Lost in 20 m')
plt.grid()
plt.savefig('images/Pellet_fraction_lost_to_20m_intervals.png', dpi=300)
plt.show()

fig, axs = plt.subplots(2)
axs[0].plot(0.01*Lfall, 10*D, color='black')
axs[0].set_ylabel('Pellet Diam (mm)')
axs[0].set_xlim([0, 600])
axs[0].text(520, 2.2, '(a)', fontsize = 16)
axs[0].grid()
axs[1].scatter(Xavg, FracM, color='black')
axs[1].set_xlabel('Distance Fallen (m)')
axs[1].set_xlim([0, 600])
axs[1].text(520, 5.5, '(b)', fontsize = 16)
axs[1].set_ylabel('% Mass Lost in 20m')
axs[1].grid()
fig.savefig('images/pellet_TwoPlots.png', dpi=300)
fig.show()

# Some example data to display
x = np.linspace(0, 2 * np.pi, 400)
y = np.sin(x ** 2)
fig, axs = plt.subplots(2, 2)
axs[0, 0].plot(x, y)
axs[0, 0].set_title('Axis [0, 0]')
axs[0, 1].plot(x, y, 'tab:orange')
axs[0, 1].set_title('Axis [0, 1]')
axs[1, 0].plot(x, -y, 'tab:green')
axs[1, 0].set_title('Axis [1, 0]')
axs[1, 1].plot(x, -y, 'tab:red')
axs[1, 1].set_title('Axis [1, 1]')

for ax in axs.flat:
    ax.set(xlabel='x-label', ylabel='y-label')

# Hide x labels and tick labels for top plots and y ticks for right plots.
for ax in axs.flat:
    ax.label_outer()


