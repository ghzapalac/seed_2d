#!/usr/bin/env python3
#-*- coding: utf-8 -*-
"""
fallingPellet_MKS_ARM.py: revised version of fallingPellet.py for ARM data.

Created on Wed Oct 13 17:17:18 2021.  Modified of 9 Dec 2025.

@author: Geordie Zapalac

Numerical solution for falling dry ice pellet.  Units are kg, m, s.

Reference:
Kochtubajda and Lozowski (1985).  The sublimation of dry ice pellets used 
for cloud seeding.
"""

import numpy as np
import matplotlib.pyplot as plt
#import matplotlib.colors as colors
from scipy.interpolate import interp1d
from IPython.display import set_matplotlib_formats
set_matplotlib_formats('svg')

bPlotDiag = False

Ta = -16. # Temperature of cloud (C)
Ts = -100. # Surface temperature of the pellet (C)
D0 = 0.004 # Initial diameter of pellet (m)
L = 0.01 # Length of pellet (never changes)
dt = 0.1

pi = 3.14159
g = 9.80665 # Acceleration of gravity (m/s2)
Cd = 0.82 # Drag coefficient for a long cylinder (L/D > 2)
rhoa = 1.293 # Density of air at 0 C (kg/m3)
rhoc = 1400 # Density of dry ice (kg/m3)
P = 97700 # Air pressure at 1 km (Pa)
Cp = 1005 # Specific heat capacity of air at 0 C (J kg-1 K-1)
Pr = 0.69 # Prandtl number for air (Carlos)
Sc = 0.61 # Schmidt number for air (Carlos)
eps = 0.622 # Ratio of water to air molecular weights
Lsd = 571000 # Latent heat of sublimation for dry ice (J kg)
massPellet = np.pi*L*D0*D0*rhoc/4 # kg

# Air thermal conductivity (W m-1 C-1)
def ka(Ta):
    return 2.43e-2 + Ta*7.3e-5

# Kinematic viscosity of air (m2 s-1)
def nua(Ta):
    mua = 1.718e-5 + 5.1e-7*Ta
    return mua/rhoa

# Latent heat of sublimation of water (J/kg)
def Lsw(Ts):
    a0 = 2.834e6
    a1 = -2.84827e2
    a2 = -5.05899
    a3 = -2.16924e-2
    a4 = 1.04359e-4
    Ls = a0 + Ts*( a1 + Ts*( a2 + Ts*( a3 + Ts*a4 ) ) )
    return Ls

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
    eta = 0.73*ts*ka(Ta)*vs**0.6/(rhoc*Lsd*nua(Ta)**0.6)
    psi = eps*Lsw(Ts)*ea(Ta)*(Pr/Sc)**0.63/(P*Cp)
    beta = Di**1.4 - eta*(Ta-Ts+psi)
    D = 0
    if (beta > 0):
        D = beta**(1/1.4)
    return D

def genPlots(t, v, Lfall, D, dMdx, Lfalli, dMdxi):
    
    nt = len(t)
    
    # Convert lists to numpy arrays.
    t = np.array(t)
    v = np.array(v)
    Lfall = np.array(Lfall)
    D = np.array(D)
    dMdx = np.array(dMdx)
    Lfalli = np.array(Lfalli)
    dMdxi = np.array(dMdxi)    
 
    print('Lfall (m) = ', Lfall[nt-1])
    print('t (s) = ', t[nt-1])
    
    # Convert lists to numpy arrays.
    t = np.array(t)
    v = np.array(v)
    Lfall = np.array(Lfall)
    D = np.array(D)
    dMdx = np.array(dMdx)
    Lfalli = np.array(Lfalli)
    dMdxi = np.array(dMdxi)
    
    plt.plot(t, Lfall)
    plt.title('Pellet Fall Distance (MKS)')
    plt.xlabel('t (s)')
    plt.ylabel('X (m)')
    plt.grid()
    plt.show()
    
    plt.plot(t, v)
    plt.title('Pellet Velocity (MKS)')
    plt.xlabel('t (s)')
    plt.ylabel('v (m/s)')
    plt.grid()
    plt.savefig('pellet_Velocity.png', dpi=300)
    plt.show()
    
    plt.plot(t, 1000*D)
    plt.title('Pellet Diameter (MKS)')
    plt.xlabel('t (s)')
    plt.ylabel('D (mm)')
    # plt.xlim([0, 50])
    # plt.ylim([0, 2])
    plt.grid()
    plt.show()
    
    plt.plot(Lfall, 1000*D)
    plt.title('Pellet Diameter vs Fall Distance (MKS)')
    plt.xlabel('Distance Fallen (m)')
    plt.ylabel('Pellet Diam (mm)')
    # plt.xlim([0, 190])
    # plt.ylim([0, 2])
    plt.grid()
    plt.savefig('images/pellet_Diam_vs_Fall_Distance.png', dpi=300)
    plt.show()
    
    plt.scatter(Lfall, dMdx, color='black',s=2)
    plt.title('Rate of Mass Lost vs Fall Distance (MKS)')
    plt.xlabel('Distance Fallen (m)')
    plt.ylabel('dM/dx (kg/m)')
    plt.grid()
    plt.savefig('images/pellet_Rate_Mass_Lost.png', dpi=300)
    plt.show()
    
def calcCurtain(DeltaX, xtop, xmax):
 
    D = []
    Lfall = []
    dMdx = []
    v = []
    t = []
    nt = 2000 # Initial guess, to be computed below. 
    
    t.append(0.)
    v.append(0.)
    D.append(D0)
    Lfall.append(0)
    dMdx.append(0)
    for i in range(1, nt):
        tnext = t[i-1] + dt
        vt = np.sqrt( pi*D[i-1]*rhoc*g / (2*rhoa*Cd) )
        vnext = v[i-1] + ( 1 - v[i-1]*v[i-1]/(vt*vt) )*g*dt  
        vAvg = (vnext + v[i-1])/2
        Dnext = Dt(tnext, D0, Ta, Ts, vAvg)
        Lfall_next = Lfall[i-1] + vAvg*dt
        dx = Lfall_next - Lfall[i-1]
        dMdx_next = np.pi*( D[i-1]**2 - Dnext**2 )*L*rhoc/(4*dx)
        
        if (Dnext <= 0 or dMdx_next <= 0):
            break  
        t.append(tnext)
        v.append(vnext)
        D.append(Dnext)
        Lfall.append(Lfall_next)
        dMdx.append(dMdx_next)
    nt = len(t)
        
    # Integral of dMdx (kg/m)
    Msum = 0
    for i in range(1, nt):
        dx = Lfall[i] - Lfall[i-1]
        Msum += dMdx[i]*dx
        
    # Interpolate dMdx onto a uniform grid.
    f = interp1d(Lfall, dMdx)
    Lfallmax = np.max(Lfall)
    Lfalli = np.linspace(0, Lfallmax, 100*int(Lfallmax)+1)
    dMdxi = f(Lfalli)
    ni = len(Lfalli)
    
    # Integral of dMdxi (kg/m)
    Msumi = 0
    for i in range(1, ni):
        dx = Lfalli[i] - Lfalli[i-1]
        Msumi += dMdxi[i]*dx
    
    
    # Mass lost into every DeltaX meters.
    
    # Define grid of DeltaX intervals.
    Hs = xmax
    n = int(Hs/DeltaX) + 1
    Xmin = np.zeros(n)
    Xmax = np.zeros(n)
    Xavg = np.zeros(n)
    for i in range(n):
        Xmin[i] = DeltaX*i
        Xmax[i] = DeltaX*(i+1)
        Xavg[i] = (Xmin[i]+Xmax[i])/2
    
    
    # Fill DeltaM using the interpolated array
    DeltaM = np.zeros(n) # kg
    for i in range(1, len(Lfalli)):
        dM = dMdxi[i]*( Lfalli[i] - Lfalli[i-1] )
        Lfm = Lfalli[i] # m
        for k in range(n):
            if (Lfm > Xmin[k] and Lfm < Xmax[k]):
                DeltaM[k] = DeltaM[k] + dM
    
    sumDeltaM = np.sum(DeltaM)
    FracM = []
    for i in range(len(DeltaM)):
        FracM.append(DeltaM[i]/sumDeltaM)
    
    FracM_Diff = []
    for i in range(len(DeltaM)):
        FracM_Diff.append( 1e-4*(int(100*FracM[i])) )

    # Dry ice curtain.
    nAboveCloud = int( round( (xmax - xtop)/DeltaX ) )
    curtain = np.zeros_like(FracM)
    for i in range( int( len(FracM)/2 ) ):
        curtain[n-nAboveCloud+1-i] = FracM[i]
        
    if (bPlotDiag):
        genPlots(t, v, Lfall, D, dMdx, Lfalli, dMdxi)
        
    return Xavg, curtain
    
def main():
    
    zmax = 1500. 
    ztop = 1200.
    dz = 25.
    
    z, curtain = calcCurtain(dz, ztop, zmax) 

    plt.scatter(z, curtain, color='black')
    plt.title('Dry ice curtain')
    plt.xlabel('Distance Fallen (m)')
    plt.ylabel('Fraction Mass Lost in 25 m')
    plt.grid()
    #plt.savefig('images/Pellet_fraction_lost_to_25m_intervals.png', dpi=300)
    plt.show()    
    
if __name__ == "__main__":
    main()
