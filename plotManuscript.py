#!/usr/bin/env python3
#-*- coding: utf-8 -*-
"""
plotManuscript.py: plot manuscript figures.
"""
import numpy as np
import matplotlib.pyplot as plt
import csv
from IPython.display import set_matplotlib_formats
set_matplotlib_formats('svg')

#strDir = 'csvSeed2d_NoEdiff_1kg_dUxdx0_nx21_dx1dy_dtP5_60min/' # 6/4/25
#strDir = 'csvSeed2d_NoEdiff_1kg_dUxdzP01_nx51_dx10dz_dtP5_60min/' # 6/6/25 DOESN'T EXIST YET
strDir = 'csvSeed2d_NoEdiff_1kg_dUxdzP01_nx101_dx10dz_dtP5_60min/' # 6/3/25
strNotes = '  dt=0.5 nr=8000 dz=10'

strMin = '60' # Simulation time in minutes.

nx = 101  
nz = 51 
dt = 0.5
nr = int(4000/dt)
nt = float(strMin)*60/dt + 1

strSec = '0' # Plot state vectors versus z at strSec.
strSecNotes = strSec + strNotes
strMinNotes = strMin + strNotes

kmin_Rdist = 10

Hs = 500
Rmax = 100e-6

# Vertical grid (m)    
z = np.zeros(nz)
dz = Hs/float(nz-1)
for iz in range(nz):
    z[iz] = float(iz)*dz;

dx = 10*dz
    
# Horizontal grid (m).  W = half width of grid.
x = np.zeros(nx)
W = (nx-1)*dx
for ix in range(nx):
    x[ix] = ix*dx
ix0 = 0
    
# Time grid (min)
ntmin = int(round(nt/(60/dt))) + 1
tmin = np.zeros(ntmin)
for kmin in range(ntmin):
    tmin[kmin] = float(kmin)

# Radius grid (um)
R = np.zeros(nr)
dr = Rmax/float(nr)
for ir in range(nr):
    R[ir] = dr * (float(ir) + 0.5)
Rdist = np.zeros(nr)

# 1d plots at x = 0.
sublimation = np.zeros(nz)
pz = np.zeros(nz)
Tz = np.zeros(nz)
rhz = np.zeros(nz)
qz = np.zeros(nz)
Ndz = np.zeros(nz)
rdropz = np.zeros(nz)
wlsz = np.zeros(nz)
ThetaEz = np.zeros(nz)
Nz = np.zeros(nz)
epsz = np.zeros(nz)
Dz = np.zeros(nz)
UxRelz = np.zeros(nz)

# Contour plots.   
E = np.zeros([nz, nx])
C = np.zeros([nz, nx])
Rpeak = np.zeros([nz, nx])
Rwidth = np.zeros([nz, nx])
RH = np.zeros([nz, nx])
Nd = np.zeros([nz, nx])
Dzx = np.zeros([nz, nx])
rdropzx = np.zeros([nz, nx])

LWP = np.zeros([ntmin, nx])
D = np.zeros([ntmin, nx])
Rdrop = np.zeros([ntmin, nx])

# *** Evolution of Rdist ***

bPlotRdist = True
if (bPlotRdist):
    Rt = np.zeros([ntmin, nr])
    
    file = open(strDir + 'Rt.csv') 
    csvreader = csv.reader(file)
    rows = []
    imin = 0
    for row in csvreader:
        rows.append(row)
        for ir in range(nr):
            Rt[imin][ir] = float(rows[imin][ir])
        imin += 1
    file.close()
    
    Rdist = Rt[kmin_Rdist]
   
# *** 1d plots. ***

# Ice curtain.
file = open(strDir + 'curtain.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    sublimation[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Pressure (Pa).
file = open(strDir + strSec +'_Pressure.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    pz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Temperature (K).
file = open(strDir + strSec +'_Temperature.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    Tz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Relative humidity (K).
file = open(strDir + strSec +'_RelativeHumidity.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    rhz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Specific humidity (K).
file = open(strDir + strSec +'_SpecificHumidity_gPerKg.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    qz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Droplet concentration (number/m3).
file = open(strDir + strSec +'_Ndz.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    Ndz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Potential temperature (K).
file = open(strDir + strSec +'_PotentialTemp.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    ThetaEz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Vaisala frequency (1/s).
file = open(strDir + strSec +'_VaisalaFreq.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    Nz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Turbulent kinetic energy dissipation rate (m2/s3).
file = open(strDir + strSec +'_Epsilon.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    epsz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Diffusion coefficient (m2/s).
file = open(strDir + strSec +'_DiffusionCoeff.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    Dz[iz] = float(rows[iz][1])
    iz += 1
file.close()

# Horizontal velocity relative to surface velocity.
file = open(strDir + strSec +'_UxRel.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    UxRelz[iz] = float(rows[iz][1])
    iz += 1
file.close()

""" Manuscript Figure 3 """

cLB = 300
cUB = 440

fig1, axs1 = plt.subplots(2, 3)

axs1[0, 0].plot(z, 0.01*pz, 'bo', markersize = 3)
axs1[0, 0].plot([cLB, cLB], [min(0.01*pz), max(0.01*pz)], linestyle = 'dashed', color = 'red')
axs1[0, 0].plot([cUB, cUB], [min(0.01*pz), max(0.01*pz)], linestyle = 'dashed', color = 'red')
axs1[0, 0].text(0, 965, '(a)', fontsize = 18)
axs1[0, 0].set_xticks([0, 200, 400])
axs1[0, 0].set_xticklabels(['0', '200', '400'])
axs1[0, 0].set_xlabel('Z (m)')
axs1[0, 0].set_ylabel('Pressure ( hPa )')

axs1[0, 1].plot(z, Tz, 'bo', markersize = 3)
axs1[0, 1].plot([cLB, cLB], [min(Tz), max(Tz)], linestyle = 'dashed', color = 'red')
axs1[0, 1].plot([cUB, cUB], [min(Tz), max(Tz)], linestyle = 'dashed', color = 'red')
axs1[0, 1].text(0, 257.25, '(b)', fontsize = 18)
axs1[0, 1].set_xticks([0, 200, 400])
axs1[0, 1].set_xticklabels(['0', '200', '400'])
axs1[0, 1].set_xlabel('Z (m)')
axs1[0, 1].set_ylabel('Temp ( K )')

axs1[0, 2].plot(z, qz, 'bo', markersize = 3)
axs1[0, 2].plot([cLB, cLB], [min(qz), max(qz)], linestyle = 'dashed', color = 'red')
axs1[0, 2].plot([cUB, cUB], [min(qz), max(qz)], linestyle = 'dashed', color = 'red')
axs1[0, 2].text(0, 1.16, '(c)', fontsize = 18)
axs1[0, 2].set_xticks([0, 200, 400])
axs1[0, 2].set_xticklabels(['0', '200', '400'])
axs1[0, 2].set_xlabel('Z (m)')
axs1[0, 2].set_ylabel('Spec Hum ( g kg$^{-1}$ )')

axs1[1, 0].plot(z, rhz, 'bo', markersize = 3)
axs1[1, 0].plot([cLB, cLB], [min(rhz), max(rhz)], linestyle = 'dashed', color = 'red')
axs1[1, 0].plot([cUB, cUB], [min(rhz), max(rhz)], linestyle = 'dashed', color = 'red')
axs1[1, 0].text(0, 96.0, '(d)', fontsize = 18)
axs1[1, 0].set_xticks([0, 200, 400])
axs1[1, 0].set_xticklabels(['0', '200', '400'])
axs1[1, 0].set_xlabel('Z (m)')
axs1[1, 0].set_ylabel('RH ( % )')

axs1[1, 1].plot(z, 1e-8*Ndz, 'bo', markersize = 3)
axs1[1, 1].plot([cLB, cLB], [min(1e-8*Ndz), max(1e-8*Ndz)], linestyle = 'dashed', color = 'red')
axs1[1, 1].plot([cUB, cUB], [min(1e-8*Ndz), max(1e-8*Ndz)], linestyle = 'dashed', color = 'red')
axs1[1, 1].text(0, 0.8, '(e)', fontsize = 18)
axs1[1, 1].set_xticks([0, 200, 400])
axs1[1, 1].set_xticklabels(['0', '200', '400'])
axs1[1, 1].set_xlabel('Z (m)')
axs1[1, 1].set_ylabel('Droplets ( 10$^8$ m$^{-3}$ )')

axs1[1, 2].plot(z, ThetaEz, 'bo', markersize = 3)
axs1[1, 2].plot([cLB, cLB], [min(ThetaEz), max(ThetaEz)], linestyle = 'dashed', color = 'red')
axs1[1, 2].plot([cUB, cUB], [min(ThetaEz), max(ThetaEz)], linestyle = 'dashed', color = 'red')
axs1[1, 2].text(0, 264, '(f)', fontsize = 18)
axs1[1, 2].set_xticks([0, 200, 400])
axs1[1, 2].set_xticklabels(['0', '200', '400'])
axs1[1, 2].set_xlabel('Z (m)')
axs1[1, 2].set_ylabel('Potential Temp ( K )')

plt.tight_layout()
fig1.savefig('../Manuscript/Figures/Figure3.png', dpi=300)
fig1.savefig('Images/Figure3.png', dpi=300)
plt.show()

""" Manuscript Figure 4 """

fig2, axs2 = plt.subplots(2, 3)

axs2[0, 0].plot(z, Nz, 'bo', markersize = 3)
axs2[0, 0].plot([cLB, cLB], [min(Nz), max(Nz)], linestyle = 'dashed', color = 'red')
axs2[0, 0].plot([cUB, cUB], [min(Nz), max(Nz)], linestyle = 'dashed', color = 'red')
axs2[0, 0].text(0, 0.032, '(a)', fontsize = 18)
axs2[0, 0].set_xticks([0, 200, 400])
axs2[0, 0].set_xticklabels(['0', '200', '400'])
axs2[0, 0].set_xlabel('Z (m)')
axs2[0, 0].set_ylabel('Vaisala Freq ( s$^{-1}$ )')

axs2[0, 1].plot(z, 1e4*epsz, 'bo', markersize = 3)
axs2[0, 1].plot([cLB, cLB], [min(1e4*epsz), max(1e4*epsz)], linestyle = 'dashed', color = 'red')
axs2[0, 1].plot([cUB, cUB], [min(1e4*epsz), max(1e4*epsz)], linestyle = 'dashed', color = 'red')
axs2[0, 1].text(0, 3.0, '(b)', fontsize = 18)
axs2[0, 1].set_xticks([0, 200, 400])
axs2[0, 1].set_xticklabels(['0', '200', '400'])
axs2[0, 1].set_xlabel('Z (m)')
axs2[0, 1].set_ylabel('Eps ( 10$^{-4}$ m$^2$ s$^{-3}$ )')

axs2[0, 2].plot(z, Dz, 'bo', markersize = 3)
axs2[0, 2].plot([cLB, cLB], [min(Dz), max(Dz)], linestyle = 'dashed', color = 'red')
axs2[0, 2].plot([cUB, cUB], [min(Dz), max(Dz)], linestyle = 'dashed', color = 'red')
axs2[0, 2].text(0, 1.0, '(c)', fontsize = 18)
axs2[0, 2].set_xticks([0, 200, 400])
axs2[0, 2].set_xticklabels(['0', '200', '400'])
axs2[0, 2].set_xlabel('Z (m)')
axs2[0, 2].set_ylabel('Diff Coeff ( m$^2$ s$^{-1} )$')

axs2[1, 0].plot(z, UxRelz, 'bo', markersize = 3)
axs2[1, 0].plot([cLB, cLB], [min(UxRelz), max(UxRelz)], linestyle = 'dashed', color = 'red')
axs2[1, 0].plot([cUB, cUB], [min(UxRelz), max(UxRelz)], linestyle = 'dashed', color = 'red')
if (dx > dz):
    axs2[1, 0].text(0, 2.8, '(d)', fontsize = 18)
axs2[1, 0].set_xticks([0, 200, 400])
axs2[1, 0].set_xticklabels(['0', '200', '400'])
axs2[1, 0].set_xlabel('Z (m)')
axs2[1, 0].set_ylabel('Rel Ux ( m s$^{-1}$ )')

axs2[1, 1].plot(1e6*R, Rdist, 'bo', markersize = 2)
axs2[1, 1].text(1, 4e-4, '(e)', fontsize = 18)
axs2[1, 1].set_xlim([0, 50])
axs2[1, 1].set_yscale('log')
axs2[1, 1].set_xlabel('R (microns)')
axs2[1, 1].set_ylabel('')

axs2[1, 2].plot(z, sublimation, 'bo', markersize = 3)
axs2[1, 2].plot([cLB, cLB], [min(sublimation), max(sublimation)], linestyle = 'dashed', color = 'red')
axs2[1, 2].plot([cUB, cUB], [min(sublimation), max(sublimation)], linestyle = 'dashed', color = 'red')
axs2[1, 2].text(0, 0.095, '(f)', fontsize = 18)
axs2[1, 2].set_xticks([0, 200, 400])
axs2[1, 2].set_xticklabels(['0', '200', '400'])
axs2[1, 2].set_xlabel('Z (m)')
axs2[1, 2].set_ylabel('Fraction Sublimated')

plt.tight_layout()
if (dx > dz):
    fig2.savefig('../Manuscript/Figures/Figure4.png', dpi=300)
    fig2.savefig('Images/Figure4.png', dpi=300)
    plt.show()

# *** Contour plots. ***

# Water vapor concentration.

# Read in .csv file.    
file = open(strDir + 'E_' + strMin + '.csv') 
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        E[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
 
# Droplet number concentration.

# Read in .csv file.    
file = open(strDir + 'Nd_' + strMin + '.csv') 
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        Nd[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
  
# * Contour plot of ice crystal number concentration. *

# Read in .csv file.
file = open(strDir + 'C_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        C[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()

# Contour plot of Log10(C).
logC = np.zeros([nz, nx])
for iz in range(nz):
    for ix in range(nx):
        if (C[iz][ix] > 1):
            logC[iz][ix] = np.log10(C[iz][ix])

# Contour plot of relative humidity.

# Read in .csv file.
file = open(strDir + 'RH_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        RH[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()

# Contour plot of LWP.

# Read in .csv file.
file = open(strDir + 'LWP_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
itmin = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        LWP[itmin][ix] = float(rows[itmin][ix])
    itmin += 1
    if (itmin == ntmin):
        break
file.close()

""" Manuscript Figure 1: windless: dUxdz = 0 """

if (dx == dz):
    fig3, axs3 = plt.subplots(2, 2)
    
    # Contour plots on x, z domain.
    zlist = np.linspace(0, Hs, nz)
    xlist = np.linspace(0, W, nx)
    X, Z = np.meshgrid(xlist, zlist)
    Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
    Zr = X # sin(pi/2)*X + cos(pi/2)*Z
    
    # Log10 concentration.
    cp = axs3[0, 0].contourf( Zr, Xr, logC, levels = 10, cmap = 'jet')
    fig3.colorbar(cp, ax=axs3[0, 0])
    axs3[0, 0].text(150, 430, '(a)', fontsize = 18, color = 'white')
    axs3[0, 0].set_ylabel('Z (m)')
    axs3[0, 0].set_xticks([])
    axs3[0, 0].set_xticklabels([])
    
    # Droplet number density Nd.
    cp = axs3[0, 1].contourf( Zr, Xr, Nd/1e8, levels = 10, cmap = 'jet' )
    fig3.colorbar(cp, ax=axs3[0, 1])
    axs3[0, 1].text(15, 300, '(b)', fontsize = 18, color = 'white')
    axs3[0, 1].set_ylabel('Z (m)')
    axs3[0, 1].set_xticks([])
    axs3[0, 1].set_xticklabels([])
    
    # Relative humidity.
    cp = axs3[1, 0].contourf( Zr, Xr, RH, levels = 5, cmap = 'jet' )
    fig3.colorbar(cp, ax=axs3[1, 0])
    axs3[1, 0].text(15, 300, '(c)', fontsize = 18, color = 'white')
    axs3[1, 0].set_xlabel('X (m)')
    axs3[1, 0].set_ylabel('Z (m)')
    
    # Contour plot of LWP(x) vs time.
    tlist = np.linspace(0, ntmin, ntmin)
    xlist = np.linspace(0, W, nx)
    X, T = np.meshgrid(xlist, tlist)
    Xr = T # cos(pi/2)*X + sin(pi/2)*T
    Tr = X # sin(pi/2)*X + cos(pi/2)*T
    
    cp = axs3[1, 1].contourf( Tr, Xr, LWP, levels = 5, cmap = 'jet' )
    fig3.colorbar(cp, ax=axs3[1, 1])
    axs3[1, 1].text(15, 50, '(d)', fontsize = 18, color = 'white')
    axs3[1, 1].set_xlabel('X (m)')
    axs3[1, 1].set_ylabel('Minutes')
    
    plt.tight_layout()
    fig3.savefig('../Manuscript/Figures/Figure1.png', dpi=300)
    fig3.savefig('Images/Figure1.png', dpi=300)
    plt.show()


""" Manuscript Figure 2: windy: dUxdz = 0.01 / s """
if (dx > dz):
    fig4, axs4 = plt.subplots(2,1)
    
    # Contour plots on x, z domain.
    zlist = np.linspace(0, Hs, nz)
    xlist = np.linspace(0, W, nx)
    X, Z = np.meshgrid(xlist, zlist)
    Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
    Zr = X # sin(pi/2)*X + cos(pi/2)*Z
    
    # Log10 concentration.
    cp = axs4[0].contourf( Zr, Xr, logC, levels = 10, cmap = 'jet')
    fig4.colorbar(cp, ax=axs4[0])
    axs4[0].text(300, 290, '(a)', fontsize = 18, color = 'black')
    axs4[0].set_ylabel('Z (m)')
    axs4[0].set_xticks([])
    axs4[0].set_xticklabels([])

    # Contour plot of LWP(x) vs time.
    tlist = np.linspace(0, ntmin, ntmin)
    xlist = np.linspace(0, W, nx)
    X, T = np.meshgrid(xlist, tlist)
    Xr = T # cos(pi/2)*X + sin(pi/2)*T
    Tr = X # sin(pi/2)*X + cos(pi/2)*T
    
    cp = axs4[1].contourf( Tr, Xr, LWP, levels = 5, cmap = 'jet' )
    fig4.colorbar(cp, ax=axs4[1]) 
    axs4[1].text(300, 40, '(b)', fontsize = 18, color = 'white')
    axs4[1].set_xlabel('X (km)')
    axs4[1].set_ylabel('Minutes')
    #axs4[1].set_xticks([0, 1000, 2000, 3000, 4000, 5000])
    #axs4[1].set_xticklabels(['0', '1', '2', '3', '4', '5'])
    axs4[1].set_xticks([0, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000])
    axs4[1].set_xticklabels(['0', '1', '2', '3', '4', '5', '6', '7', '8', '9', '10'])
    
    if (dx > dz):
        plt.tight_layout()
        fig4.savefig('../Manuscript/Figures/Figure2.png', dpi=300)
        fig4.savefig('Images/Figure2.png', dpi=300)
        plt.show()

"""
if (dx > dz):
    fig4, axs4 = plt.subplots(2, 2)
    
    # Contour plots on x, z domain.
    zlist = np.linspace(0, Hs, nz)
    xlist = np.linspace(0, W, nx)
    X, Z = np.meshgrid(xlist, zlist)
    Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
    Zr = X # sin(pi/2)*X + cos(pi/2)*Z
    
    # Concentration.
    cp = axs4[0, 0].contourf( Zr, Xr, C/1e7, levels = 10, cmap = 'jet' )
    fig4.colorbar(cp, ax=axs4[0, 0])
    axs4[0, 0].text(1000, 400, '(a)', fontsize = 18, color = 'white')
    axs4[0, 0].set_ylabel('Z (m)')
    axs4[0, 0].set_xticks([])
    axs4[0, 0].set_xticklabels([])
    
    # Log10 concentration.
    cp = axs4[0, 1].contourf( Zr, Xr, logC, levels = 10, cmap = 'jet')
    fig4.colorbar(cp, ax=axs4[0, 1])
    axs4[0, 1].text(300, 50, '(b)', fontsize = 18, color = 'black')
    axs4[0, 1].set_ylabel('Z (m)')
    axs4[0, 1].set_xticks([])
    axs4[0, 1].set_xticklabels([])
  
    # Relative humidity.
    cp = axs4[1, 0].contourf( Zr, Xr, RH, levels = 6, cmap = 'jet' )
    fig4.colorbar(cp, ax=axs4[1, 0])
    axs4[1, 0].text(3700, 400, '(c)', fontsize = 18, color = 'white')
    axs4[1, 0].set_xlabel('X (km)')
    axs4[1, 0].set_ylabel('Z (m)')
    axs4[1, 0].set_xticks([0, 1000, 2000, 3000, 4000, 5000])
    axs4[1, 0].set_xticklabels(['0', '1', '2', '3', '4', '5'])

    # Contour plot of LWP(x) vs time.
    tlist = np.linspace(0, ntmin, ntmin)
    xlist = np.linspace(0, W, nx)
    X, T = np.meshgrid(xlist, tlist)
    Xr = T # cos(pi/2)*X + sin(pi/2)*T
    Tr = X # sin(pi/2)*X + cos(pi/2)*T
    
    cp = axs4[1, 1].contourf( Tr, Xr, LWP, levels = 5, cmap = 'jet' )
    fig4.colorbar(cp, ax=axs4[1, 1]) 
    axs4[1, 1].text(1000, 25, '(d)', fontsize = 18, color = 'white')
    axs4[1, 1].set_xlabel('X (km)')
    axs4[1, 1].set_ylabel('Minutes')
    axs4[1, 1].set_xticks([0, 1000, 2000, 3000, 4000, 5000])
    axs4[1, 1].set_xticklabels(['0', '1', '2', '3', '4', '5'])

    if (dx > dz):
        plt.tight_layout()
        fig4.savefig('../Manuscript/Figures/Figure4.png', dpi=300)
        fig4.savefig('Images/Figure4.png', dpi=300)
        plt.show()
"""
