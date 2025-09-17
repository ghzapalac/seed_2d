#!/usr/bin/env python3
#-*- coding: utf-8 -*-
"""
plotCsvSeed2d.py: plot .csv files created by the seed2d C++ program.
"""
import numpy as np
import matplotlib.pyplot as plt
import csv
from IPython.display import set_matplotlib_formats
set_matplotlib_formats('svg')


""" Choose the data directory """
strDir = 'csvSeed2d/'
#strDir = 'csvSeed2d_NoEdiff_1kg_dUxdx0_nx21_dx1dy_dtP5_1h/' # 6/2/25
#strDir = 'csvSeed2d_NoEdiff_1kg_dUxdzP01_nx51_dx10dz_dtP5_30min/' # 6/1/25

""" Simulation time in minutes """
strMin = '60' 

strSec = '0' # Plot state vectors versus z at strSec.
Hs = 500 # Top of domain.
  
""" Number of bins nx and nz """
nz = 51 # 51 at dz = 10 for a 500 m vertical domain.
nx = 21 

""" Vertical grid (m) """
z = np.zeros(nz)
dz = Hs/float(nz-1)
for iz in range(nz):
    z[iz] = float(iz)*dz;
    
""" Horizontal bin dx """
dx = dz 

""" Horizontal grid (m).  W = half width of grid """
x = np.zeros(nx)
W = (nx-1)*dx
for ix in range(nx):
    x[ix] = ix*dx
ix0 = 0

""" Time bin dt and radial bins nr """
dt = 0.5 
nt = float(strMin)*60/dt + 1
nr = int(4000/dt)

strNotes = '  dt=' + str(dt) + ' nr=' + str(nr) + ' dz=' + str(dz)  
strSecNotes = strSec + strNotes
strMinNotes = strMin + strNotes
bNotes = False # Add notes to the plot title.

# Ice crystal radius
Rmax = 100e-6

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
UxRelz = np.zeros(nz)
rhz = np.zeros(nz)
qz = np.zeros(nz)
Ndz = np.zeros(nz)
rdropz = np.zeros(nz)
wlsz = np.zeros(nz)
ThetaEz = np.zeros(nz)
Nz = np.zeros(nz)
epsz = np.zeros(nz)
Dz = np.zeros(nz)

# Contour plots.   
E = np.zeros([nz, nx])
C = np.zeros([nz, nx])
Rpeak = np.zeros([nz, nx])
Rwidth = np.zeros([nz, nx])
RH = np.zeros([nz, nx])
Nd = np.zeros([nz, nx])
Dzx = np.zeros([nz, nx])
rdropzx = np.zeros([nz, nx])
ThetaEzx = np.zeros([nz, nx])

LWP = np.zeros([ntmin, nx])
D = np.zeros([ntmin, nx])
Rdrop = np.zeros([ntmin, nx])

# *** Evolution of Rdist ***

bPlotRdist = False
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
    
    kmin_Rdist = 30
    Rdist = Rt[kmin_Rdist]
    
    plt.plot(1e6*R, Rdist, 'bo', markersize = 3)
    #plt.xlim([0, 30])
    plt.xlabel('R[um]')
    plt.ylabel('Rdist')
    plt.yscale('log')
    if (bNotes):
        strTitle = 'Rdist at ' + str(kmin_Rdist) +' minutes  ' + strNotes
    else:
        strTitle = 'Rdist at ' + str(kmin_Rdist) +' minutes  '
    plt.title(strTitle)
    plt.grid()
    plt.savefig(strDir + 'Rdist_' + str(kmin_Rdist) + 'min.png', dpi=300)
    plt.show()
   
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

plt.plot(z, sublimation, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('Fraction')
plt.title('Sublimation of Dry Ice' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, 0.01*pz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('hPa')
plt.title('Pressure at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, Tz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('K')
plt.title('Temperature at ' + strSec + ' sec' + strNotes)
#plt.xlim([100, 200])
#plt.ylim([258, 258.5])
plt.grid()
plt.show()

# Temperature (K).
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

plt.plot(z, UxRelz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('m/s')
plt.title('Relative x-velocity at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, rhz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('%')
plt.title('Relative humidity at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, qz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('g kg$^{-1}$')
plt.title('Specific humidity at ' + strSec + ' sec' + strNotes)
plt.ylim([0, 1.5])
plt.grid()
plt.show()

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

plt.plot(z, Ndz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('m$^{-3}$')
plt.title('Droplet Number Concentration at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

# Droplet radius (um).
file = open(strDir + strSec +'_rdropz.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    rdropz[iz] = float(rows[iz][1])
    iz += 1
file.close()

plt.plot(z, rdropz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('um')
plt.title('Droplet Radius at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

# Mixing ratio for liquid and ice (kg/kg).
file = open(strDir + strSec +'_MixingRatioLiqIce.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    wlsz[iz] = float(rows[iz][1])
    iz += 1
file.close()

plt.plot(z, wlsz, 'bo')    
plt.xlabel('Z (m)')
plt.ylabel('g kg$^{-1}$')
plt.title('Mixing Ratio Liquid+Ice at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, ThetaEz, 'bo');   
plt.plot(z, ThetaEz) 
plt.xlabel('Z (m)')
plt.ylabel('K')
#plt.xlim([0, 40])
#plt.ylim([260.4, 260.5])
plt.title('Potential Temperature at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, Nz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('s$^{-1}$')
plt.title('Vaisala Frequency at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, epsz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('m$^2$ s$^{-3}$')
plt.yscale("log")
plt.title('Epsilon at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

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

plt.plot(z, Dz, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('m$^2$ s$^{-1}$')
#plt.yscale("log")
plt.title('Diffusion Coefficient at ' + strSec + ' sec' + strNotes)
plt.grid()
plt.show()

# Water vapor conentration (g/m3)
file = open(strDir + strSec +'_E.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    z[iz] = float(rows[iz][0])
    E[iz] = float(rows[iz][1])
    iz += 1
file.close()

plt.plot(z, E, 'bo');    
plt.xlabel('Z (m)')
plt.ylabel('Concentration (g m$^{-3}$)')
plt.title('E at ' + strSec + ' sec' + strNotes)
#if (strSec == '0'):
#    plt.ylim([1.502, 1.518])
plt.grid()
plt.show()

# Ice crystal number concentration (1/m3)
bPlotC = False
if (bPlotC):
    file = open(strDir + strSec +'_C.csv')
    csvreader = csv.reader(file)
    rows = []
    iz = 0
    for row in csvreader:
        rows.append(row)
        z[iz] = float(rows[iz][0])
        C[iz] = float(rows[iz][1])
        iz += 1
    file.close()
    
    plt.plot(z, C, 'bo');    
    plt.xlabel('Z (m)')
    plt.ylabel('Concentration (m$^{-3}$)')
    plt.title('C at ' + strSec + ' sec' + strNotes)
    plt.grid()
    plt.show()


# *** Contour plots on the z-x domain. ***

# * Contour plot of ThetaEzx. *

# Read in .csv file.
file = open(strDir + 'ThetaEzx_' + strMin + '.csv')    
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        ThetaEzx[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
 
# Contour plot of ThetaEzx.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X  # sin(pi/2)*X + cos(pi/2)*Z
#levels = np.linspace(258.5, 259.5, 21)
#cp = ax.contourf( Zr, Xr, ThetaEzx, levels = levels, cmap='jet' )
cp = ax.contourf( Zr, Xr, ThetaEzx, cmap='jet' )
fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('ThetaEzx (um) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('ThetaEzx (K) at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'ThetaEzx.png', dpi=300)
plt.show()

# * Contour plot of water vapor concentration. *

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
   
# Contour plot of E.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X # sin(pi/2)*X + cos(pi/2)*Z
#cp = ax.contourf( Zr, Xr, 1000*E, cmap = 'jet' )

vmin = 0.9
vmax = 2.1
n = 12
levels = np.linspace(vmin, vmax, n+1)
#cp = ax.contourf( Zr, Xr, 1000*E, levels = levels, cmap = 'jet' )
cp = ax.contourf( Zr, Xr, 1000*E, cmap = 'jet' )
plt.colorbar(cp) 
# ax.set_title('E (g m$^{-3}$) at ' + strMin + ' min' + strNotes)

if (bNotes):
    ax.set_title('E (g m$^{-3}$) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('E (g m$^{-3}$) at ' + strMin + ' min')

ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'E.png', dpi=300)
plt.show()
#plt.clim(1.0, 2.0)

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

# Contour plot of C.
zlist = np.linspace(0, Hs, nz)
#xlist = np.linspace(0, W, nx)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, C, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('C (m$^{-3}$)  at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('C (m$^{-3}$)  at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'C.png', dpi=300)
plt.show()

# * Contour plot of Log10(C). *
logC = np.zeros([nz, nx])
for iz in range(nz):
    for ix in range(nx):
        if (C[iz][ix] > 1):
            logC[iz][ix] = np.log10(C[iz][ix])
            
# Contour plot of logC.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X # sin(pi/2)*X + cos(pi/2)*Z

# vmin = 3.0
# vmax = 8.0
# n = 12
# levels = np.linspace(vmin, vmax, n+1)
levels = 20
cp = ax.contourf( Zr, Xr, logC, levels = levels, cmap = 'jet' )

# Show contour boundaries with lines.
plt.contour(Zr, Xr, logC, 20, colors='black', linewidths=0.5)

fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('Log10[m$^{-3}$] ( C ) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('Log10[m$^{-3}$] ( C ) at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'logC.png', dpi=300)
plt.show()

# * Contour plot of relative humidity. *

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

# Contour plot of RH.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X # sin(pi/2)*X + cos(pi/2)*Z

vmin = 85
vmax = 102
n = 17
levels = np.linspace(vmin, vmax, n+1)
cp = ax.contourf( Zr, Xr, RH, levels = levels, cmap = 'jet' )

# Show contour boundaries with lines.
plt.contour(Zr, Xr, RH, levels = levels, colors='black', linewidths=0.5)

# cp = ax.contourf( Zr, Xr, RH, cmap = 'jet' )
# plt.xlim(0, 5000)
# plt.ylim(300, 500)
plt.colorbar(cp) 

if (bNotes):
    ax.set_title('RH (%) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('RH (%) at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'RH.png', dpi=300)
plt.show()
#plt.clim(75, 120)

# * Contour plot of liquid droplet number concentration. *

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

# Contour plot of Nd.
zlist = np.linspace(0, Hs, nz)
#xlist = np.linspace(-W, W, nx)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, Nd, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('Ndzx (m$^{-3}$) at ' + strMin + ' min')
else:
    ax.set_title('Ndzx (m$^{-3}$) at ' + strMin + ' min' + strNotes)    
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'Nd.png', dpi=300)
plt.show()

# * Contour plot of peak ice crystal radius (um). *

# Read in .csv file.
file = open(strDir + 'Rpeak_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        Rpeak[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
 
# Contour plot of Rpeak.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X  # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, Rpeak, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot
#plt.xlim([0, 2000])

if (bNotes):
    ax.set_title('Rpeak (um) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('Rpeak (um) at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'Rpeak.png', dpi=300)
plt.show()
  
# * Contour plot of width of normalized ice crystal distribution (dr bins). *
    
# Read in .csv file.
file = open(strDir + 'Rwidth_' + strMin + '.csv')    
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        Rwidth[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
 
# Contour plot of Rwidth.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X  # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, Rwidth, cmap='jet' )
fig.colorbar(cp) # Add a colorbar to a plot
ax.set_title('Rwidth (um) at ' + strMin + ' min' + strNotes)
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'Rwidth.png', dpi=300)
plt.show()

# * Contour plot of Dzx. *
    
# Read in .csv file.
file = open(strDir + 'Dzx_' + strMin + '.csv')    
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        Dzx[iz][ix] = float(rows[iz][ix])
    iz += 1
file.close()
 
# Contour plot of Dzx.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X  # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, Dzx, cmap='jet' )
fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('Dzx (m$^2$ s$^{-1}$) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('Dzx (m$^2$ s$^{-1}$) at ' + strMin + ' min')    
    
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'Dzx.png', dpi=300)
plt.show()

# * Contour plot of rdropzx. *
    
# Read in .csv file.
file = open(strDir + 'rdropzx_' + strMin + '.csv')    
csvreader = csv.reader(file)
rows = []
iz = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        rdropzx[iz][ix] = 1e6*float(rows[iz][ix])
    iz += 1
file.close()
 
# Contour plot of rdropzx.
zlist = np.linspace(0, Hs, nz)
xlist = np.linspace(0, W, nx)
X, Z = np.meshgrid(xlist, zlist)
fig,ax=plt.subplots(1,1)
Xr = Z # cos(pi/2)*X + sin(pi/2)*Z
Zr = X  # sin(pi/2)*X + cos(pi/2)*Z
cp = ax.contourf( Zr, Xr, rdropzx, cmap='jet' )
fig.colorbar(cp) # Add a colorbar to a plot
ax.set_title('rdropzx (um) at ' + strMin + ' min' + strNotes)
ax.set_xlabel('x (m)')
ax.set_ylabel('z (m)')
#plt.grid()  
plt.savefig(strDir + 'rdropzx.png', dpi=300)
plt.show()

# *** Contour plots (x, tmin) for LWP and other variables at izMidCloud ***

# * Contour plot of LWP. *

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

# Contour plot of LWP vs time.
tlist = np.linspace(0, ntmin, ntmin)
#xlist = np.linspace(-W, W, nx)
xlist = np.linspace(0, W, nx)
X, T = np.meshgrid(xlist, tlist)
fig,ax=plt.subplots(1,1)
Xr = T # cos(pi/2)*X + sin(pi/2)*T
Tr = X # sin(pi/2)*X + cos(pi/2)*T
cp = ax.contourf( Tr, Xr, LWP, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot

if (bNotes):
    ax.set_title('LWP (g m$^{-2}$) at ' + strMin + ' min' + strNotes)
else:
    ax.set_title('LWP (g m$^{-2}$) at ' + strMin + ' min')
    
ax.set_xlabel('x (m)')
ax.set_ylabel('time (min)')
#plt.grid()  
plt.savefig(strDir + 'LWP.png', dpi=300)
plt.show()

# 1d plot of LWP at the end of the run.
plt.plot(x, LWP[ntmin-1], 'bo');    
plt.xlabel('X (m)')
plt.ylabel('g m$^{-2}$')
plt.title('LWP at ' + strMin + ' min' + strNotes)
plt.grid()
plt.show()

# Fraction of radiation transmitted through cloud after treatment.
sum = 0
for ix in range(nx):
    sum += np.exp(-0.156*LWP[ntmin-1][ix])
fRadTr = sum/nx
print('Fraction of radiation transmitted after treatment = ', fRadTr)

# * Contour plot of Rdrop (x, z = MidCloud, tmin). *

# Read in .csv file.
file = open(strDir + 'Rdrop_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
itmin = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        Rdrop[itmin][ix] = float(rows[itmin][ix])
    itmin += 1
    if (itmin == ntmin):
        break
file.close()

# Contour plot of Rdrop vs time.
tlist = np.linspace(0, ntmin, ntmin)
#xlist = np.linspace(-W, W, nx)
xlist = np.linspace(0, W, nx)
X, T = np.meshgrid(xlist, tlist)
fig,ax=plt.subplots(1,1)
Xr = T # cos(pi/2)*X + sin(pi/2)*T
Tr = X # sin(pi/2)*X + cos(pi/2)*T
cp = ax.contourf( Tr, Xr, Rdrop, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot
ax.set_title('Rdrop (um) at ' + strMin + ' min (izMidCloud)')
ax.set_xlabel('x (m)')
ax.set_ylabel('time (min)')
#plt.grid()  
plt.savefig(strDir + 'Rdrop.png', dpi=300)
plt.show()    

# * Contour plot of diff coeff vs time at ix = 0, iz = izMidCloud. *

# Read in .csv file.
file = open(strDir + 'DiffCoeff_' + strMin + '.csv')
csvreader = csv.reader(file)
rows = []
itmin = 0
for row in csvreader:
    rows.append(row)
    for ix in range(nx):
        D[itmin][ix] = float(rows[itmin][ix])
    itmin += 1
    if (itmin == ntmin):
        break
file.close()

# Contour plot of diffusion coefficient at (x = 0, z = MidCloud).
tlist = np.linspace(0, ntmin, ntmin)
xlist = np.linspace(0, W, nx)
X, T = np.meshgrid(xlist, tlist)
fig,ax=plt.subplots(1,1)
Xr = T # cos(pi/2)*X + sin(pi/2)*T
Tr = X # sin(pi/2)*X + cos(pi/2)*T
cp = ax.contourf( Tr, Xr, D, cmap = 'jet' )
fig.colorbar(cp) # Add a colorbar to a plot
ax.set_title('Diff Coeff (m$^2$ s$^{-1}$) at ' + strMin + ' min (izMidCloud)')
ax.set_xlabel('x (m)')
ax.set_ylabel('time (min)')
#plt.grid()  
plt.savefig(strDir + 'DiffCoeff.png', dpi=300)
plt.show()    
