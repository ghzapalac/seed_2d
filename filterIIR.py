#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created 11/17/25

@author: Geordie Zapalac

Low-pass Butterworth IIR digital filter.

"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import csv
import math
from scipy import interpolate
from IPython.display import set_matplotlib_formats
set_matplotlib_formats('svg')
pi = math.pi

""" 
Apply an IIR filter to the data.
ns = length of signal
nc = number of non-recursive coefficients c[i]
nd = number of recursive coefficients d[i]

Note the c[i] is summed from i=1 to i=m (not i=0 to i=m-1):
y(k) = c(1)*x(k) + c(2)*x(k-1) + ... + c(m)*x(k-m-1) +
       d(1)*y(k-1) + ... + d(n)*y(k-n)
"""
def applyIIR(x, p):
    nx = len(x)
    y = np.zeros(nx)
    
    # 3 pole low pass filter
    nc = 4
    nd = 3
    c = np.zeros(5)
    d = np.zeros(4)
    c[0] = 0
    d[0] = 0
    
    n0 = 1
    n1 = 3
    n2 = 3
    n3 = 1
    d0 =    p*p*p + 2*p*p + 2*p + 1
    d1 = -3*p*p*p - 2*p*p + 2*p + 3
    d2 =  3*p*p*p - 2*p*p - 2*p + 3
    d3 =   -p*p*p + 2*p*p - 2*p + 1
    c[1] = n0/d0
    c[2] = n1/d0
    c[3] = n2/d0
    c[4] = n3/d0
    d[1] = -d1/d0
    d[2] = -d2/d0
    d[3] = -d3/d0    
    
    for k in range(0, nx):
        # Sum recursive terms
        for i in range(1, nc+1):
            if (k-i > 0):
                y[k] += c[i]*x[k-i+1]
        # Sum non-recursive terms
        if (nd > 0):
            for i in range(1, nd+1):
                if (k-i > 0):
                    y[k] += d[i]*y[k-i]
    
    return y 

""" 
Filter the vector v.  
The integer p adjusts the frequencey response: higher p = more filtering.
Usage: vf = filter(v, p)
The causal recursive filter is from: www.apicsllc.com/apics/Sr_3/Sr_3.htm.
The vector v is extended linearly by m points on either side to remove 
edge effects from the filtered vector.
"""
def filter(v, p):
    bDiag = False
    
    n = len(v)
    m = int(n/2)
    nx = n + 2*m
    vf = np.zeros(n)
    vx = np.zeros(nx)
    x = np.linspace(0, nx-1, nx)
    vx[m:m+n] = v
    
    # Linear fit to the first ns points of the vector.
    ns = 20
    xs = np.linspace(m, m + ns - 1, ns)
    cf = np.polyfit(xs, v[0:ns], 1)
    vx[0:m+2] = np.polyval(cf, x[0:m+2])

    if (bDiag):
        plt.scatter(x[0:m+50], vx[0:m+50], color = 'blue')
        plt.scatter(x[0:m+2], vx[0:m+2], color = 'red')
        #plt.xlim([200, 220])
        plt.title('Left extension of vector')
        plt.show()
       
    # Linear fit to the last ns points of the vector.
    ns = 20
    xs = np.linspace(m + n - ns, m + n - 1, ns)
    cf = np.polyfit(xs, v[n-ns:n], 1)
    vx[m+n:nx] = np.polyval(cf, x[m+n:nx])

    if (bDiag):
        plt.scatter(x[nx-m-50:nx], vx[nx-m-50:nx], color = 'blue')
        plt.scatter(x[nx-m:nx], vx[nx-m:nx], color = 'red')
        #plt.xlim([200, 220])
        plt.title('Right extension of vector')
        plt.show()
     
    # Diagnostic plot: extended array.
    if (bDiag):
        ipt = np.linspace(1,nx,nx)
        plt.scatter(ipt,vx,color='blue')   
        plt.show()     
    
    # Filter extended array.
    vxf = applyIIR(vx, p)
    
    if (bDiag):
        plt.plot(ipt,vxf,color='magenta')   
        plt.show()       
    
    # Select the segment that is the original v.
    for i in range(0, n):
        vf[i] = vxf[i + m]

    # Shift the vector by p.
    vfsh = np.zeros_like(vf)
    for i in range(n-p):
        vfsh[i] = vf[i+p]
    for i in range(p):
        vfsh[n-p+i] = vxf[m+n+i]
        
    if (bDiag):
        ipt = np.linspace(1, n, n)
        plt.scatter(ipt, v, color = 'magenta')
        plt.plot(ipt, vfsh, color = 'blue')
        #plt.xlim([0, 30])
        plt.show()
    
    return vfsh
    
""" Read .csv file with two columns and no header """
def readCsvFile(strPath):
    file = open(strPath)
    csvreader = csv.reader(file)
    rows = []
    for row in csvreader:
        rows.append(row)
    file.close()

    x = []
    y = []
    for k in range(0, len(rows)):
        x.append(float(rows[k][0])) 
        y.append(float(rows[k][1]))
    return x, y

""" Write .csv file with two columns and no header """
def writeCsvFile(strPath, x, y):
    with open(strPath, 'w', newline='') as f:
        wr = csv.writer(f)
        for i in range(len(x)):
            wr.writerow([str(x[i]), str(y[i])])

""" Test harness for filter using ARM data """
def main():
    
    pfilter = 3
    
    strPath = 'csvData/nsasondewnpnC1.b1.20241102.110400.custom.csv'
    zmax = 2000.
    
    df = pd.read_csv(strPath)

    z0 = df['alt'].values
    T0 = df['tdry'].values
    p0 = 1000*df['pres'].values
    rh0 = df['rh'].values
    
    z = z0[z0 < zmax]
    T = T0[z0 < zmax]
    p = p0[z0 < zmax]
    rh = rh0[z0 < zmax]
    
    Tf = filter(T, 3)
    
    plt.scatter(z, T, color = 'blue')
    plt.plot(z, Tf, color = 'red')
    plt.show()

if __name__ == "__main__":
    main()