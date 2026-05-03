//
//  main.cpp
//  C++ version of seed2d
//  Units are always mks: kg, m, s, J, Pa, degrees C.
//
//  Originally created by Geordie Zapalac on 1/22/23.
//  Updated on 2/10/25.
//  Copyright © 2023 Geordie Zapalac. All rights reserved.
//
// 2D diffusion of water vapor from the top of the domain and the ice pack.
// Both the top of the ice pack and the top of the domain fix E[iz][ix] = ei(z=0).
// The coordinate z increases from the surface pointing up.
//
// |                |                     |                        |
// |                |                     |                        |
// |                |                     |                        |
// Ice pack         Bottom of droplets    Top of droplets          Top of domain
// z = 0 (E = ei0)  z = Hb                z = Ht >~ Hib            z = Hs
//
// See bergeron.py for the polynomial fits for eIsat and kAir.

// Gridding definitions are both here and in cloud.hpp.  The gridding is dictated by the vertical dimension
// of the cloud, the rate of lateral spreading under windy conditions, the increased radial binning dr required
// if the time step dt is reduced, and the Courant numbers for both the vertical and lateral directions.
//
// High Arctic cloud: zmax = 500 m, dz = 10 m, nz = 51, dt = 0.5 s, nr = 8000.
//      Windless: dx = dz, nx = 21, Windy: dx = 20*dz or 10*dz, nx = 51 or 101.
// Utqiagvik ARM cloud: zmax = 1500 m, dz = 25 m, nz = 61, dt = 1.0 s, nr = 4000.
//      Windy only: dx = 4*dz, nx = 101.
//
// Coarse (fast) ARM gridding: dz = 50, nz = 31, dt = 4.0 s, nr = 1000.
//      Windy only: dx = 4*dz, nx = 51.

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <math.h>
#include <unistd.h>
#include <vector>
#include <ctime>
#include "cloud.hpp"
#include "diffuseSettle.hpp"

using namespace std;

int main(int argc, const char * argv[])
{
    bool bFineGrid = false;
    int min = 60;
    
    double dt = 4.0; // Time step of simulation (s). (Usually 0.5; dt = 2.0 if nr = 2000)
    int nt = (int)(60/dt)*min + 1; // Number of time steps: 1/dt(s) * 60 s/min * minutes + 1.
    int nr = (int)(4000./dt); // Width of radius bin = 100 microns / nr.
    int nz, nx;

    // ARM data: zmax = 1500 m and xmax = 10,000 m, with dx = 4 * dz (windy only).
    //      bFineGrid for dz = 25 m with dt = 1 s, nz = 61, and nx = 101.
    //      !bFineGrid for dz = 50 m with dt = 4 s, nz = 31, and nx = 51.
    // High-Arctic cloud: zmax = 500 m and dz = 10 m with dt = 0.5 s (bFineGrid only).
    //      Windless: dx = dz with nx = 21 and xmax = 200 m.
    //      Windy: dx = 20 * dz with nx = 51 and xmax = 10000 m.
    if (bFineGrid)
    {
        nz = 61; // zmax = 1500 with dz = 25.  If not ARM: nz=51 with dz = 10 for both windless and windy.
        nx = 101; // xmax = 10,000 with dx = 100.  If not ARM: nx=21 for windless (dz=dx), nx=51 for windy (dz=20*dx).
    } else
    {
        nz = 31;
        nx = 51;
    }
    
    diffuseSettle difSet(dt, nt, nz, nx, nr);
    difSet.init();
    difSet.runSim();
    
    return 0;
}
