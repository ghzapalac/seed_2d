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
    double dt = 0.5; // Time step of simulation (s).
    int nt = (int)(60/dt)*60 + 1; // Number of time steps: 1/dt(s) * 60 s/min * minutes + 1.
    int nr = (int)(4000./dt); // Width of radius bin = 100 microns / nr.
    int nz, nx; 
    bool bFineGrid = true;
    if (bFineGrid) 
    {
        nz = 51;
        nx = 51;
    } else
    {
        nz = 26;
        nx = 11;  // W = 200 m.
    }
    
    diffuseSettle difSet(dt, nt, nz, nx, nr);
    difSet.init();
    difSet.runSim();
    
    return 0;
}
