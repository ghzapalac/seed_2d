//
//  diffuseSettle.hpp
//  seed2d
//
//  Created by Account on 8/20/23.
//  Copyright © 2023 Geordie Zapalac. All rights reserved.
//

#ifndef diffuseSettle_hpp
#define diffuseSettle_hpp

#include <stdio.h>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>
#include <ctime>
#include "cloud.hpp"

using namespace std;

class diffuseSettle: public cloud
{
public:
    diffuseSettle(double dt, int ntbins, int nzbins, int nxbins, int nrbins) : cloud(dt, nzbins, nxbins), nt(ntbins), nr(nrbins) { }
    ~diffuseSettle() { }
    
    const string strDir = "ArcticCooling/Simulations/";
    const string strDirCsv = "ArcticCooling/Simulations/csvSeed2d/";
    const double pi = 3.14159265;
    
    int nt;
    const int nr;
    const int ntmin = int(round(nt*dt/60+1));
    
    int ns0 = nt - 1; // Create csv files after ns0 iterations at end of simulation.
    int ns = (int)((1/dt)*60); // Create csv files after ns iterations: (1/dt) * seconds.
    int nsPlot = ns; // Time-slice of Rdist at nsPlot seconds.
    
    const int iz_pltRt = izMidCloud; // Rt_plt z location.
    const int ix_pltRt = 2; // Rt_plt x-location.
 
    // Initial number of ice crystals per cubic meter for Hb < z < Ht, if not using curtain.
    const double C0 = 1e5;
 
    // Curtain: dry ice sublimation array.
    bool bCurtain = true; // Dry ice curtain if true.
    double* dryIceCurtain;
    //int nz0 = 26; // Baseline vertical grid aligned with dry ice sublimation array.
    //double dz0 = Hs/(double)(nz0-1); // Baseline vertical grid aligned with dry ice sublimation array.
    const double iceCrystalsPerKg = 1e15; // Ice crystals per kg of dry ice pellets.
    
    //const double OneHalf_kgPerKm = 1.0; // 0.5 * kg of dry ice pellets deployed per km (symmetry at x=0).
    //const double OneHalf_kgPerKm = 1.0; // For tandem x-advection simulation: the total dry ice per curtain not half.
    //double crystalsPerMeter = 0.001 * iceCrystalsPerKg * OneHalf_kgPerKm;
    
    // If the curtain is deployed at x = 0 (symmetry at x = 0) then kgPerKm represents half the total dry ice.
    const double kgPerKm = 1.0;
    double crystalsPerMeter = 0.001 * iceCrystalsPerKg * kgPerKm;
    
    // Location in x where dry ice is deployed.
    //int ixCurtain = 0; // dUxdz = 0.
    int ixCurtain = int( (nx-1)/2 ); // dUxdz > 0, usually in the center of the domain.
    int ixCurtain2 = 0; // Usually set to 0 with periodic B.C.s, but needs to be defined here.

    vector<double> z0;

    double dr = 100e-6/(double)nr; // dr = 50 um / nr.
    
    double Nd; // Number of droplets/m3 in cloud before it evaporates (typically 1e8).
    int mz; // Number of iz grid nodes affected by cloud droplets.
    
    vector<double> t;
    vector<double> tmin;

    double** C;
    double** Cnext;
    double** E;
    double** Enext;
    
    double*** Rdist;
    double*** RdistNext;
    
    double* R;
    double* RdistNext_izix;
    double* RdistNext_izixL;
    double* RdistNext_izixR;
    double* RdistNextf_izix; // If applying a median filter.
    bool bMedianFilter_Rdist = false; // True if applying a median filter to Rdist.
    
    double** Vzr; // Magnitude of settling velocity in z-direction.
    double* Mr;
    
    double** Mizx; // Mass of generated ice crystals in each cell.
    
    double** Rwidth;
    double** Rpeak;
    
    double** EL;
    
    // Contour plots over the domain (x, t=minutes).
    double** E_MidCloud_plt;
    double** D_MidCloud_plt;
    double** rdrop_MidCloud_plt;
    double** LWP_plt;
    double** Ni_plt;
    
    double** Rt_plt;  // Rdist at one [iz] bin.
    double** Rtf_plt; // After median filter.
    
    void init();
    void genCsv(int khr);
    
    void runSim();
    void runSim(string strUnitsR); // strUnitsR = "R_nm" or "R_um".
    void runSim(int nt0); // Rebin logR after nt0 steps.
    
    double csvRdist(int iz, double* R, double*** Rdist, string strfn);
    
    void xyCsv(double* x, double* y, int n, string strFn); // Create a csv file for a single vector.
    void plotAllz(string strSec); // Create csv files for z-dependent variables after strSec seconds.
};

#endif /* diffuseSettle_hpp */
