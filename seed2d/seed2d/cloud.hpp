//
//  cloud.hpp
//  seed1d
//
//  Created by Geordie Zapalac on 1/12/23.
//  Copyright © 2023 Geordie Zapalac. All rights reserved.
//

#ifndef cloud_hpp
#define cloud_hpp

#include <stdio.h>
#include <math.h>
#include <vector>
#include <stdio.h>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>

#include "matrix.hpp"
#include "LowPassFilter.hpp"

using namespace std;

class cloud
{
public:
    cloud(double dtStep, int nzbins, int nxbins) : dt(dtStep), nz(nzbins), nx(nxbins) { }
    ~cloud() { }
    
    bool bPullCloud = true;
    const string strState = "ArcticCooling/Simulations/armClouds/state-20241102-1104_eps3E-4_Pellet4mm_dz50m.csv";
    
    bool bAdvection = true;
    
    const string strDir = "ArcticCooling/Simulations/";
    const string strDirCsv = "ArcticCooling/Simulations/csvSeed2d/";

    const double pi = 3.14159265;
    
    // These are overwritten for ARM data.
    double Hs = 500; // Height of source and domain.
    double Ht = 440; // Calculated height of top of liquid droplet cloud.  RH(z<Ht) > 100%.
    double Hb = 300; // Approximate and target height of bottom of liquid droplet cloud.
    double Hib= 400; // Inversion base.

    const double dt;
    int nz; // Can't be const since it's assigned in pullState().
    int nx;
    //const double dz = Hs/(double)(nz-1);
    //double dz = 10.;
    
    //double dz = 25.; // ARM data.
    double dz = 50.; // ARM data with coarse binning.
    
    // dx = dz for dUxdz = 0 and dt = 0.5 s; dx = 20*dz for dUxdz = 0.01/s and dt = 2.0.
    //double dx = dz;
    double dUxdz = 0; // 0.01 = (1 m/s)/(100 m)  Overwritten by ARM data.
    //double dx = 20*dz;
    double dx = 4*dz; // Arm data with dz = 25.  dx = 100. (For dz = 50 dx = 200)
    //double dUxdz = 0.01; // 0.01 = (1 m/s)/(100 m)  Overwritten for ARM data.
    
    double* z;
    double* x;
    const double dy = 1; // Mnemonic: this is a 2d simulation.
    
    // izHb and izHt are overwritten if bPullCloud = true.
    //int izMidCloud = (int)( ( Hb + 0.5*(Ht - Hb) ) / dz );
    //int izMidCloud = 35; // dz = 25
    int izMidCloud = 18; // dz = 50
    int ixMidCloud = 5;
    //int ixMidCloud = 0;
    int izHb = (int)round( Hb / dz );
    int izHt = (int)round( Ht / dz );
    
    // Physical constants
    double Ru = 8.314; // Universal gas constant (J/(mol-K)).
    double Ls = 2838000.; // Latent heat of sublimation (J/kg), nearly constant for Tc < 0.
    double rhoIce = 917.; // Density of ice (kg/m3)
    double rhoLiq = 994.; // Density of liquid water (kg/m3) at -20 C (approximate as independent of T).
    double kgMol = 18.015e-3; // Molecular weight of water (kg/mol)
    double mu = 1.635e-5; // Dynamic viscosity of air at -16 C (kg/(m-s))
    double g = 9.8067; // Acceleration of gravity (m/s2)
    double Tfp = 273.15; // Temperature (K) at the Freezing Point of water.
    double Rd = 287.0; // Specific gas costant for dry air ( J/(kg-K) ).
    double Rv = 461.5; // Specific gas costant for water vapor ( J/(kg-K) ).
    double RdOverRv = 0.622; // Rd/Rv = (molecular weight water)/(molecular weight air).
    double Cpd = 1005.; // Specific heat of dry air at const pressure (J/(kg-K)).
    double Cpv = 1870.; // Specific heat of water vapor at const pressure (J/(kg-K)).
    double Cpliq = 4184; // Specific heat of liquid water (J/(kg-K)).
    double kappa = 0.286; // Rd/Cpd
    double As = 2.53e11; // For estimation of saturation vapor pressure (Rogers and Yau p. 14).
    double Bs = 5420.;   // For estimation of saturation vapor pressure (Rogers and Yau p. 14).

    // Turbulent kinetic energy dissipation rate and horizontal velocity shear.
    double Rf = 0.29; // Rf = 0.29 for Ri = 0.25, assuming Prt = 0.85.
    double gamma = Rf/(1. - Rf); // Mixing efficiency.
    double epsG = 3e-5; // Ice-only cloud (m2/s3).
    double epsFree = 1e-6; // Free troposphere or clear sky (m2/s3).
    double epsBL0 = 5e-4; // Initial boundary layer (m2/s3).
    double epsSurf0 = 0.75e-3; // Initial value at surface (m2/s3).
    double Wsf = 40.; // Width of transition region at surface (m).
    double Wib = Hs - Hib; // Width of transition region above Hib (m).
    
    double ke = 0.156; // Mass extinction coefficient for cloud (m2/g)
    double rdrop0 = 10e-6; // Initial cloud liquid droplet radius
    double NdropCloud = 1e8; // Cloud droplets / m3 in liquid layer.  OBSOLETE
    double kgPerDroplet = 4.*pi*rdrop0*rdrop0*rdrop0*rhoLiq/3.; // 4.164e-12 kg for rdrop0 = 10 um.
    double rhDroplet = 100.3; // Threshold relative humidity (%) to condense 10 um droplets onto CCN.
    
    // Liquid water profile (g/m2).
    double LWP0;
    double* LWPx;
    void calcLWP();
    
    // State definition, state update, and state vectors of the 1d cloud.
    void allocateCloudArrays();
    void pullState();
    void defineStateDry();
    void defineState();
    void updateState(double** E, double** Mi);
    void updateState_prev(double** E, double** Mi); // Previous version from 12/17/25.2
    
    // Initialize the absolute humidity.
    void calcQv();
    void initQv(string strQv0, bool bReadQv0);
    
    // These vectors are not updated and therefore independent of x.
    double* pz; // Pressure (Pa).
    double* Tz; // Temperature (K).
    double* TCelsiusz; // Temperature (C).
    double* Lvz; // Latent heat of vaporization (J/kg).
    double* wls0z; // Mixing ratio at t = 0 for water and ice (kg water/kg dry air).
    double* rhz0; // Save rhz at t = 0.
    double* eps0z; // Epsilon at t = 0 (m2/s3).
    double* QvSatLiqz; // Vapor pressure density at saturation of liquid water.
    double* QvSatIcez; // Vapor pressure density at saturation of ice.
    double* ThetaDryz; // Dry air potential temperature (K).
    double* dThetaDry_dz; // Derivative of potential temperature for dry air (K/m).
    double* UxRelz; // Horizontal velocity relative to velocity at the surface (m/s).
   
    // More 1d vectors, defined for pulling ARM data.
    double* rhz;
    double* Qvz;
    double* qz;
    double* Ndz;
    double* rdropz;
    double* Mdz;
    double* wlsz;
    double* ThetaEz;
    double* dUdz;
    double* ThetaEz_dz;
    double* Nz;
    double* Nsqz;
    double* wspdz;
    double* epsz;
    double* Kz;
    double* Kzn;
    double* curtain;
    
    // These vectors are updated after each step and therefore depend on x.
    double** Tczx; // Isentropic condensation temperature (K).
    double** wzx;  // Mixing ratio (kg water vapor / kg dry air).
    double** qzx;  // Specific humidity (kg water vapor / kg moist air).
    double** rhzx; // Relative humidity (%).
    double** Ndzx; // Cloud droplet number density (number/m3).
    double** Qvzx; // Water vapor density (kg/m3), called E in diffuseSettle1d.
    double** rdropzx; // Liquid droplet radius (m).
    double** Mdzx; // Total liquid droplet mass in each cell.
    
    double** wlszx; // Mixing ratio for liquid water and ice (kg water/kg dry air).
    double** ThetaEzx; // Equivalent potential temperature (K).
    double** dThetaEzx_dz; // Derivative of potential temperature (K/m).
    double** Nsqzx; // Square of Brunt-Vaisala frequency (1/s2).
    double** Nzx; // Brunt-Vaisala frequency (1/s).
    double** epszx; // Turbulent energy dissipation rate (m2/s3).
    double** Dzx; // Eddy diffusion coefficient (m2/s).
    
    // Initialization of Qvzx and the "Courant numbers".
    double** QvzxNext; // Qvzx for the next time step (kg/m3).
    double** azx; // Courant number * 1/4.
    double** azxX; // Dzx[iz][ix]*dt/(dx*dx)
    double** azxZ; // Dzx[iz][ix]*dt/(dz*dz)
    
    // Conversion functions with T in K.
    double T_to_Lv(double T);
    double T_to_Qd(double T, double p);
    
    double Ndrop_to_wls(double Ndrop, double rdrop, double T, double p); // BECOMING OBSOLETE
    double mLiq_and_mIce_to_wls(double mLiq, double mIce, double T, double p); // BECOMING OBSOLETE
    double calcWls(double massDroplets, double massIceCrystals, double T, double p);
                   
    double Qv_to_e(double Qv, double T);
    double e_to_Qv(double e, double T);
    double q_to_e(double q, double p);
    double e_to_q(double e, double p);
    double T_to_es(double T);
    double T_to_ei(double T);
    double q_to_rh(double q, double T, double p);
    double q_to_Qv(double q, double T, double p);
    double rh_to_Qv(double rh, double T);
    double Qv_to_rh(double Qv, double T);
    double Qv_to_Qd(double Qv, double T, double p);
    double Qv_to_w(double Qv, double T, double p);
    double e_to_rh(double e, double T);
    double rh_to_e(double rh, double T);
    double rh_to_w(double rh, double T, double p);
    double rh_to_ws(double T, double p); // Compute at rhDroplet.
    double rh_to_q(double rh, double T, double p);
    
    double calcTc(double T, double p, double w);
    double calcThetaE(double T, double p, double rh, double Le); // Calculate equivalent potential temperature.
    double calcThetaDry(double T, double p); // Calculate potential temperature for dry air.
    double calcThetaE_AMS(double T, double p, double q, double wls); // Legacy from AMS Glossary.
    
    // Functions with T in C.  Tc not to be confused with isentropic condensation temperature.
    double rhoAir(double Tc, double p);
    double eLsat(double Tc);
    double eIsat(double Tc);
    double Si(double Tc, double e);
    double kAir(double Tc);
    double Dw(double Tc);
    double dmdtIce(double radius, double Tc, double e, double p);
    double WaterVaporConcToVaporPressure(double E, double Tc);
    double VaporPressureToWaterVaporConc(double e, double Tc);
    double Vs(double radius, double Tc, double p);
    
    double IceCrystalNumberConcToDensity(double C, double radius);
    
    // Numerical functions.
    void linfit(double* x, double* y, int n, double* xfit, int nfit, double* yfit); // Output: yfit.
    
    // 1-d median filter over 3 bins: input = y, output = yf.
    void medianFilter3(double* y, double* yf, int n);
    
    // 2-d median filter over 9 bins: input = A, output = Af.
    void medianFilter3x3(double** A, double** Af, int nz, int nx);
};

#endif /* cloud_hpp */
