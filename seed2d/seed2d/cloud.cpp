//
//  cloud.cpp
//  seed1d
//
//  Created by Geordie Zapalac on 1/12/23.
//  Copyright © 2023 Geordie Zapalac. All rights reserved.
//

#include "cloud.hpp"

// Pull cloud state data generated from ARM measurements using ../ARM/plotarm.py.
// This function replaces allocateCloudData(), defineStateDry(), and defineState().
// Whether pulling ARM data or not, updateState() is used during the simulation.
void cloud::pullState()
{
    // Count the rows to get nz and pull the constants for the cloud vertical dimensions and epsilon.
    nz = 0;
    ifstream fstate0(strState);
    if (fstate0.is_open())
    {
        string line;
        while (getline(fstate0, line)) ++nz;
    } --nz; // Don't count the header.
    fstate0.close();
    
    // Allocate the 1d arrays.
    z = new double [nz];
    pz = new double [nz];
    Tz = new double [nz];
    UxRelz = new double [nz];
    TCelsiusz = new double [nz];
    rhz = new double [nz];
    Lvz = new double [nz];
    wlsz = new double [nz];
    epsz = new double [nz];
    QvSatLiqz = new double [nz];
    QvSatIcez = new double [nz];
    ThetaDryz = new double [nz];
    dThetaDry_dz = new double [nz];
    Qvz = new double [nz];
    qz = new double [nz];
    Ndz = new double [nz];
    rdropz = new double [nz];
    Mdz = new double [nz];
    dUdz = new double [nz];
    ThetaEz = new double [nz];
    ThetaEz_dz = new double [nz];
    Nz = new double [nz];
    Nsqz = new double [nz];
    wspdz = new double [nz];
    epsz = new double [nz];
    Kz = new double [nz];
    Kzn = new double [nz];
    curtain = new double [nz];
    
    // Pull the 1d arrays from plotarm.py.
    ifstream fstate(strState);
    if (fstate.is_open())
    {
        string str_index;
        string str_z;
        string str_pz;
        string str_Tz;
        string str_TCelsiusz;
        string str_rhz;
        string str_Qvz;
        string str_qz;
        string str_QvSatLiqz;
        string str_QvSatIcez;
        string str_wspdz;
        string str_UxRelz;
        string str_dUdz;
        string str_Ndz;
        string str_rdropz;
        string str_Mdz;
        string str_wlsz;
        string str_Lvz;
        string str_ThetaEz;
        string str_dThetaEz_dz;
        string str_Nz;
        string str_Nsqz;
        string str_epsz;
        string str_Kz;
        string str_Kzn;
        string str_curtain;
        
        string str_Hb;
        string str_Hib;
        string str_Hs;
        string str_Wib;
        string str_epsBL0;
        string str_epsFree;
        string str_epsG;
        
        string line;
        getline(fstate, line); // Skip over header.
        while (getline(fstate, line))
        {
            stringstream ss(line);
            getline(ss, str_index, ',');
            getline(ss, str_z, ',');
            getline(ss, str_pz, ',');
            getline(ss, str_Tz, ',');
            getline(ss, str_TCelsiusz, ',');
            getline(ss, str_rhz, ',');
            getline(ss, str_Qvz, ',');
            getline(ss, str_qz, ',');
            getline(ss, str_QvSatLiqz, ',');
            getline(ss, str_QvSatIcez, ',');
            getline(ss, str_wspdz, ',');
            getline(ss, str_UxRelz, ',');
            getline(ss, str_dUdz, ',');
            getline(ss, str_Ndz, ',');
            getline(ss, str_rdropz, ',');
            getline(ss, str_Mdz, ',');
            getline(ss, str_wlsz, ',');
            getline(ss, str_Lvz, ',');
            getline(ss, str_ThetaEz, ',');
            getline(ss, str_dThetaEz_dz, ',');
            getline(ss, str_Nz, ',');
            getline(ss, str_Nsqz, ',');
            getline(ss, str_epsz, ',');
            getline(ss, str_Kz, ',');
            getline(ss, str_Kzn, ',');
            getline(ss, str_curtain, ',');
            
            getline(ss, str_Hb, ',');
            getline(ss, str_Hib, ',');
            getline(ss, str_Hs, ',');
            getline(ss, str_Wib, ',');
            getline(ss, str_epsBL0, ',');
            getline(ss, str_epsFree, ',');
            getline(ss, str_epsG, ',');
            
            int iz = stoi(str_index);
            if (iz == 0)
            {
                Hb = stod(str_Hb);
                Hib = stod(str_Hib);
                Hs = stod(str_Hs);
                Wib = stod(str_Wib);
                epsBL0 = stod(str_epsBL0);
                epsFree = stod(str_epsFree);
                epsG = stod(str_epsG);
            }
            z[iz] = stod(str_z);
            pz[iz] = stod(str_pz);
            Tz[iz] = stod(str_Tz);
            TCelsiusz[iz] = stod(str_TCelsiusz);
            rhz[iz] = stod(str_rhz);
            Qvz[iz] = stod(str_Qvz);
            qz[iz] = stod(str_qz);
            QvSatLiqz[iz] = stod(str_QvSatLiqz);
            QvSatIcez[iz] = stod(str_QvSatIcez);
            wspdz[iz] = stod(str_wspdz);
            UxRelz[iz] = stod(str_UxRelz);
            dUdz[iz] = stod(str_dUdz);
            Ndz[iz] = stod(str_Ndz);
            rdropz[iz] = stod(str_rdropz);
            Mdz[iz] = stod(str_Mdz);
            wlsz[iz] = stod(str_wlsz);
            Lvz[iz] = stod(str_Lvz);
            ThetaEz[iz] = stod(str_ThetaEz);
            ThetaEz_dz[iz] = stod(str_dThetaEz_dz);
            Nz[iz] = stod(str_Nz);
            Nsqz[iz] = stod(str_Nsqz);
            epsz[iz] = stod(str_epsz);
            Kz[iz] = stod(str_Kz);
            Kzn[iz] = stod(str_Kzn);
            curtain[iz] = stod(str_curtain);
        }
    }
    fstate.close();
    
    // Determine the cloud base and top from Ndz.  (I also get these values from the .csv file.)
    for (int iz = 0; iz < nz; ++iz)
    {
        if ( (Ndz[iz-1] == 0) && (Ndz[iz] > 0) )
        {
            izHb = iz;
            Hb = z[iz];
        }
        if ( (Ndz[iz] > 0) && (Ndz[iz+1] == 0) )
        {
            izHt = iz;
            Ht = z[iz];
        }
    }
    Hs = z[nz-1];
    izMidCloud = (int)( ( Hb + 0.5*(Ht - Hb) ) / dz );
    ixMidCloud = 2;
    
    // Initialization of the horizontal grid.
    x = new double [nx];
    for (int ix = 0; ix < nx; ++ix) x[ix] = (double)ix*dx;

    // Allocate the 2d state vectors.
    rhzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) rhzx[iz] = new double [nx];
    
    Ndzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Ndzx[iz] = new double [nx];
    
    rdropzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) rdropzx[iz] = new double [nx];

    Mdzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Mdzx[iz] = new double [nx];
    
    qzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) qzx[iz] = new double [nx];
 
    wzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) wzx[iz] = new double [nx];
    
    Tczx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Tczx[iz] = new double [nx];
    
    Qvzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Qvzx[iz] = new double [nx];
    
    QvzxNext = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) QvzxNext[iz] = new double [nx];
    
    wlszx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) wlszx[iz] = new double [nx];
    
    ThetaEzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) ThetaEzx[iz] = new double [nx];
    
    dThetaEzx_dz = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) dThetaEzx_dz[iz] = new double [nx];
    
    Nsqzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Nsqzx[iz] = new double [nx];
    
    Nzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Nzx[iz] = new double [nx];
    
    epszx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) epszx[iz] = new double [nx];
    
    Dzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Dzx[iz] = new double [nx];
    
    azx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azx[iz] = new double [nx];
    
    azxX = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azxX[iz] = new double [nx];
    
    azxZ = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azxZ[iz] = new double [nx];
    
    // Fill 2d arrays with 1d arrays.
    for (int ix = 0; ix < nx; ++ix)
    {
        for (int iz = 0; iz < nz; ++iz)
        {
            rhzx[iz][ix] = rhz[iz];
            Qvzx[iz][ix] = Qvz[iz];
            qzx[iz][ix] = qz[iz];
            Ndzx[iz][ix] = Ndz[iz];
            rdropzx[iz][ix] = rdropz[iz];
            wlszx[iz][ix] = wlsz[iz];
            Mdzx[iz][ix] = Mdz[iz];
            ThetaEzx[iz][ix] = ThetaEz[iz];
            Nzx[iz][ix] = Nz[iz];
            Nsqzx[iz][ix] = Nsqz[iz];
            epszx[iz][ix] = epsz[iz];
            Dzx[iz][ix] = Kz[iz];
        }
    }
    
    // Liquid water path.
    LWP0 = 0.;
    LWPx = new double [nx];
    for (int iz = 0; iz < nz; ++iz) LWP0 += 1000.*Ndz[iz]*kgPerDroplet*dz;
    for (int ix = 0; ix < nx; ++ix) LWPx[ix] = LWP0;
    
    // Courant number / 4.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            azxX[iz][ix] = Dzx[iz][ix] * dt / (dx * dx);
            azxZ[iz][ix] = Dzx[iz][ix] * dt / (dz * dz);
        }
    }
}

// The functions allocateCloudArrays(), defineStateDry(), and defineState() are executed if not
// pulling ARM data.

// Allocate all the cloud arrays.
void cloud::allocateCloudArrays()
{
    // Initialization of the vertical grid.
    z = new double [nz];
    for (int iz = 0; iz < nz; ++iz) z[iz] = (double)iz*dz;
    
    // Initialization of the horizontal grid.
    x = new double [nx];
    for (int ix = 0; ix < nx; ++ix) x[ix] = (double)ix*dx;

    // Liquid water profile.
    LWPx = new double [nx];
    
    // Allocate (almost) all the 1d state vectors.
    pz = new double [nz];
    Tz = new double [nz];
    UxRelz = new double [nz];
    TCelsiusz = new double [nz];
    rhz0 = new double [nz];
    Lvz = new double [nz];
    wls0z = new double [nz];
    eps0z = new double [nz];
    QvSatLiqz = new double [nz];
    QvSatIcez = new double [nz];
    ThetaDryz = new double [nz];
    dThetaDry_dz = new double [nz];
    
    // Allocate more 1d state vectors for pulling ARM data.
    rhz = new double [nz];
    Qvz = new double [nz];
    qz = new double [nz];
    Ndz = new double [nz];
    Mdz = new double [nz];
    wlsz = new double [nz];
    dUdz = new double [nz];
    ThetaEz = new double [nz];
    ThetaEz_dz = new double [nz];
    Nz = new double [nz];
    Nsqz = new double [nz];
    wspdz = new double [nz];
    epsz = new double [nz];
    Kz = new double [nz];
    
    // Allocate 2d state vectors.
    rhzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) rhzx[iz] = new double [nx];
    
    Ndzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Ndzx[iz] = new double [nx];
    
    rdropzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) rdropzx[iz] = new double [nx];

    Mdzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Mdzx[iz] = new double [nx];
    
    qzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) qzx[iz] = new double [nx];
 
    wzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) wzx[iz] = new double [nx];
    
    Tczx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Tczx[iz] = new double [nx];
    
    Qvzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Qvzx[iz] = new double [nx];
    
    QvzxNext = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) QvzxNext[iz] = new double [nx];
    
    wlszx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) wlszx[iz] = new double [nx];
    
    ThetaEzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) ThetaEzx[iz] = new double [nx];
    
    dThetaEzx_dz = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) dThetaEzx_dz[iz] = new double [nx];
    
    Nsqzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Nsqzx[iz] = new double [nx];
    
    Nzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Nzx[iz] = new double [nx];
    
    epszx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) epszx[iz] = new double [nx];
    
    Dzx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Dzx[iz] = new double [nx];
    
    azx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azx[iz] = new double [nx];
    
    azxX = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azxX[iz] = new double [nx];
    
    azxZ = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) azxZ[iz] = new double [nx];
}

// Define the thermodynamic state and the turbulence state for the cloud for dry air.
// This provides a z-dependendent diffusion coefficient Dz, required to calculate the
// first estimate of the absolute humidity Qvz.
// Vectors always independent of humidity that are also provided here: pz, Tz, Tcz, epsz, eps0z.
void cloud::defineStateDry()
{
    // Pressure vs z is an approximation and independent of cloud vs clear.
    // Pressure data from Jacobson Appendix B.1: p[Pa] vs meters AGL.
    // Standard atmosphere (25 C at surface).
    double zdata[] = {0., 100., 200., 300., 400., 500.};
    double pdata[] = {101325., 100120., 98945., 97772., 96611., 95461.};
    double* zdat = new double [6];
    double* pdat = new double [6];
    for (int i = 0; i < 6; ++i)
    {
        zdat[i] = zdata[i];
        pdat[i] = pdata[i];
    }
    linfit(zdat, pdat, 6, z, nz, pz);
    
    int izHib = int(round(Hib/dz));
    
    // Temperature (K).
    // Inversion for z < Hib.  Temperature increases back to the surface temperature for Hib < z < Hs.
    double dTinv = 2.4; // Inversion strength (K, > 0).
    double T0 = -14.0 + Tfp;
    double Tib = T0 - dTinv;
    double dTdz = ( Tib - T0 ) / Hib; // Lapse rate beneath inversion base.
    for (int iz = 0; iz < izHib; ++iz) Tz[iz] = T0 + dTdz * z[iz];
    
    // Above Hib, use a cubic polynomial for Tz.
    double zpt[] = {Hib, Hib + 0.2*(Hs - Hib), Hib + 0.8*(Hs - Hib), Hs};
    double Tpt[] = {Tib, Tib + 0.50*dTinv, Tib + 0.98*dTinv, Tib + dTinv};
    matrix mat;
    double* cf = mat.polyCoef(zpt, Tpt, 4, 3);
    for (int iz = izHib; iz < nz; ++iz)
        Tz[iz] = cf[1]*z[iz]*z[iz]*z[iz] + cf[2]*z[iz]*z[iz] + cf[3]*z[iz] + cf[4];
 
    // Median filter of Tz to reduce the high frequency at z = Hib.
    //if (nz == 51)  Tz[40] =  Tz[39]; // dz = 10 m
    //if (nz == 126) Tz[100] = Tz[99]; // dz = 4 m
    
    if (dz == 10) // Don't filter unless dz = 10.
    {
        vector<double> Tzv;
        int np = (int)((double)(nz-1)/25.);
        for (int iz=0; iz<nz; iz++) Tzv.push_back(Tz[iz]);
        LowPassFilter lpf = LowPassFilter(np);
        vector<double> Tzvf = lpf.filter(Tzv);
        for (int iz=0; iz<nz; iz++) Tz[iz] = Tzvf[iz];
    }
    
    // Temperature (C).
    for (int iz = 0; iz < nz; ++iz) TCelsiusz[iz] = Tz[iz] - Tfp;
    
    // Saturation vapor pressure for liquid water and ice versus z.
    for (int iz = 0; iz < nz; ++iz)
    {
        double es = T_to_es(Tz[iz]);
        QvSatLiqz[iz] = e_to_Qv(es, Tz[iz]);
        double ei = T_to_ei(Tz[iz]);
        QvSatIcez[iz] = e_to_Qv(ei, Tz[iz]);
    }
    
    // Potential temperature for dry air (K).
    for (int iz = 0; iz < nz; ++iz) ThetaDryz[iz] = calcThetaDry(Tz[iz], pz[iz]);

    // Vaisala frequency: differentiate ThetaDryz for 0 < z < Hs.
    dThetaDry_dz[0] = (ThetaDryz[1] - ThetaDryz[0])/dz;
    dThetaDry_dz[nz-1] = (ThetaDryz[nz-1] - ThetaDryz[nz-2])/dz;
    for (int iz = 1; iz < nz-1; ++iz) dThetaDry_dz[iz] = (ThetaDryz[iz+1] - ThetaDryz[iz-1])/(2*dz);
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Nsqzx[iz][ix] = g*dThetaDry_dz[iz]/ThetaDryz[iz];
            Nzx[iz][ix] = sqrt(Nsqzx[iz][ix]);
        }
    }
    
    // Horizontal velocity relative to surface velocity.
    bool bUxRelEq0 = false;
    if (bUxRelEq0)
    {
        for (int iz = 0; iz < nz; ++iz) UxRelz[iz] = 0.;
    }
    else
    {
        for (int iz = 0; iz < izHib + 1; ++iz) UxRelz[iz] = dUxdz * z[iz]; // Increase linearly to inversion base.
        //for (int iz = izHib + 1; iz < nz; ++iz) UxRelz[iz] = UxRelz[izHib]; // Constant after inversion base.
        for (int iz = izHib + 1; iz < nz; ++iz) UxRelz[iz] = UxRelz[izHib] + 0.1 * dUxdz * ( z[iz] - z[izHb] );
        
        // Between [Hib - 5*dz, Hib + 5*dz] use a cubic polynomial for UzRel.
        double zpt[] = {Hib - 5*dz, Hib - 4*dz, Hib + 4*dz, Hib + 5*dz};
        double Upt[] = {UxRelz[izHib-5], UxRelz[izHib-4], UxRelz[izHib+4], UxRelz[izHib+5]};
        matrix mat;
        double* cf = mat.polyCoef(zpt, Upt, 4, 3);
        for (int iz = izHib-3; iz <= izHib+3; ++iz)
            UxRelz[iz] = cf[1]*z[iz]*z[iz]*z[iz] + cf[2]*z[iz]*z[iz] + cf[3]*z[iz] + cf[4];
    }
    
    // Turbulent energy dissipation rate (epsilon) on a cloudy day.
    double epsSurf = epsSurf0; // Epsilon close to the surface (Surface).
    double epsBL = epsBL0; // Epsilon up to the inversion base (Boundary Layer).
    int izWsf = int(round(Wsf/dz));
    int izWib = int(round(Wib/dz));
    
    /*
    for (int iz = 0; iz < izWsf; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            epszx[iz][ix] = epsSurf + (epsBL - epsSurf)*sin(z[iz]*pi/(2*Wsf));
        }
    }
    for (int iz = izWsf; iz < izHib; ++iz)
    */
    
    for (int iz = 0; iz < izHib; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            epszx[iz][ix] = epsBL;
        }
    }
    
    for (int iz = izHib; iz < izHib + izWib; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            epszx[iz][ix] = 0.5*( (epsBL + epsFree) + (epsBL - epsFree)*cos((z[iz] - Hib)*pi/Wib) );
        }
    }
    
    for (int iz = izHib + izWib; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            epszx[iz][ix] = epsFree;
        }
    }

    // Save the initial epsilon.
    for (int iz = 0; iz < nz; ++iz) eps0z[iz] = epszx[iz][ixMidCloud];
    
    // Eddy diffusion coefficient.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Dzx[iz][ix] = gamma*epszx[iz][ix]/Nsqzx[iz][ix];
        }
    }

    // Courant number (in 2d, this is actually Courant Number / 4), dz = dx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            azxX[iz][ix] = Dzx[iz][ix] * dt / (dx * dx);
            azxZ[iz][ix] = Dzx[iz][ix] * dt / (dz * dz);
            azx[iz][ix] = azxZ[iz][ix]; // Legacy.
        }
    }
}

// Define the thermodynamic state and the turbulence state for the cloud.
// 5 conditions define the initial state cloud thermodynamics:
// The inversion base temperature T(z = Hib): T(C) = -16.4 C (T0 - dTinv).
// The surface temperature T(z = 0): T(C) = -14 C (T0).
// The surface vapor pressure saturated for ice: e = ei.
// The slope of the absolute humidity Qv before the saturated region is transformed to droplets.
// The region Hb <= z <= Ht is supersaturated at rh = cloud::rhDroplet.
void cloud::defineState()
{
    // Latent heat of vaporization (J/kg).
    for (int iz = 0; iz < nz; ++iz) Lvz[iz] = T_to_Lv(Tz[iz]);
    
    // *** Water vapor from initial assumption for Qv. ***
    
    // Calculate Qv and the corresponding relative humidity.
    calcQv();
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix) rhzx[iz][ix] = Qv_to_rh(Qvzx[iz][ix], Tz[iz]);
    }
    
    // Cloud droplet number density Ndzx.  rhzx = rhDroplet inside cloud.
    LWP0 = 0.;
    for (int iz = 0; iz < nz; ++iz)
    {
        double Qv100 = rh_to_Qv(rhDroplet, Tz[iz]);
        for (int ix = 0; ix < nx; ++ix)
        {
            Ndzx[iz][ix] = 0.; // Outside cloud.
            rdropzx[iz][ix] = 0.; // Outside cloud.
            double dQv = Qvzx[iz][ix] - Qv100; // Excess water vapor (g/m3).
            if (dQv > 0.)
            {
                // Inside cloud.
                Ndzx[iz][ix] = 8.0 * dQv/kgPerDroplet; // Scale by 8 to reach LWP0 > 30 g/m2.
                rhzx[iz][ix] = rhDroplet;
                Qvzx[iz][ix] = Qv100;
                rdropzx[iz][ix] = rdrop0;
            }
        }
        LWP0 += Ndzx[iz][ixMidCloud] * dz * 1000 * kgPerDroplet;
    }
    for (int ix = 0; ix < nx; ++ix) LWPx[ix] = LWP0;
    
    // Fill the vector rhz0 at ixMidCloud to allow filtering at the cloud base.
    for (int iz = 0; iz < nz; ++iz) rhz0[iz] = rhzx[iz][ixMidCloud];
    

    // Filter rhz0 at the cloud base with a cubic polynomial to avoid instabilities.
    /*
    double zpt[] = {z[15], z[16], z[22], z[23]};
    double rhpt[] = {rhz0[15], rhz0[16], rhz0[22], rhz0[23]};
    matrix mat;
    double* cf = mat.polyCoef(zpt, rhpt, 4, 3);
    for (int iz = 16; iz < 23; ++iz)
        rhz0[iz] = cf[1]*z[iz]*z[iz]*z[iz] + cf[2]*z[iz]*z[iz] + cf[3]*z[iz] + cf[4];
    */

    // Determine Hb and Ht from the unfiltered rhz0.
    int izHb = 0;
    int izHt = 0;
    for (int iz = 1; iz < nz; ++iz)
    {
        if (rhz0[iz-1] < rhDroplet && rhz0[iz] >= rhDroplet)
        {
            izHb = iz;
            Hb = z[iz];
            break;
        }
        if (rhz0[iz-1] >= rhDroplet && rhz0[iz] < rhDroplet)
        {
            izHt = iz - 1;
            Ht = z[iz-1];
            break;
        }
    }
    
    // Filter rhz0 at the cloud base with a cubic polynomial to avoid instabilities.
    /*
    double zpt[] = {z[izHb-4], z[izHb-3], z[izHb+3], z[izHb+4]};
    double rhpt[] = {rhz0[izHb-4], rhz0[izHb-3], rhz0[izHb+3], rhz0[izHb+4]};
    matrix mat;
    double* cf = mat.polyCoef(zpt, rhpt, 4, 3);
    for (int iz = izHb-4; iz < izHb+4; ++iz)
        rhz0[iz] = cf[1]*z[iz]*z[iz]*z[iz] + cf[2]*z[iz]*z[iz] + cf[3]*z[iz] + cf[4];
    */
    
    // Fill rhzx, Qvzx, qzx, and wzx from the filtered rhzx.  Leave droplets Ndzx unchanged.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            rhzx[iz][ix] = rhz0[iz];
            Qvzx[iz][ix] = rh_to_Qv(rhzx[iz][ix], Tz[iz]);
            qzx[iz][ix] = rh_to_q(rhzx[iz][ix], Tz[iz], pz[iz]);
            wzx[iz][ix] = rh_to_w(rhzx[iz][ix], Tz[iz], pz[iz]);
        }
    }
    
    /* ALREADY COMPUTED ABOVE.
    // Specific humidity (kg/kg) from rhzx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix) qzx[iz][ix] = rh_to_q(rhzx[iz][ix], Tz[iz], pz[iz]);
    }
    */
    
    // *** End of water vapor section. ***
    
    // Mixing ratio of liquid water and ice wls(z,x).
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Mdzx[iz][ix] = Ndzx[iz][ix] * rhoLiq * 4.*pi*pow(rdrop0, 3)/3.; // Mass of droplets in cell.
            wlszx[iz][ix] = calcWls(Mdzx[iz][ix], 0, Tz[iz], pz[iz]);
        }
    }
    
    // Save the initial liquid-ice mixing ratio.
    for (int iz = 0; iz < nz; ++iz) wls0z[iz] = wlszx[iz][ixMidCloud];
        
    // Equivalent potential temperature.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            // Jacobson.
            ThetaEzx[iz][ix] = calcThetaE(Tz[iz], pz[iz], rhzx[iz][ix], Lvz[iz]);
            
            // AMS Glossary.
            //ThetaEzx[iz][ix] = calcThetaE_AMS(Tz[iz], pz[iz], qzx[iz][ix], wlszx[iz][ix]);
        }
    }
    
    // Vaisala frequency: differentiate ThetaEz for 0 < z < Hs.
    for (int ix = 0; ix < nx; ++ix)
    {
        dThetaEzx_dz[0][ix] = (ThetaEzx[1][ix] - ThetaEzx[0][ix])/dz;
        dThetaEzx_dz[nz-1][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-2][ix])/dz;
    }
    
    for (int iz = 1; iz < nz-1; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            dThetaEzx_dz[iz][ix] = (ThetaEzx[iz+1][ix] - ThetaEzx[iz-1][ix])/(2*dz);
        }
    }
    
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Nsqzx[iz][ix] = g*dThetaEzx_dz[iz][ix]/ThetaEzx[iz][ix];
            Nzx[iz][ix] = sqrt(Nsqzx[iz][ix]);
        }
    }
    
    // Eddy diffusion coefficient.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            if (Nsqzx[iz][ix] < 1e-6) Nsqzx[iz][ix] = 1e-4; // Prevent divide-by-zeros.
            Dzx[iz][ix] = gamma*epszx[iz][ix]/Nsqzx[iz][ix];
        }
    }
    
    // Courant number / 4.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            azxX[iz][ix] = Dzx[iz][ix] * dt / (dx * dx);
            azxZ[iz][ix] = Dzx[iz][ix] * dt / (dz * dz);
            azx[iz][ix] = azxZ[iz][ix]; // Legacy
        }
    }
}

// Update the thermodynamic state and the turbulence state for the cloud.
// E = Qvzx = water vapor density (kg/m3).
void cloud::updateState(double** E, double** Mizx)
{
    // Update humidity from E: Qvzx, rhzx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Qvzx[iz][ix] = E[iz][ix];
            rhzx[iz][ix] = Qv_to_rh(Qvzx[iz][ix], Tz[iz]);
            qzx[iz][ix] = rh_to_q(rhzx[iz][ix], Tz[iz], pz[iz]);
        }
    }
     
    // Update Ndzx: if rdropzx[iz][ix] = 0 (glaciated at iz, ix) then Ndzx[iz][ix] = 0.
    // Otherwise Ndz[iz] remains unchanged.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            if (rdropzx[iz][ix] == 0) Ndzx[iz][ix] = 0;
        }
    }

    // Update the equivalent potential temperature ThetaEzx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            // Jacobson potential temperature.
            ThetaEzx[iz][ix] = calcThetaE(Tz[iz], pz[iz], rhzx[iz][ix], Lvz[iz]);
 
            Mdzx[iz][ix] = Ndzx[iz][ix] * rhoLiq * 4.*pi*pow(rdropzx[iz][ix], 3)/3.; // Mass of droplets in cell.
            wlszx[iz][ix] = calcWls(Mdzx[iz][ix], Mizx[iz][ix], Tz[iz], pz[iz]);
            
            if (ThetaEzx[iz][ix] != ThetaEzx[iz][ix])
            {
                int breakhere = 0;
            }
        }
    }
    
    // Apply a median filter to each column of the potential temperature to reduce vertical noise.
    // This intervention guards against the instability:
    // Very small ThetaE lapse rate > Very small Vaisala frequency > Diffusion coefficient blows up.
    for (int ix = 0; ix < nx; ++ix)
    {
        double* ThEz = new double [nz];
        double* ThEzf = new double [nz];
        for (int iz = 0; iz < nz; ++iz) ThEz[iz] = ThetaEzx[iz][ix];
        medianFilter3(ThEz, ThEzf, nz);
        for (int iz = 0; iz < nz; ++iz) ThetaEzx[iz][ix] = ThEzf[iz];
        delete [] ThEz;
        delete [] ThEzf;
    }

    // Update Vaisala frequency.
    for (int ix = 0; ix < nx; ++ix)
    {
        dThetaEzx_dz[0][ix] = (ThetaEzx[1][ix] - ThetaEzx[0][ix])/dz;
        dThetaEzx_dz[1][ix] = (ThetaEzx[2][ix] - ThetaEzx[0][ix])/(2*dz);
        dThetaEzx_dz[nz-2][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-3][ix])/(2*dz);
        dThetaEzx_dz[nz-1][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-2][ix])/dz;
    }

    for (int iz = 2; iz < nz-2; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            dThetaEzx_dz[iz][ix] = (ThetaEzx[iz+2][ix] - ThetaEzx[iz-2][ix])/(4*dz);
        }
    }

    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Nsqzx[iz][ix] = g*abs(dThetaEzx_dz[iz][ix])/ThetaEzx[iz][ix];
            if (Nsqzx[iz][ix] > 0)
            {
                Nzx[iz][ix] = sqrt(Nsqzx[iz][ix]);
            } else Nzx[iz][ix] = 0;
        }
    }
    
    // Update turbulent kinetic energy dissipation rate epsilon.
    int izHib = int(round(Hib/dz));
    for (int ix = 0; ix < nx; ++ix)
    {
        double epsBL = epsG + epsBL0 * LWPx[ix] / LWP0;
        for (int iz = 0; iz < izHib; ++iz) epszx[iz][ix] = epsBL;
        for (int iz = izHib; iz < nz; ++iz) epszx[iz][ix] = epsBL - (epsBL - epsFree)*sin((z[iz] - Hib)*pi/(2*Wib));
    }
    /*
    // Apply a median filter to Nsqzx[iz][ix].
    for (int ix = 0; ix < nx; ++ix)
    {
        double* Nsqz = new double [nz];
        double* Nsqzf = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Nsqz[iz] = Nsqzx[iz][ix];
        medianFilter3(Nsqz, Nsqzf, nz);
        for (int iz = 0; iz < nz; ++iz) Nsqzx[iz][ix] = Nsqzf[iz];
        delete [] Nsqz;
        delete [] Nsqzf;
    }
    */
    // Update eddy diffusion coefficient using Lilly's formula.
    // If using ARM data with a neutral BL beneath the cloud then update only for z >= Hb.
    double Dmax = 90.;
    if (bPullCloud) Dmax = 200.;

    for (int iz = 0; iz < nz; ++iz)
    {
        if (z[iz] < Hb && bPullCloud) continue;
        
        for (int ix = 0; ix < nx; ++ix)
        {
            if (Nsqzx[iz][ix] > gamma*epszx[iz][ix]/Dmax) Dzx[iz][ix] = gamma*epszx[iz][ix]/Nsqzx[iz][ix];
            else
            {
                if (bPullCloud) Dzx[iz][ix] = Kzn[iz];
                else Dzx[iz][ix] = Dmax;
            }
            if (Dzx[iz][ix] < 0 || Dzx[iz][ix] > 1000)
            {
                int breakhere = 0;
            }
        }
    }
/*
    // Apply a median filter to each column of Dzx[iz][ix].
    for (int ix = 0; ix < nx; ++ix)
    {
        double* Dz = new double [nz];
        double* Dzf = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Dz[iz] = Dzx[iz][ix];
        medianFilter3(Dz, Dzf, nz);
        for (int iz = 0; iz < nz; ++iz) Dzx[iz][ix] = Dzf[iz];
        delete [] Dz;
        delete [] Dzf;
    }
*/
    // Apply a 2d median filter to remove outliers from Dzx.
    double** Dzxf = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Dzxf[iz] = new double [nx];
    medianFilter3x3(Dzx, Dzxf, nz, nx);
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix) Dzx[iz][ix] = Dzxf[iz][ix];
    }
    for (int iz = 0; iz < nz; ++iz) delete [] Dzxf[iz];
    delete [] Dzxf;
    
    // Update the "Courant Number" (1/4 of the 2d Courant Number).
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            azxX[iz][ix] = Dzx[iz][ix] * dt / (dx * dx);
            azxZ[iz][ix] = Dzx[iz][ix] * dt / (dz * dz);
            azx[iz][ix] = azxZ[iz][ix]; // Legacy
            
            if (abs(azx[iz][ix]) > 1000)
            {
                int breakhere = 0;
            }
        }
    }
}

// PREVIOUS VERSION.
// Update the thermodynamic state and the turbulence state for the cloud.
// E = Qvzx = water vapor density (kg/m3).
void cloud::updateState_prev(double** E, double** Mizx)
{
    // Update humidity from E: Qvzx, rhzx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Qvzx[iz][ix] = E[iz][ix];
            rhzx[iz][ix] = Qv_to_rh(Qvzx[iz][ix], Tz[iz]);
            //if (rhzx[iz][ix] >= 100. && rhzx[iz][ix] > rhz0[iz]) rhzx[iz][ix] = rhz0[iz]; // Control instabilities.
            qzx[iz][ix] = rh_to_q(rhzx[iz][ix], Tz[iz], pz[iz]);
        }
    }
     
    // Update Ndzx: if rdropzx[iz][ix] = 0 (glaciated at iz, ix) then Ndzx[iz][ix] = 0.
    // Otherwise Ndz[iz] remains unchanged.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            if (rdropzx[iz][ix] == 0) Ndzx[iz][ix] = 0;
        }
    }

    /*
    // Update Ndzx: if rdropzx[iz][ix] = 0 (glaciated at iz, ix) then Ndzx[iz][ix] = 0.
    // If rhzx[iz][ix] > rhDroplet = 100.3, then add new droplets to bring RH down to 100.3% and
    // calculate an average droplets size for rdropzx[iz][ix].
    // Otherwise Ndzx[iz][ix] remains unchanged.
    double Qv100;
    double q100;
    for (int iz = 0; iz < nz; ++iz)
    {
        Qv100 = rh_to_Qv(rhDroplet, Tz[iz]);
        q100 = rh_to_q(rhDroplet, Tz[iz], pz[iz]);
        for (int ix = 0; ix < nx; ++ix)
        {
            if (rdropzx[iz][ix] == 0 && rhzx[iz][ix] <= rhDroplet) Ndzx[iz][ix] = 0; // Glaciation in [iz][ix].
            if  (rhzx[iz][ix] > rhDroplet + 0.2)
            {
                 double dQv = Qvzx[iz][ix] - Qv100; // Excess water vapor (g/m3).
                 if (dQv > 0)
                 {
                     double dNd = dQv/kgPerDroplet;
                     double Nd = Ndzx[iz][ix];
                     double r03 = rdrop0*rdrop0*rdrop0;
                     double r3 = rdropzx[iz][ix]*rdropzx[iz][ix]*rdropzx[iz][ix];
                     rdropzx[iz][ix] = pow( (Nd*r3 + dNd*r03)/(Nd + dNd), 1./3.);
                     Ndzx[iz][ix] = Nd + dNd;
                     rhzx[iz][ix] = rhDroplet;
                     Qvzx[iz][ix] = Qv100;
                     qzx[iz][ix] = q100;
                 } // End of condition dQv > 0
            } // End of condition rh > rhDroplet + 0.2%
        } // End of loop over ix.
    } // End of loop over iz.
    */
    
    // Update the equivalent potential temperature ThetaEzx.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            // Jacobson potential temperature.
            ThetaEzx[iz][ix] = calcThetaE(Tz[iz], pz[iz], rhzx[iz][ix], Lvz[iz]);
            
            // AMS potential temperature.
            Mdzx[iz][ix] = Ndzx[iz][ix] * rhoLiq * 4.*pi*pow(rdropzx[iz][ix], 3)/3.; // Mass of droplets in cell.
            wlszx[iz][ix] = calcWls(Mdzx[iz][ix], Mizx[iz][ix], Tz[iz], pz[iz]);
            //ThetaEzx[iz][ix] = calcThetaE_AMS(Tz[iz], pz[iz], qzx[iz][ix], wlszx[iz][ix]);
            //ThetaEzx[iz][ix] = calcThetaE_AMS(Tz[iz], pz[iz], 0., wlszx[iz][ix]);
            
            // Old code.
            //wlszx[iz][ix] = wls0z[iz] * LWPx[ix] / LWP0;
            //ThetaEzx[iz][ix] = calcThetaE(Tz[iz], pz[iz], qzx[iz][ix], wlszx[iz][ix]);
            
            if (ThetaEzx[iz][ix] != ThetaEzx[iz][ix])
            {
                int breakhere = 0;
            }
        }
    }
    
    // Apply a median filter to each column of the potential temperature to reduce vertical noise.
    // This intervention guards against the instability:
    // Very small ThetaE lapse rate > Very small Vaisala frequency > Diffusion coefficient blows up.
    for (int ix = 0; ix < nx; ++ix)
    {
        double* ThEz = new double [nz];
        double* ThEzf = new double [nz];
        for (int iz = 0; iz < nz; ++iz) ThEz[iz] = ThetaEzx[iz][ix];
        medianFilter3(ThEz, ThEzf, nz);
        for (int iz = 0; iz < nz; ++iz) ThetaEzx[iz][ix] = ThEzf[iz];
        delete [] ThEz;
        delete [] ThEzf;
    }
    
    /*
    // Update Vaisala frequency.
    for (int ix = 0; ix < nx; ++ix)
    {
        dThetaEzx_dz[0][ix] = (ThetaEzx[1][ix] - ThetaEzx[0][ix])/dz;
        dThetaEzx_dz[nz-1][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-2][ix])/dz;
    }

    for (int iz = 1; iz < nz-1; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            dThetaEzx_dz[iz][ix] = (ThetaEzx[iz+1][ix] - ThetaEzx[iz-1][ix])/(2*dz);
        }
    }
    */

    // Update Vaisala frequency.
    for (int ix = 0; ix < nx; ++ix)
    {
        dThetaEzx_dz[0][ix] = (ThetaEzx[1][ix] - ThetaEzx[0][ix])/dz;
        dThetaEzx_dz[1][ix] = (ThetaEzx[2][ix] - ThetaEzx[0][ix])/(2*dz);
        dThetaEzx_dz[nz-2][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-3][ix])/(2*dz);
        dThetaEzx_dz[nz-1][ix] = (ThetaEzx[nz-1][ix] - ThetaEzx[nz-2][ix])/dz;
    }

    for (int iz = 2; iz < nz-2; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            dThetaEzx_dz[iz][ix] = (ThetaEzx[iz+2][ix] - ThetaEzx[iz-2][ix])/(4*dz);
        }
    }
    
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Nsqzx[iz][ix] = g*abs(dThetaEzx_dz[iz][ix])/ThetaEzx[iz][ix];
            if (Nsqzx[iz][ix] < 0)
            {
                int breakhere = 0;
            }
            Nzx[iz][ix] = sqrt(Nsqzx[iz][ix]);
        }
    }
    
    // Update turbulent kinetic energy dissipation rate epsilon.
    int izWsf = int(round(Wsf/dz));
    int izHib = int(round(Hib/dz));
    for (int ix = 0; ix < nx; ++ix)
    {
        double epsBL = epsG + epsBL0 * LWPx[ix] / LWP0;
        
        //for (int iz = 0; iz < izWsf; ++iz) epszx[iz][ix] = epsSurf0 + (epsBL - epsSurf0)*sin(z[iz]*pi/(2*Wsf));
        //for (int iz = izWsf; iz < izHib; ++iz) epszx[iz][ix] = epsBL;
        for (int iz = 0; iz < izHib; ++iz) epszx[iz][ix] = epsBL;
        
        for (int iz = izHib; iz < nz; ++iz) epszx[iz][ix] = epsBL - (epsBL - epsFree)*sin((z[iz] - Hib)*pi/(2*Wib));
    }
    
    // Apply a median filter to Nsqzx[iz][ix].
    for (int ix = 0; ix < nx; ++ix)
    {
        double* Nsqz = new double [nz];
        double* Nsqzf = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Nsqz[iz] = Nsqzx[iz][ix];
        medianFilter3(Nsqz, Nsqzf, nz);
        for (int iz = 0; iz < nz; ++iz) Nsqzx[iz][ix] = Nsqzf[iz];
        delete [] Nsqz;
        delete [] Nsqzf;
    }
    
    // Update eddy diffusion coefficient using Lilly's formula.
    // If using ARM data with a neutral BL beneath the cloud then update only for z >= Hb.
    double Dmax = 90.;
    if (bPullCloud) Dmax = 500.;

    for (int iz = 0; iz < nz; ++iz)
    {
        if (z[iz] < Hb && bPullCloud) continue;
        
        for (int ix = 0; ix < nx; ++ix)
        {
            Dzx[iz][ix] = gamma*epszx[iz][ix]/Nsqzx[iz][ix];
            if (Dzx[iz][ix] > Dmax)
            {
                Dzx[iz][ix] = Dmax;
            }
            if (Dzx[iz][ix] < 0 || Dzx[iz][ix] > 1000)
            {
                int breakhere = 0;
            }
        }
    }
    
    // Update the "Courant Number" (1/4 of the 2d Courant Number).
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            azxX[iz][ix] = Dzx[iz][ix] * dt / (dx * dx);
            azxZ[iz][ix] = Dzx[iz][ix] * dt / (dz * dz);
            azx[iz][ix] = azxZ[iz][ix]; // Legacy
            
            if (abs(azx[iz][ix]) > 1000)
            {
                int breakhere = 0;
            }
        }
    }
}

// Calculate absolute humidity vector Qvzx at t = 0 from Dzx and the B.C.s.
void cloud::calcQv()
{
    // Boundary conditions for water vapor concentration (absolute humidity) at x = 0 and z = Hs.
    for (int ix = 0; ix < nx; ++ix)
    {
        Qvzx[0][ix] = QvSatIcez[0]; // B.C. at z = 0.
        Qvzx[nz-1][ix] = QvSatIcez[0]; // B.C. at z = Hs.
    }
    
    // Initial guess at t = 0 is a constant value for Qvzx.
    for (int iz = 1; iz < nz-1; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix) Qvzx[iz][ix] = QvSatIcez[0];
    }
    
    /*
    // Boundary conditions for water vapor concentration (absolute humidity) at x = 0 and z = Hs.
    double Qv0 = QvSatIcez[0];
    double Qv1 = 1.14 * Qv0;
    for (int ix = 0; ix < nx; ++ix)
    {
        Qvzx[0][ix] = QvzxNext[0][ix] = Qv0; // B.C. at z = 0.
        Qvzx[nz-1][ix] = QvzxNext[nz-1][ix] = Qv1; // B.C. at z = Hs.
    }
    
    // Values between the boundaries.
    for (int iz = 1; iz < nz-1; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Qvzx[iz][ix] = Qv0 + z[iz] * (Qv1 - Qv0) / Hs;
        }
    }
    */
    
    // Optionally compute diffusion between the boundaries at iz = 0 and iz = nz - 1.
    bool bDiffuseQvz = false;
    if (bDiffuseQvz)
    {
        // Initialize QvzxNext between the boundaries.
        for (int iz = 1; iz < nz-1; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix) QvzxNext[iz][ix] = 0.;
        }
        
        // Iterate for steady-state solution to diffusion equation for absolute humidity Qvzx.
        int mt = 3600*24*5; // Iterate for 5 days.
        int nhr = 0;
        for (int k = 0; k < mt; ++k)
        {
            if (k%3600 == 0 )
            {
                nhr += 1;
                cout << "Initialize Qvzx: hr = " << nhr << endl;
            }
            
            // Loop between the top and bottom.
            for (int iz = 1; iz < nz - 1; ++iz)
            {
                // Neumann B.C. at x = 0 (ix = 0).
                QvzxNext[iz][0] = Qvzx[iz][0] +
                    azx[iz][0]*( Qvzx[iz+1][0] + Qvzx[iz-1][0] + 2*Qvzx[iz][1] - 4*Qvzx[iz][0] ) +
                    0.25*( azx[iz+1][0] - azx[iz-1][0] )*( Qvzx[iz+1][0] - Qvzx[iz-1][0] );
                
                // Neumann B.C. at x = W (ix = nx - 1).
                QvzxNext[iz][nx-1] = Qvzx[iz][nx-1] +
                    azx[iz][nx-1]*( Qvzx[iz+1][nx-1] + Qvzx[iz-1][nx-1] + 2*Qvzx[iz][nx-2] - 4*Qvzx[iz][nx-1] ) +
                    0.25*( azx[iz+1][nx-1] - azx[iz-1][nx-1] )*( Qvzx[iz+1][nx-1] - Qvzx[iz-1][nx-1] );
                
                // Bulk diffusion.
                for (int ix = 1; ix < nx - 1; ++ix)
                {
                    QvzxNext[iz][ix] = Qvzx[iz][ix] +
                        azx[iz][ix]*( Qvzx[iz+1][ix] + Qvzx[iz-1][ix] + Qvzx[iz][ix+1] + Qvzx[iz][ix-1] -
                                      4*Qvzx[iz][ix] ) +
                        0.25*( azx[iz+1][ix] - azx[iz-1][ix] )*( Qvzx[iz+1][ix] - Qvzx[iz-1][ix] ) +
                        0.25*( azx[iz][ix+1] - azx[iz][ix-1] )*( Qvzx[iz][ix+1] - Qvzx[iz][ix-1] );
                }
            }
            
            // Update Qvz from QvzNext.
            for (int iz = 0; iz < nz; ++iz)
            {
                for (int ix = 0; ix < nx; ++ix) Qvzx[iz][ix] = QvzxNext[iz][ix];
            }
            
        } // End of loop over time steps.
    }
}

// Calculate LWPx (g/m2).  Ht and Hb never change after they are assigned in defineState(),
// but the droplet size changes.  Ndzx units are droplets/m3.
void cloud::calcLWP() // [rdropzx] = meters.
{
    for (int ix = 0; ix < nx; ++ix)
    {
        LWPx[ix] = 0;
        for (int iz = 0; iz < nz; ++iz)
        {
            LWPx[ix] += 1000. * Ndzx[iz][ix] * dz * 4. * pi * rhoLiq * pow(rdropzx[iz][ix], 3) / 3;
        }
    }
}

// Conversion functions.

double cloud::T_to_Lv(double T)
{
    double Lv = 2525. - 2.4*(T - (Tfp - 10.) ); // J/g
    Lv *= 1000.; // J/kg
    return Lv;
}

// Qd is also the density of dry air, calculated
double cloud::T_to_Qd(double T, double p)
{
    double Qd = p/(Rd * T);
    return Qd;
}

// OBSOLETE
double cloud::Ndrop_to_wls(double Ndrop, double rdrop, double T, double p)
{
    double mdrop = rhoLiq * 4*pi*pow(rdrop,3)/3;
    double Qd = T_to_Qd(T, p);
    double wls = Ndrop * mdrop / Qd;
    return wls;
}

// Convert mass of droplets and generated ice in one (z,x) cell to wls (kg droplets + ice / kg dry air).
// OBSOLETE
double cloud::mLiq_and_mIce_to_wls(double mLiq, double mIce, double T, double p)
{
    double Qd = T_to_Qd(T, p);
    double wls = (mLiq + mIce) / Qd;
    return wls;
}

// Convert mass of droplets and generated ice in one (z,x) cell to wls (kg droplets + ice / kg dry air).
double cloud::calcWls(double massDroplets, double massIceCrystals, double T, double p)
{
    double Qd = T_to_Qd(T, p);
    double wls = (massDroplets + massIceCrystals) / Qd;
    return wls;
}

double cloud::Qv_to_e(double Qv, double T)
{
    double e = Qv * Rv * T;
    return e;
}

double cloud::e_to_Qv(double e, double T)
{
    double Qv = e/(Rv * T);
    return Qv;
}

double cloud::q_to_e(double q, double p)
{
    double e = ( q * p / RdOverRv ) / ( 1 + q * (1 - RdOverRv) / RdOverRv );
    return e;
}

double cloud::e_to_q(double e, double p)
{
    double q = RdOverRv * e / ( p - e * (1 - RdOverRv) );
    return q;
}

double cloud::T_to_es(double T)
{
    double es = 611.2*exp( 6816.*( (1/Tfp) - 1/T) + 5.1309*log(Tfp/T) );
    return es;
}

double cloud::T_to_ei(double T)
{
    double ei = 611.2*exp( 4648.*((1/Tfp)-1/T) - 11.64*log(Tfp/T) + 0.02265*(Tfp-T) );
    return ei;
}

double cloud::q_to_rh(double q, double T, double p)
{
    double e = q_to_e(q, p);
    double es = T_to_es(T);
    double rh = 100. * e/es;
    return rh;
}

double cloud::q_to_Qv(double q, double T, double p)
{
    double e = q_to_e(q, p);
    double Qv = e_to_Qv(e, T);
    return Qv;
}

double cloud::rh_to_Qv(double rh, double T)
{
    double e = rh * T_to_es(T) / 100.;
    double Qv = e_to_Qv(e, T);
    return Qv;
}

double cloud::Qv_to_rh(double Qv, double T)
{
    double e = Qv_to_e(Qv,T);
    double es = T_to_es(T);
    double rh = 100. * e / es;
    return rh;
}

double cloud::Qv_to_Qd(double Qv, double T, double p)
{
    double e = Qv_to_e(Qv, T);
    double Qd = (p - e) / Rd * T;
    return Qd;
}

double cloud::Qv_to_w(double Qv, double T, double p)
{
    double e = Qv_to_e(Qv, T);
    double w = RdOverRv * e / (p - e);
    return w;
}

double cloud::e_to_rh(double e, double T)
{
    double es = T_to_es(T);
    double rh = 100. * e/es;
    return rh;
}

double cloud::rh_to_e(double rh, double T)
{
    double es = T_to_es(T);
    double e = es * rh / 100.;
    return e;
}

double cloud::rh_to_w(double rh, double T, double p)
{
    double e = rh_to_e(rh, T);
    double w = RdOverRv*e/(p-e);
    return w;
}

double cloud::rh_to_ws(double T, double p)
{
    double es = rh_to_e(rhDroplet, T);
    double ws = RdOverRv*es/(p-es);
    return ws;
}

double cloud::rh_to_q(double rh, double T, double p)
{
    double e = rh_to_e(rh, T);
    double q = e_to_q(e, p);
    return q;
}

// Dry air potential temperature.
double cloud::calcThetaDry(double T, double p)
{
    double Theta = T*pow(1.0e5/p, Rd/Cpd);
    return Theta;
}

// Isentropic condensation temperature Tc.
double cloud::calcTc(double T, double p, double w)
{
    double Tc = Tfp;
    double TcLast = 0;
    for (int i = 0; i < 10; ++i)
    {
        Tc = Bs/log( (As*RdOverRv/(w*p)) * pow((T/Tc), 1/kappa) );
        if ( abs(Tc - TcLast) < 1e-3 ) break;
        TcLast = Tc;
    }
    return Tc;
}

// Equivalent potential temperature from Jacobson, Rogers and Yau.
double cloud::calcThetaE(double T, double p, double rh, double Le)
{
    double ThetaE = calcThetaDry(T, p);
    
    if (rh < rhDroplet)
    {
        // Unsaturated air.
        double w = rh_to_w(rh, T, p);
        double Tc = calcTc(T, p, w);
        ThetaE = ThetaE * exp( Le * w / (Cpd * Tc) );
    } else
    {
        // Saturated air.
        double ws = rh_to_ws(T, p);
        ThetaE = ThetaE * exp( Le * ws / (Cpd * T) );
    }
    
    return ThetaE;
}

// Equivalent potential temperature from 2025 AMS Glossary.
// wls = mixing ratio for liquid + ice.
double cloud::calcThetaE_AMS(double T, double p, double q, double wls)
{
    if (q < 0) q = 0;
    
    double H = 0.01 * q_to_rh(q, T, p); // Relative humidity expressed as a fraction.
    
    double Qv = q_to_Qv(q, T, p);
    double w = Qv_to_w(Qv, T, p);
    double wt = w + wls;
    double C = Cpd + wt*Cpliq;
    
    double f1 = T*pow(1.0e5/p, Rd/C);
    double f2 = pow(H, -w*Rv/C);
    double Lv = T_to_Lv(T);
    double f3 = exp(Lv*w/(C*T));
    
    double ThetaE = f1 * f2 * f3;
    if (ThetaE != ThetaE)
    {
        int breakhere = 0;
    }
    return ThetaE;
}



// Density of dry air (called Qd above), but calculated from Tc in C.
double cloud::rhoAir(double Tc, double p)
{
    double rho = p/(Rd * (Tc + Tfp));
    return rho; // kg/m3
}

// Saturation vapor pressure for liquid water (Pa).
// Tc is in C. Rogers and Yau, p. 16.
double cloud::eLsat(double Tc)
{
    double Cf[] = {1.40386946e-04, 2.13430769e-02, 1.36121434e+00, 4.40831876e+01, 6.11103077e+02};
    double vp = Cf[4] + Tc*( Cf[3] + Tc*( Cf[2] + Tc*( Cf[1] + Tc*( Cf[0] ) )));
    return vp;
}

// Saturation vapor pressure for ice (Pa).
// Tc is in C. Rogers and Yau, p. 16.
double cloud::eIsat(double Tc)
{
    double Cf[] = {2.19599068e-04, 3.04977571e-02, 1.73645423e+00, 4.96636641e+01, 6.10945299e+02};
    double vp = Cf[4] + Tc*( Cf[3] + Tc*( Cf[2] + Tc*( Cf[1] + Tc*( Cf[0] ) )));
    return vp;
}

// Ratio of vapor pressure e to ice saturation vapor pressure ei.
// Enforce Si >= 1: if e < ei then surrounding ice source water vapor.
double cloud::Si(double Tc, double e)
{
    double vp;
    double ei = eIsat(Tc);
    if (e < ei) vp = ei;
    else vp = e;
    return vp/ei;
}

// Thermal conductivity of air (J/(m-s-K)).
// Tc is in C. Rogers and Yau, p. 103.
double cloud::kAir(double Tc)
{
    double Cf[] = {-1.42857143e-04, 7.62857143e-02, 2.39914286e+01};
    double k = Cf[2] + Tc*( Cf[1] + Tc*( Cf[0] ) );
    k = 0.001 * k;
    return k;
}

// Water vapor diffusivity at 100 kPa (m^2/s)
// To obtain Dw at a different pressure p (kPa), multiply by 100/p.
// Tc is in C.  Rogers and Yau, p. 103.
double cloud::Dw(double Tc)
{
    double Cf[] = {1.42857143e-04, 1.53714286e-01, 2.21085714e+01};
    double Dwv = Cf[2] + Tc*( Cf[1] + Tc*( Cf[0] ) );
    Dwv *= 1e-6;
    return Dwv;
}

// Rate of growth of an ice crystal (kg/s) of radius R (m) at temperature Tc (C),
// vapor pressure e (Pa), and air pressure p (Pa).
// Reduce growth rate by a factor of 2 based on Rogers and Yau, p. 160.
double cloud::dmdtIce(double radius, double Tc, double e, double p)
{
    double T = Tc + Tfp; // Kelvin
    double xNum = 0.5 * 4*pi*radius*( Si(Tc, e) - 1 );
    double xDen1 = Ls*Ls / ( kAir(Tc)*Rv*T*T );
    double xDen2 = Rv*T / ( (100000/p) * Dw(Tc)*eIsat(Tc) );
    double micedot = xNum/(xDen1+xDen2);
    return micedot;
}

// Convert water vapor concentration (kg/m3) to vapor pressure (Pa).
double cloud::WaterVaporConcToVaporPressure(double E, double Tc)
{
    return E*Ru*(Tc+Tfp)/kgMol;
}

// Convert vapor pressure (Pa) to water vapor concentration (kg/m3).
double cloud::VaporPressureToWaterVaporConc(double e, double Tc)
{
    return e*kgMol/( Ru*(Tc+Tfp) );
}

// Convert ice crystal concentration (number/m3) and radius (m) to kg/m3
double cloud::IceCrystalNumberConcToDensity(double C, double radius)
{
    return C*rhoIce*4.*pi*radius*radius*radius/3.;
}

// Settling velocity (m/s) versus radius (m)
double cloud::Vs(double radius, double Tc, double p)
{
    return (rhoIce - rhoAir(Tc, p))*2.*g*radius*radius/(9*mu);
}

void cloud::medianFilter3(double* y, double* yf, int n)
{
    yf[0] = y[0];
    yf[n-1] = y[n-1];
    for (int i = 1; i < n-1; ++i)
    {
        double v[] = {y[i-1], y[i], y[i+1]};
        sort(v, v+3);
        yf[i] = v[1];
    }
}

// Apply a 3x3 median filter to an array with periodic B.C.s on the left and right sides.
// Don't filter the top or bottom row of the array.
void cloud::medianFilter3x3(double** A, double** Af, int nz, int nx)
{
    // Initialize filtered array to input array.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            Af[iz][ix] = A[iz][ix];
        }
    }
    
    // Filter the left side (ix = 0) using the periodic B.C.
    for (int iz = 1; iz < nz-1; ++iz)
    {
        double vL[] = {A[iz-1][nx-1], A[iz-1][0], A[iz-1][1],
                      A[iz][nx-1], A[iz][0], A[iz][1],
                      A[iz+1][nx-1], A[iz+1][0], A[iz+1][1]};
        sort(vL, vL+9);
        Af[iz][0] = vL[4];
    }
    
    // Filter the right side (ix = nx-1) using the periodic B.C.
    for (int iz = 1; iz < nz-1; ++iz)
    {
        double vR[] = {A[iz-1][nx-2], A[iz-1][nx-1], A[iz-1][0],
                      A[iz][nx-2], A[iz][nx-1], A[iz][0],
                      A[iz+1][nx-2], A[iz+1][nx-1], A[iz+1][0]};
        sort(vR, vR+9);
        Af[iz][nx-1] = vR[4];
    }
    
    // Filter off the borders.
    for (int iz = 1; iz < nz-1; ++iz)
    {
        for (int ix = 1; ix < nx-1; ++ix)
        {
            double v[] = {A[iz-1][ix-1], A[iz-1][ix], A[iz-1][ix+1],
                          A[iz][ix-1], A[iz][ix], A[iz][ix+1],
                          A[iz+1][ix-1], A[iz+1][ix], A[iz+1][ix+1]};
            sort(v, v+9);
            Af[iz][ix] = v[4];
        }
    }
}

// Return a linear fit on the same grid as the data.  Inputs: x, y, n, xfit, nfit.  Ouput: yfit.
void cloud::linfit(double* x, double* y, int n, double* xfit, int nfit, double* yfit)
{
    double nd = (double)n;
    double sumX = 0;
    double sumY = 0;
    double sumXY = 0;
    double sumXX = 0;
    for (int i = 0; i < n; ++i)
    {
        sumX += x[i];
        sumY += y[i];
        sumXY += x[i] * y[i];
        sumXX += x[i] * x[i];
    }
    double denom = nd * sumXX - sumX * sumX;
    double a = (nd * sumXY - sumX * sumY) / denom;
    double b = (sumXX * sumY - sumX * sumXY) / denom;
    for (int i = 0; i < nfit; ++i) yfit[i] = a*xfit[i] + b;
}
