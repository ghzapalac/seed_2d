//
//  diffuseSettle.cpp
//  seed2d
//
//  Created by Account on 2/25/23.
//  Copyright © 2023 Geordie Zapalac. All rights reserved.
//
// Explicit solution of 2d diffusion equation with advection and settling for
// ice crystal concentration C with C = 0 at z = 0 and at z = Hs.
//
// Allow ice crystals to interact with water vapor concentration E[iz].
//
#include "cloud.hpp"
#include "diffuseSettle.hpp"

void diffuseSettle::init()
{
    // Check iteration for Tc (isentropic condensation temperature).
    double p = 100000.;
    double T = Tfp + 0;
    double w = 0.001;
    
    double A = 2.53e11;
    double B = 5420.;
    double Tc = Tfp; // Initial guess.
    double TcLast = 0;
    for (int i = 0; i < 10; ++i)
    {
        Tc = B/log( (A*RdOverRv/(w*p)) * pow((T/Tc), 1/kappa) );
        if ( abs(Tc - TcLast) < 1e-3 ) break;
        TcLast = Tc;
        double Tc_Celsius = Tc - Tfp;
        //cout << "Tc(C) = " << Tc_Celsius << endl;
    }
    
    // Check deposition at minimum of Tz profile at 100% RH.
    double Rcrystal = 50e-6;
    Tc = -11.5;
    T = Tc + Tfp;
    double ei = T_to_ei(T);
    double es = T_to_es(T);
    double e = (ei + es)/2.;
    e = es; // 100% RH.
    double pPa = 93000.;
    double dm = dt * dmdtIce(Rcrystal, Tc, e, pPa);
    double dRcrystal = dm/(4*pi*rhoIce*Rcrystal*Rcrystal);
    cout << "dRcrystal (nm) = " << 1e9*dRcrystal << endl;
    
    // Check velocity of settling particle.
    double v = Vs(16e-6, -16.3, 96600);
    
    // Check the change in temperature from the conversion of 1e8 droplets / m3 into ice at -12 C, if the
    // initial droplet radius is 10 um.
    double kgDrops = 1e8 * kgPerDroplet;
    Tc = -12.;
    pPa = 93000.;
    T = Tfp - Tc;
    double Lv = T_to_Lv(T); // J / kg
    double Joules_released = ( Lv - Ls ) * kgDrops;
    double rhoa = rhoAir(Tc, pPa);
    double dT = Joules_released/(rhoa * Cpd);
    
    // Time grid (s).
    for (int k = 0; k < nt; ++k) t.push_back((double)k*dt);
    
    // Time grid (min) for plotting.
    for (int kmin = 0; kmin < ntmin; ++kmin) tmin.push_back((double)kmin);
    
    // Allocate the state vectors for the cloud.  There are 2 options:
    // 1. Pull a .csv file filled from ARM data on a real cloud: pullState().
    // 2. Calculate state vectors imitating clouds from literature: defineStateDry(), defineState().
    if (bPullCloud)
    {
        pullState();
    }
    else
    {
        // Calculate the state vectors for dry air to determine an initial diffusion coefficient Dz
        // without the absolute humidity Qv.  (Qvz[iz] is also called E[iz] in diffuseSettle1d.)
        // Calculate Qv.
        allocateCloudArrays();
        defineStateDry();
        //calcQv();
        
        // 1d plots of the dry state vectors at ixMidCloud.
        xyCsv(z, Tz, nz, "Tz_Dry");
        xyCsv(z, ThetaDryz, nz, "Thetaz_Dry");
        
        double* Dz0_Dry = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Dz0_Dry[iz] = Dzx[iz][ixMidCloud];
        xyCsv(z, Dz0_Dry, nz, "Dz0_Dry");
        
        double* Qvz0_Dry = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Qvz0_Dry[iz] = Qvzx[iz][ixMidCloud];
        xyCsv(z, Qvz0_Dry, nz, "Qvz0_Dry");
        
        double* Nz0_Dry = new double [nz];
        for (int iz = 0; iz < nz; ++iz) Nz0_Dry[iz] = Nzx[iz][ixMidCloud];
        xyCsv(z, Nz0_Dry, nz, "Nz0_Dry");
        
        double* epsz0_Dry = new double [nz];
        for (int iz = 0; iz < nz; ++iz) epsz0_Dry[iz] = epszx[iz][ixMidCloud];
        xyCsv(z, epsz0_Dry, nz, "epsz0_Dry");
        
        // Define the initial state of the cloud.  This generates z[] and the thermodynamic vectors.
        defineState();
        
        xyCsv(z, rhz0, nz, "rhz0"); // Initial relative humidity at ixMidCloud.
    }
    
    // Try re-running the Qv calculation with the "wet" Dzx.
    //calcQv();
    //double* Qvz0_Wet = new double [nz];
    //for (int iz = 0; iz < nz; ++iz) Qvz0_Wet[iz] = Qvzx[iz][ixMidCloud];
    //xyCsv(z, Qvz0_Wet, nz, "Qvz0_Wet");
    
    // *** Initial ice crystal concentration from dry ice curtain. ***
    
    if (bPullCloud)
    {
        dryIceCurtain = new double [nz];
        for (int iz = 0; iz < nz; ++iz) dryIceCurtain[iz] = curtain[iz]*crystalsPerMeter/(dx*dy*dz);
    } else
    {
        // Previous code for generating dry ice curtain when not using ARM data.
        
        // Baseline vertical grid.
        int nz0 = (int)( (nz + 1)/2 );
        //double dz0 = 2*dz;
        double dz0 = 20.;
        for (int iz = 0; iz < nz0; ++iz) z0.push_back((double)iz*dz0);
        
        // Dry ice: fraction of mass from pellet every 20 m.
        // Using Pr=0.69 and Sc=0.61 provided by Carlos.
        // dy = 1 m assumed for calculating the concentration.
        // The curtain is deployed at the top of the liquid cloud, (Hs - Ht) m beneath the source plane.
        const int nfs = 25;
        //const double fractionSublimated[nfs] = {
        //    0.1424, 0.1271, 0.1197, 0.1117, 0.1029, 0.0933, 0.0830,
        //    0.0717, 0.0596, 0.0471, 0.0347, 0.0068, 0.0000, 0.0000,
        //    0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000,
        //    0.0000, 0.0000, 0.0000, 0.0000 };
        const double fractionSublimated[nfs] = {
            0.1817, 0.1454, 0.1344, 0.1221, 0.1085, 0.0934, 0.0768,
            0.0591, 0.0413, 0.0251, 0.0122, 0.0000, 0.0000, 0.0000,
            0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000,
            0.0000, 0.0000, 0.0000, 0.0000 };
        
        Hs = z[nz-1];
        dryIceCurtain = new double [nz]; // Target dry ice curtain array.
        double* fracSub = new double [nz0]; // Baseline vertical grid aligned with sublimation array (spacing = dz0).
        double* fracSubi = new double [nz]; // Interpolated to the cloud simulation vertical grid (spacing = dz).
        for (int iz = 0; iz < nz0; ++iz) fracSub[iz] = 0;
        
        //int n1 = (int)( (nz0-1)*(Hs - Ht)/Hs ); // Number of sublimation grid cells above cloud.
        int n1 = 6;

        // Ice crystals start 2*dz0 above top of cloud.
        for (int iz = 0; iz < nfs; ++iz) fracSub[nz0 - n1 - iz + 2] = fractionSublimated[iz];
        
        for (int iz = 0; iz < nz-1; ++iz)
        {
            int k = (int)(z[iz]/dz0); // Index into the baseline vertical grid.
            double slope = ( fracSub[k+1] - fracSub[k] ) / ( z0[k+1] - z0[k] );
            fracSubi[iz] = ( z[iz] - z0[k] ) * slope + fracSub[k];
        }
        fracSubi[nz-1] = 0;
        for (int iz = 0; iz < nz; ++iz) dryIceCurtain[iz] = fracSubi[iz]*crystalsPerMeter/(dx*dy*dz);
        
        string strPath0 = strDirCsv + "curtain0.csv";
        ofstream fcsv0(strPath0);
        //double dz0 = Hs/(double)(nz0-1);
        for (int iz = 0; iz < nz0; ++iz)
        {
            string strRow = to_string(iz*dz0) + ", " + to_string(fracSub[iz]);
            fcsv0 << strRow << endl;
        }
        fcsv0.close();
        
        string strPath = strDirCsv + "curtain.csv";
        ofstream fcsv(strPath);
        for (int iz = 0; iz < nz; ++iz)
        {
            string strRow = to_string(iz*dz) + ", " + to_string(fracSubi[iz]);
            fcsv << strRow << endl;
        }
        fcsv.close();
    } // End of old code for generating dry ice curtain for bPullCloud = false.
    
    // Ice crystal concentration.
    C = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) C[iz] = new double [nx];
    
    // Ice crystal concentration for updating.
    Cnext = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Cnext[iz] = new double [nx];
    
    // Mass of generated ice crystals.
    Mizx = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Mizx[iz] = new double [nx];
    
    // *** Inital ice crystal concentration. ***
    
    // Zero the number concentration arrays first.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            C[iz][ix] = 0;
            Cnext[iz][ix] = 0;
        }
    }
    
    if (bCurtain)
    {
        // Curtain of ice crystals at ix = ixCurtain.
        for (int iz = 0; iz < nz; ++iz) C[iz][ixCurtain] = dryIceCurtain[iz];
        
        // Second curtain of ice crystals at ix = ixCurtain2.
        if (ixCurtain2 > ixCurtain)
        {
            for (int iz = 0; iz < nz; ++iz) C[iz][ixCurtain2] = dryIceCurtain[iz];
        }
        
    } else
    {
        // Diagnostics: 1d initial distribution for C[iz][ix].
        double W = 50; // Width of the roll-off.
        int izW = (int)( round( W/dz ) );
        for (int iz = izHb - izW; iz < izHb - 1; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                C[iz][ix] = 0.5 * ( C0 - C0 * cos(pi * (z[iz] - Hb + W) / W ) );
            }
        }
        for (int iz = izHb - 1; iz < izHt + 2; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix) C[iz][ix] = C0;
        }
        for (int iz = izHt + 2; iz < izHt + izW + 1; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                C[iz][ix] = 0.5 * ( C0 - C0 * cos(pi * (z[iz] - Ht - W) / W ) );
            }
        }
    }
    
    // Inital water vapor density (kg/m3).
    E = new double* [nz];
    for (int iz = 0; iz < nz; ++iz)
    {
        E[iz] = new double [nx];
        for (int ix = 0; ix < nx; ++ix) E[iz][ix] = Qvzx[iz][ix];
    }
    
    // Water vapor for updating.
    Enext = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Enext[iz] = new double [nx];
    
    // Plot the state vectors at t = 0.
    plotAllz("0");
    
    // *** Other grids. ***
    
    R = new double [nr];
    for (int ir = 0; ir < nr; ++ir)
    {
        R[ir] = dr*(ir + 0.5); // Meters.
    }
    
    // Ice crystal radius distribution Rdist[iz][ix][ir].
    Rdist = new double** [nz];
    for (int iz = 0; iz < nz; ++iz)
    {
        Rdist[iz] = new double* [nx];
        for (int ix = 0; ix < nx; ++ix)
        {
            Rdist[iz][ix] = new double [nr];
        }
    }
    
    // Ice crystal radius distribution for updating.
    RdistNext = new double** [nz];
    for (int iz = 0; iz < nz; ++iz)
    {
        RdistNext[iz] = new double* [nx];
        for (int ix = 0; ix < nx; ++ix)
        {
            RdistNext[iz][ix] = new double [nr];
        }
    }
    
    // Rdist vector for updating.
    RdistNext_izix = new double [nr];
    RdistNext_izixL = new double [nr];
    RdistNext_izixR = new double [nr];
    RdistNextf_izix = new double [nr];

    // Peak ice crystal radius (for plotting).
    Rpeak = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Rpeak[iz] = new double [nx];
    
    // Width of normalized ice crystal radius distribution (for plotting).
    Rwidth = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Rwidth[iz] = new double [nx];
    
    // Water vapor lost to ice crystal growth.
    EL = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) EL[iz] = new double [nx];
    
    // Settling velocity Vzr[iz][ir].
    Vzr = new double* [nz];
    for (int iz = 0; iz < nz; ++iz) Vzr[iz] = new double [nr];
    
    // Calculate settling velocity at the center of each radius bin; it is independent of x.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ir = 0; ir < nr; ++ir)
        {
            Vzr[iz][ir] = Vs(R[ir], TCelsiusz[iz], pz[iz]);
        }
    }
    
    // Ice crystal mass.
    Mr = new double [nr];
    
    // Calculate the mass of the ice crystal at the center of each radius bin.
    for (int ir = 0; ir < nr; ++ir) Mr[ir] = rhoIce*4.*pi*pow(R[ir], 3)/3.;
 
    // Water vapor concentration at the center of the droplet layer per minute.
    E_MidCloud_plt = new double* [ntmin];
    for (int itmin = 0; itmin < ntmin; ++itmin) E_MidCloud_plt[itmin] = new double [nx];
    for (int ix = 0; ix < nx; ++ix) E_MidCloud_plt[0][ix] = E[izMidCloud][ix];
    
    // Diffusion coefficient at the center of the droplet layer per minute.
    D_MidCloud_plt = new double* [ntmin];
    for (int itmin = 0; itmin < ntmin; ++itmin) D_MidCloud_plt[itmin] = new double [nx];
    for (int ix = 0; ix < nx; ++ix) D_MidCloud_plt[0][ix] = Dzx[izMidCloud][ix];
    
    // Droplet radius (um) at the center of the droplet layer per minute.
    rdrop_MidCloud_plt = new double* [ntmin];
    for (int itmin = 0; itmin < ntmin; ++itmin) rdrop_MidCloud_plt[itmin] = new double [nx];
    for (int ix = 0; ix < nx; ++ix) rdrop_MidCloud_plt[0][ix] = 1e6*rdrop0;
    
    // LWP (g/m2) per minute.
    LWP_plt = new double* [ntmin];
    for (int itmin = 0; itmin < ntmin; ++itmin) LWP_plt[itmin] = new double [nx];
    for (int ix = 0; ix < nx; ++ix) LWP_plt[0][ix] = LWP0;
    
    // Integral of ice crystal number in column per minute.
    Ni_plt = new double* [ntmin];
    for (int itmin = 0; itmin < ntmin; ++itmin) Ni_plt[itmin] = new double [nx];
    for (int ix = 0; ix < nx; ++ix)
    {
        Ni_plt[0][ix] = 0.;
        for (int iz = 0; iz < nz; ++iz) Ni_plt[0][ix] += C[iz][ix];
    }
    
    // Allocate Rt_plt and median-filtered Rtf_plt.
    Rt_plt = new double* [ntmin-1];
    Rtf_plt = new double* [ntmin-1];
    for (int imin = 0; imin < ntmin; ++imin)
    {
        Rt_plt[imin] = new double [nr];
        for (int ir = 0; ir < nr; ++ir) Rt_plt[imin][ir] = 0;
        Rtf_plt[imin] = new double [nr];
        for (int ir = 0; ir < nr; ++ir) Rtf_plt[imin][ir] = 0;
    }
    
    // Initial radial distribution.
    // Zero the array first.  This means no ice crystals from 0 to 100 um.
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            for (int ir = 0; ir < nr; ++ir) Rdist[iz][ix][ir] = 0;
        }
    }

    // Initialize Rdist using a normal radial distribution.
    // The peak is at a droplet radius of 2.0 um.
    // A distribution peaking at 1.9 um was originally simulated from t = 0 to t = 3 s
    // on a log scale from 1 nm to 1e5 nm, using a starting radius of 10 nm.
    double mu = 2.0e-6;
    double sigma = 0.4e-6;
    for (int iz = 0; iz < nz; ++iz)
    {
        for (int ix = 0; ix < nx; ++ix)
        {
            if (C[iz][ix] > 1)
            {
                double sumRdist = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    Rdist[iz][ix][ir] = exp( -(R[ir] - mu)*(R[ir] - mu)/(2.*sigma*sigma) );
                    sumRdist += Rdist[iz][ix][ir];
                }
                // Normalize area under distribution to 1.
                for (int ir = 0; ir < nr; ++ir) Rdist[iz][ix][ir] /= sumRdist;
            }
        }
    }
 
    // Fill the first row of Rt_plt with the initial Rdist.
    // Note that if C[iz_pltRt][ix_pltRt] < 1 then I will get a row of zeros.
    // If ice is deployed at t=0 only at ix = 0, then I will only get nonzero values for ix_pltRt = 0.
    for (int ir = 0; ir < nr; ++ir) Rt_plt[0][ir] = Rdist[iz_pltRt][ix_pltRt][ir];
    
    // There are 1e8 droplets per m3 between z = Hb and z = Ht and they remain fixed
    // in space and all evaporate at the same rate.
    // When they are present the vapor pressure is always at least the liquid
    // saturation vapor pressure.  The radius of the droplets determines the diffusion
    // coefficient.
    Nd = 1e8; // Number density or droplets/m3 in cloud before the droplets evaporate.  OBSOLETE.
    
    // Number of grid nodes affected by cloud droplets.
    mz = 0;
    for (int iz = 0; iz < nz; ++iz)
    {
        if ( (z[iz] >= Hb) && (z[iz] <= Ht) ) mz += 1;
    }
    
}

void diffuseSettle::runSim()
{
    double tStart = time(NULL);
    double tStop;
    string strDir = "ArcticCooling/Simulations/";
 
    // Increment k every dt seconds.
    int khr = 0;
    int kmin = 0;
    for (int k = 0; k < nt; ++k)
    {
        if (dt <= 1)
        {
            if (k%(int)(1/dt) == 0) cout << "Seconds = " << (int)(dt*(double)k) << endl;
        }
        if (k%(int)(60/dt) == 0) cout << "Minutes = " << (int)(dt*(double)k/(60.)) << endl;
        if ( k > 0 && k%(int)(3600/dt) == 0 )
        {
            khr += 1;
            cout << "hr = " << khr << endl;
        }
        if ( k > 0 && k%(int)(60/dt) == 0 )
        {
            kmin += 1;
        }
        
        // Fill Rpeak and Rwidth every minute.
        if (k%(int)(60/dt) == 0)
        {
            for (int iz = 0; iz < nz; ++iz)
            {
                for (int ix = 0; ix < nx; ++ix)
                {
                    double RdistMax = 0; // For plotting.
                    double Rpk = 0;
                    int mr = 0;
                    for (int ir = 0; ir < nr; ++ir)
                    {
                        if (Rdist[iz][ix][ir] > RdistMax)
                        {
                            RdistMax = Rdist[iz][ix][ir];
                            Rpk = R[ir];
                        }
                        if (Rdist[iz][ix][ir] > 0.001) ++mr;
                    }
                    Rpeak[iz][ix] = 1e6*Rpk; // um
                    Rwidth[iz][ix] = (double)mr;
                }
            }
            for (int ix = 0; ix < nx; ++ix)
            {
                Rwidth[0][ix] = Rwidth[1][ix];
                Rwidth[nz-1][ix] = Rwidth[nz-2][ix];
            }
        }
        
        // Rt for plotting ice crystal evolution.
        bool bFilterRt = false;
        if (k%(int)(60/dt) == 0 && kmin > 0)
        {
            for (int ir = 0; ir < nr; ++ir)
                Rt_plt[kmin][ir] = Rdist[iz_pltRt][ix_pltRt][ir];
        }
        if (bFilterRt) medianFilter3(Rt_plt[kmin], Rtf_plt[kmin], nr);

        // Fill Rt.csv and Rtf.csv at the end of the run.
        if (k == nt-1)
        {
            string strPath = strDirCsv + "Rt.csv";
            cout << strPath << endl;
            ofstream fcsv0(strPath);
            for (int km = 0; km < ntmin; ++km)
            {
                string strRow;
                for (int ir = 0; ir < nr - 1; ++ir) strRow += to_string(Rt_plt[km][ir]) + ", ";
                strRow += to_string(Rt_plt[km][nr-1]);
                fcsv0 << strRow << endl;
            }
            fcsv0.close();
            
            if (bFilterRt)
            {
                strPath = strDirCsv + "Rtf.csv";
                cout << strPath << endl;
                ofstream fcsv1(strPath);
                for (int km = 0; km < ntmin-1; ++km)
                {
                    string strRow;
                    for (int ir = 0; ir < nr - 1; ++ir) strRow += to_string(Rtf_plt[km][ir]) + ", ";
                    strRow += to_string(Rtf_plt[km][nr-1]);
                    fcsv1 << strRow << endl;
                }
                fcsv1.close();
            }
        }
        
        // Plot the radial distribution at nsPlot seconds.
        if (k == nsPlot)
        {
            string strTitle = "Rdist_" + to_string(nsPlot) + ".csv";
            csvRdist(iz_pltRt, R, Rdist, strTitle);
        }
        
       // *** Grow the particle radii at each z-position. *** //
              
       // Initalize total water vapor concentration lost to ice crystal growth.
       // This will be partioned into water from droplets and water from free water vapor.
       for (int iz = 0; iz < nz; ++iz)
       {
           for (int ix = 0; ix < nx; ++ix) EL[iz][ix] = 0.; // kg/m3
       }
        
       for (int iz = 0; iz < nz; ++iz)
       {
           for (int ix = 0; ix < nx; ++ix)
           {
               double vp = Qv_to_e(E[iz][ix], Tz[iz]);
               
               if (C[iz][ix] >= 1) // To be counted, at least one crystal per cubic meter.
               {
                   for (int ir = 0; ir < nr; ++ir) RdistNext_izix[ir] = Rdist[iz][ix][ir];
                   for (int ir = 0; ir < nr; ++ir)
                   {
                       if (C[iz][ix]*Rdist[iz][ix][ir] >= 1) // To be counted, >= one crystal per bin per cubic meter.
                       {
                           // Gain in particle mass and loss in water vapor concentration.
                           double dM = dt*dmdtIce(R[ir], TCelsiusz[iz], vp, pz[iz]);
                           EL[iz][ix] += dM * Rdist[iz][ix][ir] * C[iz][ix];
                           
                           // New radius bin for the particle.
                           double Mnext = Mr[ir] + dM;
                           double rnext = pow( ( 3.* Mnext/(4*pi*rhoIce) ), 1./3.); // rnext in m.
                           int irnext = int((rnext)/dr);
                           
                           // If irnext >= nr, crystals removed as snow.
                           // Otherwise update rdistNext_iz[ir].
                           if (irnext > nr - 1)
                           {
                               C[iz][ix] -= C[iz][ix]*Rdist[iz][ix][ir];
                               if (C[iz][ix] < 0) C[iz][ix] = 0;
                               RdistNext_izix[ir] -= Rdist[iz][ix][ir]; // Need to renormalize.
                               if (RdistNext_izix[ir] < 0) RdistNext_izix[ir] = 0;
                           }
                           else
                           {
                               RdistNext_izix[irnext] += Rdist[iz][ix][ir];
                               RdistNext_izix[ir] -= Rdist[iz][ix][ir];
                               if (RdistNext_izix[ir] < 0) RdistNext_izix[ir] = 0;
                           }
                       }
                   } // End loop over ir.
                   
                   // Normalize RdistNext_izix[ir] and update Rdist[iz][ix][ir]
                   double sumRdist = 0;
                   for (int ir = 0; ir < nr; ++ir) sumRdist += RdistNext_izix[ir];
                   if (sumRdist > 0)
                   {
                       for (int ir = 0; ir < nr; ++ir) RdistNext_izix[ir] /= sumRdist;
                   }
                   for (int ir = 0; ir < nr; ++ir) Rdist[iz][ix][ir] = RdistNext_izix[ir];
                   
               } // End condition that C[iz][ix] > 0.
           } // End of loop over ix.
       } // End loop over iz.
       
        // Adjust the water vapor concentration E[iz][ix] and droplet radius rdropz[iz][ix] to account for EL[iz][ix].
        for (int iz = 0; iz < nz; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                if (EL[iz][ix] > 0)
                {
                    // There is water lost to ice crystal growth in this bin.
                    // Adjust the water vapor E[iz][ix] or droplet radius rdropzx[iz][ix] or both.
                    if (Ndzx[iz][ix] == 0)
                    {
                        // This iz bin is outside the remaining droplet region.
                        // The bin has either been glaciated or is located outside the original cloud.
                        // EL is only provided by water vapor E.
                        E[iz][ix] -= EL[iz][ix];
                        if (E[iz][ix] < QvSatIcez[iz]) E[iz][ix] = QvSatIcez[iz]; // Ice sublimation.
                        
                    } else
                    {
                        // Inside remaining droplet region.  Droplets can evaporate to replace EL.
                        if (E[iz][ix] - QvSatLiqz[iz] > EL[iz][ix])
                        {
                            // Enough water vapor present to avoid droplet evaporation.
                            E[iz][ix] -= EL[iz][ix];
                        }
                        else
                        {
                            // Droplet evaporation occurs.
                            double ELdropzx = EL[iz][ix] - (E[iz][ix] - QvSatLiqz[iz]);
                            E[iz][ix] = QvSatLiqz[iz];
                            
                            // Calculate the new droplet size.
                            double R3 = pow(rdropzx[iz][ix], 3.) - 3*ELdropzx/(4*pi*rhoLiq*Ndzx[iz][ix]); // 1m3 mass.
                            if (R3 > 0)
                            {
                                rdropzx[iz][ix] = pow(R3, 1./3.);
                            }
                            else
                            {
                                // This bin is now glaciated.
                                rdropzx[iz][ix] = 0;
                                Ndzx[iz][ix] = 0;
                            }
                            
                        } // End condition that droplet evaporation occurs and rdropzx[iz][ix] changes.
                    } // End condition that bin is in the remaining droplet region.
                } // End condition that EL[iz][ix] > 0.
            } // End loop over ix.
        } // End loop over iz.
       
        // Update LWPx.  LWPx belongs to the cloud class.
        calcLWP();
        
        // Update the generated ice crystal mass in each cell.
        for (int iz = 0; iz < nz; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                Mizx[iz][ix] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    Mizx[iz][ix] += C[iz][ix]*Rdist[iz][ix][ir]*pow(R[ir], 3)*rhoIce*4.*pi/3.;
                }
            }
        }
        
        // Update the thermodynamic state and diffusion coefficient.
        updateState(E, Mizx);
        
        // Plot state vectors after ns0 iterations (end of simulation) and after ns iterations.
        // Files are titled by number of seconds simulated.
        if (k == ns0) plotAllz( to_string( (int)(dt*(double)ns0) ) );
        if (k == ns)  plotAllz( to_string( (int)(dt*(double)ns) ) );
        
        // Plots versus minute at center of cloud.
        if (k%(int)(60./dt) == 0 && k > 0)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                double Nix = 0;
                for (int iz = 0; iz < nz; ++iz) Nix += dz*C[iz][ix];
        
                Ni_plt[kmin][ix] = Nix;
                D_MidCloud_plt[kmin][ix] = Dzx[izMidCloud][ix]; // m2/s
                E_MidCloud_plt[kmin][ix] = E[izMidCloud][ix]; // kg/m3
                rdrop_MidCloud_plt[kmin][ix] = rdropzx[izMidCloud][ix]*1e6; // um
                LWP_plt[kmin][ix] = LWPx[ix]; // g/m2
            }
        }
       
        // Plots and contours.  For special times, set k != 0.
        if (k%(int)(60./dt) == 0 || k == 0)
        {
            genCsv(kmin);
        }
        
        // Diffusion.
        
        // B.C.s for water vapor concentration:
        // Dirichlet at the top of the domain (z = Hs) and at the surface.
        /*
        for (int ix = 0; ix < nx; ++ix)
        {
            Enext[0][ix] = QvSatIcez[0];
            Enext[nz-1][ix] = Enext[0][ix];
        }
        */
        
        // B.C.s for ice crystal concentration:
        // Dirichlet at the top of the domain and at the surface.
        for (int ix = 0; ix < nx; ++ix)
        {
            Cnext[0][ix] = 0;
            Cnext[nz-1][ix] = 0;
        }
        
        // If any element of C < 0  or E < 0 it is not physical.  Set it to 0.
        for (int iz = 1; iz < nz - 1; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                if (E[iz][ix] < 0) E[iz][ix] = 0;
                if (C[iz][ix] < 0) C[iz][ix] = 0;
            }
        }
        
        // Loop between the top and bottom.
        for (int iz = 1; iz < nz - 1; ++iz)
        {
            // *** Absolute humidity E ***
            /*
            // B.C. for E at ix = nx - 1.
            if (ixCurtain != 0)
            {
                // Circular B.C.
                Enext[iz][nx-1] = E[iz][nx-1] +
                azxZ[iz][nx-1]*( E[iz+1][nx-1] + E[iz-1][nx-1] - 2*E[iz][nx-1] ) +
                azxX[iz][nx-1]*( E[iz][1] + E[iz][nx-2] - 2*E[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( E[iz+1][nx-1] - E[iz-1][nx-1] ) +
                0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( E[iz][1] - E[iz][nx-2] )
                - ( dt/(2*dx) )*UxRelz[iz]*( E[iz][1] - E[iz][nx-2] );
            } else
            {
                // Neumann B.C.
                Enext[iz][nx-1] = E[iz][nx-1] +
                azxZ[iz][nx-1]*( E[iz+1][nx-1] + E[iz-1][nx-1] - 2*E[iz][nx-1] ) +
                2*azxX[iz][nx-1]*( E[iz][nx-2] - E[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( E[iz+1][nx-1] - E[iz-1][nx-1] );
            }
            
            // B.C. for E at ix = 0.
            if (ixCurtain != 0)
            {
                // Circular B.C.
                Enext[iz][0] = E[iz][nx-1] +
                azxZ[iz][nx-1]*( E[iz+1][nx-1] + E[iz-1][nx-1] - 2*E[iz][nx-1] ) +
                azxX[iz][nx-1]*( E[iz][1] + E[iz][nx-2] - 2*E[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( E[iz+1][nx-1] - E[iz-1][nx-1] ) +
                0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( E[iz][1] - E[iz][nx-2] )
                - ( dt/(2*dx) )*UxRelz[iz]*( E[iz][1] - E[iz][nx-2] );
            } else
            {
                // Neumann B.C.
                Enext[iz][0] = E[iz][0] +
                azxZ[iz][0]*( E[iz+1][0] + E[iz-1][0] - 2*E[iz][0] ) +
                2*azxX[iz][0]*( E[iz][1] - E[iz][0] ) +
                0.25*( azxZ[iz+1][0] - azxZ[iz-1][0] )*( E[iz+1][0] - E[iz-1][0] );
            }
            
            // Bulk diffusion of E.
            for (int ix = 1; ix < nx - 1; ++ix)
            {
                Enext[iz][ix] = E[iz][ix] +
                azxZ[iz][ix]*( E[iz+1][ix] + E[iz-1][ix] - 2*E[iz][ix] ) +
                azxX[iz][ix]*( E[iz][ix+1] + E[iz][ix-1] - 2*E[iz][ix] ) +
                0.25*( azxZ[iz+1][ix] - azxZ[iz-1][ix] )*( E[iz+1][ix] - E[iz-1][ix] ) +
                0.25*( azxX[iz][ix+1] - azxX[iz][ix-1] )*( E[iz][ix+1] - E[iz][ix-1] )
                - ( dt/(2*dx) )*UxRelz[iz]*( E[iz][ix+1] - E[iz][ix-1] );
            }
            */
            // *** Ice crystal number concentration C and normalized radius distribution Rdist ***
            
            // Advection or settling of ice crystals.
            double sumAdvCizp = 0;
            double sumAdvCizm = 0;
            double sumAdv = 0;
            
            // B.C. for C at ix = nx - 1.
            if (ixCurtain != 0)
            {
                // Circular B.C.
                sumAdvCizp = 0;
                sumAdvCizm = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    sumAdvCizp += ( dt/(2*dz) )*Rdist[iz+1][nx-1][ir]*C[iz+1][nx-1]*Vzr[iz][ir];
                    sumAdvCizm += ( dt/(2*dz) )*Rdist[iz-1][nx-1][ir]*C[iz-1][nx-1]*Vzr[iz][ir];
                }
                sumAdv = sumAdvCizp - sumAdvCizm;
                
                Cnext[iz][nx-1] = C[iz][nx-1] +
                azxZ[iz][nx-1]*( C[iz+1][nx-1] + C[iz-1][nx-1] - 2*C[iz][nx-1] ) +
                azxX[iz][nx-1]*( C[iz][1] + C[iz][nx-2] - 2*C[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1] - C[iz-1][nx-1] ) +
                0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( C[iz][1] - C[iz][nx-2] ) + sumAdv
                - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][1] - C[iz][nx-2] );

                for (int ir = 0; ir < nr; ++ir) RdistNext_izix[ir] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    RdistNext_izix[ir] = C[iz][nx-1]*Rdist[iz][nx-1][ir] +
                    azxZ[iz][nx-1]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] + C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir]
                                   - 2*C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    azxX[iz][nx-1]*( C[iz][1]*Rdist[iz][1][ir] + C[iz][nx-2]*Rdist[iz][nx-2][ir]
                                   - 2*C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] -
                                                               C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] ) +
                    0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( C[iz][1]*Rdist[iz][1][ir] -
                                                               C[iz][nx-2]*Rdist[iz][nx-2][ir] )
                    + ( dt/(2*dz) )*Vzr[iz][ir]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] - C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] )
                    - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][1]*Rdist[iz][1][ir] - C[iz][nx-2]*Rdist[iz][nx-2][ir] );
                    
                    if (RdistNext_izix[ir] < 0)
                    {
                        RdistNext_izix[ir] =
                            0.25 * ( C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] + C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] +
                                     C[iz][1]*Rdist[iz][1][ir] + C[iz][nx-2]*Rdist[iz][nx-2][ir] );
                    }
                }
                
                // Normalize RdistNext_izix and assign to RdistNext[iz][ix].
                double sumRdistNext_izix = 0;
                for (int ir = 0; ir < nr; ++ir) sumRdistNext_izix += RdistNext_izix[ir];
                if (sumRdistNext_izix > 0)
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][nx-1][ir] = RdistNext_izix[ir]/sumRdistNext_izix;
                } else
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][nx-1][ir] = 0;
                }
            } else
            {
                // Neumann B.C.
                sumAdvCizp = 0;
                sumAdvCizm = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    sumAdvCizp += ( dt/(2*dz) )*Rdist[iz+1][nx-1][ir]*C[iz+1][nx-1]*Vzr[iz][ir];
                    sumAdvCizm += ( dt/(2*dz) )*Rdist[iz-1][nx-1][ir]*C[iz-1][nx-1]*Vzr[iz][ir];
                }
                sumAdv = sumAdvCizp - sumAdvCizm;
                
                Cnext[iz][nx-1] = C[iz][nx-1] +
                azxZ[iz][nx-1]*( C[iz+1][nx-1] + C[iz-1][nx-1] - 2*C[iz][nx-1] ) +
                2*azxX[iz][nx-1]*( C[iz][nx-2] - C[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1] - C[iz-1][nx-1] ) + sumAdv;
                
                // Updated radial distribution vector RdistNext_izixR at ix = nx - 1.
                // Weight Rdist[iz][ix] with C[iz][ix] from the diffusion equation at ix = nx - 1.
                for (int ir = 0; ir < nr; ++ir) RdistNext_izixR[ir] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    RdistNext_izixR[ir] = C[iz][nx-1]*Rdist[iz][nx-1][ir] +
                    azxZ[iz][nx-1]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] + C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir]
                                    - 2*C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    2*azxX[iz][nx-1]*( C[iz][nx-2]*Rdist[iz][nx-2][ir] - C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] -
                                                                  C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] )
                    + ( dt/(2*dz) )*Vzr[iz][ir]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] -      C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] );
                    
                    if (RdistNext_izixR[ir] < 0) RdistNext_izixR[ir] =
                        0.5*( C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] + C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] );
                }
                
                // Normalize RdistNext_izixR and assign to RdistNext[iz][nx-1].
                double sumRdistNext_izixR = 0;
                for (int ir = 0; ir < nr; ++ir) sumRdistNext_izixR += RdistNext_izixR[ir];
                if (sumRdistNext_izixR > 0)
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][nx-1][ir] = RdistNext_izixR[ir]/sumRdistNext_izixR;
                } else
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][nx-1][ir] = 0;
                }
            }
            
            // B.C. for C at ix = 0.
            if (ixCurtain != 0)
            {
                // Circular B.C.
                sumAdvCizp = 0;
                sumAdvCizm = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    sumAdvCizp += ( dt/(2*dz) )*Rdist[iz+1][0][ir]*C[iz+1][ 0]*Vzr[iz][ir];
                    sumAdvCizm += ( dt/(2*dz) )*Rdist[iz-1][0][ir]*C[iz-1][ 0]*Vzr[iz][ir];
                }
                sumAdv = sumAdvCizp - sumAdvCizm;
                
                Cnext[iz][0] = C[iz][nx-1] +
                azxZ[iz][nx-1]*( C[iz+1][nx-1] + C[iz-1][nx-1] - 2*C[iz][nx-1] ) +
                azxX[iz][nx-1]*( C[iz][1] + C[iz][nx-2] - 2*C[iz][nx-1] ) +
                0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1] - C[iz-1][nx-1] ) +
                0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( C[iz][1] - C[iz][nx-2] ) + sumAdv
                - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][1] - C[iz][nx-2] );
                               
                for (int ir = 0; ir < nr; ++ir) RdistNext_izix[ir] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    RdistNext_izix[ir] = C[iz][nx-1]*Rdist[iz][nx-1][ir] +
                    azxZ[iz][nx-1]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] + C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir]
                                   - 2*C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    azxX[iz][nx-1]*( C[iz][1]*Rdist[iz][1][ir] + C[iz][nx-2]*Rdist[iz][nx-2][ir]
                                   - 2*C[iz][nx-1]*Rdist[iz][nx-1][ir] ) +
                    0.25*( azxZ[iz+1][nx-1] - azxZ[iz-1][nx-1] )*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] -
                                                               C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] ) +
                    0.25*( azxX[iz][1] - azxX[iz][nx-2] )*( C[iz][1]*Rdist[iz][1][ir] -
                                                               C[iz][nx-2]*Rdist[iz][nx-2][ir] )
                    + ( dt/(2*dz) )*Vzr[iz][ir]*( C[iz+1][nx-1]*Rdist[iz+1][nx-1][ir] - C[iz-1][nx-1]*Rdist[iz-1][nx-1][ir] )
                    - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][1]*Rdist[iz][1][ir] - C[iz][nx-2]*Rdist[iz][nx-2][ir] );
                    
                    if (RdistNext_izix[ir] < 0)
                    {
                        RdistNext_izix[ir] =
                            0.25 * ( C[iz-1][0]*Rdist[iz-1][0][ir] + C[iz+1][0]*Rdist[iz+1][0][ir] +
                                     C[iz][1]*Rdist[iz][1][ir] + C[iz][nx-2]*Rdist[iz][nx-2][ir] );
                    }
                }
                
                // Normalize RdistNext_izix and assign to RdistNext[iz][0].
                double sumRdistNext_izix = 0;
                for (int ir = 0; ir < nr; ++ir) sumRdistNext_izix += RdistNext_izix[ir];
                if (sumRdistNext_izix > 0)
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][0][ir] = RdistNext_izix[ir]/sumRdistNext_izix;
                } else
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][0][ir] = 0;
                }

            } else
            {
                // Neumann B.C.
                sumAdvCizp = 0;
                sumAdvCizm = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    sumAdvCizp += ( dt/(2*dz) )*Rdist[iz+1][0][ir]*C[iz+1][0]*Vzr[iz][ir];
                    sumAdvCizm += ( dt/(2*dz) )*Rdist[iz-1][0][ir]*C[iz-1][0]*Vzr[iz][ir];
                }
                sumAdv = sumAdvCizp - sumAdvCizm;
                
                Cnext[iz][0] = C[iz][0] +
                azxZ[iz][0]*( C[iz+1][0] + C[iz-1][0] - 2*C[iz][0] ) +
                2*azxX[iz][0]*( C[iz][1] - C[iz][0] ) +
                0.25*( azxZ[iz+1][0] - azxZ[iz-1][0] )*( C[iz+1][0] -C[iz-1][0] ) + sumAdv;
                
                // Updated radial distribution vector RdistNext_izixL at ix = 0.
                // Weight Rdist[iz][ix] with C[iz][ix] from the diffusion equation at ix = 0.
                for (int ir = 0; ir < nr; ++ir) RdistNext_izixL[ir] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    RdistNext_izixL[ir] = C[iz][0]*Rdist[iz][0][ir] +
                    azxZ[iz][0]*( C[iz+1][0]*Rdist[iz+1][0][ir] +
                                 C[iz-1][0]*Rdist[iz-1][0][ir] -
                                 2*C[iz][0]*Rdist[iz][0][ir] )
                    + 2*azxX[iz][0]*( C[iz][1]*Rdist[iz][1][ir] - C[iz][0]*Rdist[iz][0][ir] )
                    + 0.25*( azxZ[iz+1][0] - azxZ[iz-1][0] )*( C[iz+1][0]*Rdist[iz+1][0][ir] -
                                                              C[iz-1][0]*Rdist[iz-1][0][ir] )
                    + ( dt/(2*dz) )*Vzr[iz][ir]*( C[iz+1][0]*Rdist[iz+1][0][ir] - C[iz-1][0]*Rdist[iz-1][0][ir] );
                    
                    if (RdistNext_izixL[ir] < 0) RdistNext_izixL[ir] =
                        0.5*( C[iz-1][0]*Rdist[iz-1][0][ir] + C[iz+1][0]*Rdist[iz+1][0][ir] );
                }
                
                // Normalize RdistNext_izixL and assign to RdistNext[iz][0].
                double sumRdistNext_izixL = 0;
                for (int ir = 0; ir < nr; ++ir) sumRdistNext_izixL += RdistNext_izixL[ir];
                if (sumRdistNext_izixL > 0)
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][0][ir] = RdistNext_izixL[ir]/sumRdistNext_izixL;
                } else
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][0][ir] = 0;
                }
            }
            
            // * Bulk diffusion of C. *
            
            for (int ix = 1; ix < nx - 1; ++ix)
            {
                // Advection or settling of ice crystals.
                sumAdvCizp = 0;
                sumAdvCizm = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    sumAdvCizp += ( dt/(2*dz) )*Rdist[iz+1][ix][ir]*C[iz+1][ix]*Vzr[iz][ir];
                    sumAdvCizm += ( dt/(2*dz) )*Rdist[iz-1][ix][ir]*C[iz-1][ix]*Vzr[iz][ir];
                }
                sumAdv = sumAdvCizp - sumAdvCizm;
                
                Cnext[iz][ix] = C[iz][ix] +
                azxZ[iz][ix]*( C[iz+1][ix] + C[iz-1][ix] - 2*C[iz][ix] ) +
                azxX[iz][ix]*( C[iz][ix+1] + C[iz][ix-1] - 2*C[iz][ix] ) +
                0.25*( azxZ[iz+1][ix] - azxZ[iz-1][ix] )*( C[iz+1][ix] - C[iz-1][ix] ) +
                0.25*( azxX[iz][ix+1] - azxX[iz][ix-1] )*( C[iz][ix+1] - C[iz][ix-1] ) + sumAdv
                - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][ix+1] - C[iz][ix-1] );
                
                // Catch NaN values.
                if (Cnext[iz][ix] != Cnext[iz][ix])
                {
                    cout << "Cnext[iz][ix] = NaN" << endl;
                }
                
                // Updated radial distribution vector RdistNext_izix in the bulk region.
                // Weight Rdist[iz][ix] with C[iz][ix] from the diffusion equation.
                for (int ir = 0; ir < nr; ++ir) RdistNext_izix[ir] = 0;
                for (int ir = 0; ir < nr; ++ir)
                {
                    RdistNext_izix[ir] = C[iz][ix]*Rdist[iz][ix][ir] +
                    azxZ[iz][ix]*( C[iz+1][ix]*Rdist[iz+1][ix][ir] + C[iz-1][ix]*Rdist[iz-1][ix][ir]
                                   - 2*C[iz][ix]*Rdist[iz][ix][ir] ) +
                    azxX[iz][ix]*( C[iz][ix+1]*Rdist[iz][ix+1][ir] + C[iz][ix-1]*Rdist[iz][ix-1][ir]
                                   - 2*C[iz][ix]*Rdist[iz][ix][ir] ) +
                    0.25*( azxZ[iz+1][ix] - azxZ[iz-1][ix] )*( C[iz+1][ix]*Rdist[iz+1][ix][ir] -
                                                               C[iz-1][ix]*Rdist[iz-1][ix][ir] ) +
                    0.25*( azxX[iz][ix+1] - azxX[iz][ix-1] )*( C[iz][ix+1]*Rdist[iz][ix+1][ir] -
                                                               C[iz][ix-1]*Rdist[iz][ix-1][ir] )
                    + ( dt/(2*dz) )*Vzr[iz][ir]*( C[iz+1][ix]*Rdist[iz+1][ix][ir] - C[iz-1][ix]*Rdist[iz-1][ix][ir] )
                    - ( dt/(2*dx) )*UxRelz[iz]*( C[iz][ix+1]*Rdist[iz][ix+1][ir] - C[iz][ix-1]*Rdist[iz][ix-1][ir] );
                    
                    if (RdistNext_izix[ir] < 0)
                    {
                        RdistNext_izix[ir] =
                            0.25 * ( C[iz-1][ix]*Rdist[iz-1][ix][ir] + C[iz+1][ix]*Rdist[iz+1][ix][ir] +
                                     C[iz][ix+1]*Rdist[iz][ix+1][ir] + C[iz][ix-1]*Rdist[iz][ix-1][ir] );
                    }
                }
                
                // Normalize RdistNext_izix and assign to RdistNext[iz][ix].
                double sumRdistNext_izix = 0;
                for (int ir = 0; ir < nr; ++ir) sumRdistNext_izix += RdistNext_izix[ir];
                if (k == 60 && iz == 30 && ix == ixMidCloud)
                {
                    cout << "sumRdistNext_izix = " << sumRdistNext_izix << endl;
                }
                if (sumRdistNext_izix > 0)
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][ix][ir] = RdistNext_izix[ir]/sumRdistNext_izix;
                } else
                {
                    for (int ir = 0; ir < nr; ++ir) RdistNext[iz][ix][ir] = 0;
                }
            } // End loop over ix for bulk diffusion.
           
        } // End loop over iz between the boundaries iz = 0 and iz = nz - 1.
       
        // Update C, E, and Rdist.
        for (int iz = 0; iz < nz; ++iz)
        {
            for (int ix = 0; ix < nx; ++ix)
            {
                //E[iz][ix] = Enext[iz][ix]; // Diffuse E.  Comment out if E is not updated.
                C[iz][ix] = Cnext[iz][ix];
                if (C[iz][ix] < 0)
                {
                    if (ix == 0) C[iz][0] = ( C[iz+1][0] + C[iz-1][0] + C[iz][1] )/3.;
                    if (ix == nx-1) C[iz][nx-1] = ( C[iz+1][nx-1] + C[iz-1][nx-1] + C[iz][nx-2] )/3.;
                    if (ix > 0 && ix < nx-1)
                    {
                        C[iz][ix] = 0.25*( C[iz+1][ix] + C[iz-1][ix] + C[iz][ix-1] + C[iz][ix+1] );
                    }
                }
                for (int ir = 0; ir < nr; ++ir) Rdist[iz][ix][ir] = RdistNext[iz][ix][ir];
            }
        } // End loop over updates.
    
     } // End loop over time.
    
     tStop = time(NULL);
     double tdiff = tStop - tStart;
     cout << "Total time (sec) = " << tdiff << endl;
}

void diffuseSettle::genCsv(int kmin)
{
    
    string strPath;
    
    // Rpeak in um.
    strPath = strDirCsv + "Rpeak";
    if (kmin == 0) strPath = strPath + ".csv";
    else strPath = strPath + "_" + to_string(kmin) + ".csv";

    ofstream fcsv0(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(Rpeak[iz][ix]) + ", ";
        strRow += to_string(Rpeak[iz][nx-1]);
        fcsv0 << strRow << endl;
    }
    fcsv0.close();

    // Rwidth in um.
    strPath = strDirCsv + "Rwidth";
    if (kmin == 0) strPath = strPath + ".csv";
    else strPath = strPath + "_" + to_string(kmin) + ".csv";

    ofstream fcsv1(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix)
            strRow += to_string(Rwidth[iz][ix]) + ", ";
        strRow += to_string(Rwidth[iz][nx-1]);
        fcsv1 << strRow << endl;
    }
    fcsv1.close();
    
    // Concentration.
    strPath = strDirCsv + "C_" + to_string(kmin) + ".csv";
    
    ofstream fcsv2(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(C[iz][ix]) + ", ";
        strRow += to_string(C[iz][nx-1]);
        fcsv2 << strRow << endl;
    }
    fcsv2.close();
    
    // Water vapor concentration contour.
    strPath = strDirCsv + "E_" + to_string(kmin) + ".csv";
    
    ofstream fcsv3(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(E[iz][ix]) + ", ";
        strRow += to_string(E[iz][nx-1]);
        fcsv3 << strRow << endl;
    }
    fcsv3.close();
 
    // Relative humidity contour.
    strPath = strDirCsv + "RH_" + to_string(kmin) + ".csv";
    
    ofstream fcsv7(strPath);
    double RH;
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix)
        {
            RH = Qv_to_rh(E[iz][ix], Tz[iz]);
            strRow += to_string(RH) + ", ";
        }
        RH = Qv_to_rh(E[iz][nx-1], Tz[iz]);
        strRow += to_string(RH);
        fcsv7 << strRow << endl;
    }
    fcsv7.close();

    // Droplet number density contour.
    strPath = strDirCsv + "Nd_" + to_string(kmin) + ".csv";
    
    ofstream fcsv8(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(Ndzx[iz][ix]) + ", ";
        strRow += to_string(Ndzx[iz][nx-1]);
        fcsv8 << strRow << endl;
    }
    fcsv8.close();

    // Dzx contour.
    strPath = strDirCsv + "Dzx_" + to_string(kmin) + ".csv";
    
    ofstream fcsv9(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(Dzx[iz][ix]) + ", ";
        strRow += to_string(Dzx[iz][nx-1]);
        fcsv9 << strRow << endl;
    }
    fcsv9.close();
 
    // Rdropzx contour.
    strPath = strDirCsv + "rdropzx_" + to_string(kmin) + ".csv";
    
    ofstream fcsv10(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(rdropzx[iz][ix]) + ", ";
        strRow += to_string(rdropzx[iz][nx-1]);
        fcsv10 << strRow << endl;
    }
    fcsv10.close();
    
    // ThetaEzx contour.
    strPath = strDirCsv + "ThetaEzx_" + to_string(kmin) + ".csv";
    
    ofstream fcsv11(strPath);
    for (int iz = 0; iz < nz; ++iz)
    {
        string strRow;
        for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(ThetaEzx[iz][ix]) + ", ";
        strRow += to_string(ThetaEzx[iz][nx-1]);
        fcsv11 << strRow << endl;
    }
    fcsv11.close();
    
    // *** Time evolution plots. ***
    
    // LWP, D, Rdrop, every minute.
    if (ntmin > 1)
    {
        // LWP contour.
        strPath = strDirCsv + "LWP_" + to_string(kmin) + ".csv";
        
        ofstream fcsv4(strPath);
        for (int km = 0; km < ntmin; ++km)
        {
            string strRow;
            for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(LWP_plt[km][ix]) + ", ";
            strRow += to_string(LWP_plt[km][nx-1]);
            fcsv4 << strRow << endl;
        }
        fcsv4.close();
        
        // D contour at iz = izMidCloud.
        strPath = strDirCsv + "DiffCoeff";
        if (kmin == 0) strPath = strPath + ".csv";
        else strPath = strPath + "_" + to_string(kmin) + ".csv";
        
        ofstream fcsv5(strPath);
        for (int km = 0; km < ntmin - 1; ++km)
        {
            string strRow;
            for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(D_MidCloud_plt[km][ix]) + ", ";
            strRow += to_string(D_MidCloud_plt[km][nx-1]);
            fcsv5 << strRow << endl;
        }
        fcsv5.close();
        
        // Rdrop contour at izMidCloud.
        strPath = strDirCsv + "Rdrop";
        if (kmin == 0) strPath = strPath + ".csv";
        else strPath = strPath + "_" + to_string(kmin) + ".csv";
        
        ofstream fcsv6(strPath);
        for (int km = 0; km < ntmin - 1; ++km)
        {
            string strRow;
            for (int ix = 0; ix < nx - 1; ++ix) strRow += to_string(rdrop_MidCloud_plt[km][ix]) + ", ";
            strRow += to_string(rdrop_MidCloud_plt[km][nx-1]);
            fcsv6 << strRow << endl;
        }
        fcsv6.close();
    }
}

double diffuseSettle::csvRdist(int iz, double* R, double*** Rdist, string strfn)
{
    double sum = 0;
    ofstream f(strDir + "csvSeed2d/" + strfn);
    
    for (int ir = 0; ir < nr; ++ir)
    {
        string strRow = to_string(R[ir]) + ", " + to_string(Rdist[iz][ixMidCloud][ir]);
        f << strRow << endl;
        sum += Rdist[iz][ixMidCloud][ir];
    }
    f.close();
    
    return sum; // The sum should be 1.
}

void diffuseSettle::xyCsv(double* x, double* y, int n, string strFn)
{
    ofstream f(strDir + "csvSeed2d/" + strFn + ".csv");
    for (int i = 0; i < n; ++i)
    {
        string strRow = to_string(x[i]) + ", " + to_string(y[i]);
        f << strRow << endl;
    }
    f.close();
}

// Plot state variables versus z at center of cloud (ix = ixMidCloud).
void diffuseSettle::plotAllz(string strSec)
{
    // Plot qz in g/kg not kg/kg.
    // Plot Ez in g/m3 not kg/m3.
    // Plot wlsz in g/kg not kg/kg.
    // Plot rdropz in um.
    double* qz_gPerKg_plot = new double [nz];
    double* Ez_gPerM3_plot = new double [nz];
    double* wlsz_gPerKg_plot = new double [nz];
    double* rdropz_um_plot = new double [nz];
    double* rhz_plot = new double [nz];
    double* ThetaEz_plot = new double [nz];
    double* Nz_plot = new double [nz];
    double* epsz_plot = new double [nz];
    double* Dz_plot = new double [nz];
    double* Cz_plot = new double [nz];
    double* Ndz_plot = new double [nz];
    
    for (int iz = 0; iz < nz; ++iz)
    {
        qz_gPerKg_plot[iz] = 1000.*qzx[iz][ixMidCloud];
        Ez_gPerM3_plot[iz] = 1000.*E[iz][ixMidCloud];
        wlsz_gPerKg_plot[iz] = 1000.*wlszx[iz][ixMidCloud];
        rdropz_um_plot[iz] = 1e6*rdropzx[iz][ixMidCloud];
        rhz_plot[iz] = rhzx[iz][ixMidCloud];
        ThetaEz_plot[iz] = ThetaEzx[iz][ixMidCloud];
        Nz_plot[iz] = Nzx[iz][ixMidCloud];
        epsz_plot[iz] = epszx[iz][ixMidCloud];
        Dz_plot[iz] = Dzx[iz][ixMidCloud];
        Cz_plot[iz] = C[iz][ixMidCloud];
        Ndz_plot[iz] = Ndzx[iz][ixMidCloud];
    }
    
    // Create plots of vectors created in defineState().
    xyCsv(z, pz, nz, strSec + "_Pressure");
    xyCsv(z, Tz, nz, strSec + "_Temperature");
    xyCsv(z, rhz, nz, strSec + "_RelativeHumidity");
    xyCsv(z, UxRelz, nz, strSec + "_UxRel");
    xyCsv(z, qz_gPerKg_plot, nz, strSec + "_SpecificHumidity_gPerKg");
    xyCsv(z, wlsz_gPerKg_plot, nz, strSec + "_MixingRatioLiqIce");
    xyCsv(z, ThetaEz_plot, nz, strSec + "_PotentialTemp");
    xyCsv(z, Nz_plot, nz, strSec + "_VaisalaFreq");
    xyCsv(z, epsz_plot, nz,  strSec + "_Epsilon");
    xyCsv(z, Dz_plot, nz, strSec + "_DiffusionCoeff");
    xyCsv(z, Cz_plot, nz, strSec + "_C");
    xyCsv(z, Ez_gPerM3_plot, nz, strSec + "_E");
    xyCsv(z, Ndz_plot, nz, strSec + "_Ndz");
    xyCsv(z, rdropz_um_plot, nz, strSec + "_rdropz");
    
    delete [] qz_gPerKg_plot;
    delete [] Ez_gPerM3_plot;
    delete [] wlsz_gPerKg_plot;
    delete [] rdropz_um_plot;
    delete [] rhz_plot;
    delete [] ThetaEz_plot;
    delete [] Nz_plot;
    delete [] epsz_plot;
    delete [] Dz_plot;
    delete [] Cz_plot;
    delete [] Ndz_plot;
}
