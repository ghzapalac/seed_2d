// Digital signal processing.
#include "LowPassFilter.hpp"

LowPassFilter::LowPassFilter(int npts) : np(npts)
{
    // These causal recursive filters are from:
    // www.apicsllc.com/apics/Sr_3/Sr_3.htm.
    // The parameter p is used to adjust the frequency response.
    //
    // Note that c(i) is summed from i=1 to i=m (not i=0 to i=m-1):
    // y(k) = c(1)*x(k) + c(2)*x(k-1) + ... c(m)*x(k-m-1) +
    //        d(1)*y(k-1) + ... + d(n)*y(k-n)
    //
    double n0, n1, n2, n3, d0, d1, d2, d3;
    double p = (double)np;
    
    nc = 4;
    nd = 3;
    c = new double[5];
    d = new double[4];
    c[0] = d[0] = 0;
    
    // 3PoleLowPass
    n0 = 1;
    n1 = 3;
    n2 = 3;
    n3 = 1;
    d0 =    p*p*p + 2*p*p + 2*p + 1;
    d1 = -3*p*p*p - 2*p*p + 2*p + 3;
    d2 =  3*p*p*p - 2*p*p - 2*p + 3;
    d3 =   -p*p*p + 2*p*p - 2*p + 1;
    c[1] = n0/d0;
    c[2] = n1/d0;
    c[3] = n2/d0;
    c[4] = n3/d0;
    d[1] = -d1/d0;
    d[2] = -d2/d0;
    d[3] = -d3/d0;
}

LowPassFilter::~LowPassFilter()
{
    delete [] c;
    delete [] d;
}

// Apply 3-pole recursive low pass Butterworth filter to vector v to obtain the filtered vector vf.
// Assume the data are evenly spaced.
// To control ringing at beginning of the vector, perform a linear fit to the first np points of v,
// then linearly extend the beginning of v to 4p earlier points.
// To accommodate the length of the filter at the end of v, perform a linear fit to the last np
// points and extend the end of v by np points.  The extended vector is stored in vx.
// Apply the filter to the extended array vx to obtain vxf, then excise the filtered vector vf.
vector<double> LowPassFilter::filter(vector<double> v)
{
    int n = (int)v.size();
    vector<double> vx;
    vector<double> vf;

    // Fit a line to the first np points and to the last np points.
    vector<double> v0; // Vector of first np points.
    vector<double> v1; // Vector of last np points.
    for (int i = 0; i < np; ++i)
    {
        v0.push_back(v[i]);
        v1.push_back(v[n-np+i]);
    }
    vector<double> pfit0 = fitLine(v0);
    vector<double> pfit1 = fitLine(v1);
    double a0 = pfit0[0];
    double b0 = pfit0[1];
    double a1 = pfit1[0];
    double b1 = v[n-1];

    // Construct the extended vector vx.
    for (int i = 0; i < 4*np; ++i) vx.push_back(b0 - a0*(double)(4*np-i));
    for (int i = 0; i < n; ++i) vx.push_back(v[i]);
    for (int i = 0; i < np; ++i) vx.push_back(b1 + a1*(double)(i+1));
    
    vecCsv(vx, "vx"); // Plot the extended array.
    
    // Filter the extended vector.
    vector<double> vxf = applyIIR(vx);
    
    vecCsv(vxf, "vxf"); // Plot the filtered extended array.
    
    // Select the segment containing the filtered original vector.
    for (int i=0; i<n; i++) vf.push_back( vxf[i + np + 4*np] );
    
    vecCsv(vf, "vf"); // Plot the final filtered array.
    
    // Delete the extended arrays.
    vx.clear();
    vxf.clear();
    
    return vf;
}

vector<double> LowPassFilter::applyIIR(vector<double> x)
{
    // Apply a causal filter to the data.
    // ns = length of signal.
    // nc = number of non-recursive coefficients c[i].
    // nd = number of recursive coefficients d[i].
    //
    // Note that c(i) is summed from i=1 to i=m (not i=0 to i=m-1):
    // y(k) = c(1)*x(k) + c(2)*x(k-1) + ... c(m)*x(k-m-1) +
    //        d(1)*y(k-1) + ... + d(n)*y(k-n)
    //
    int nx = (int)x.size();
    vector<double> y;
    for (int i=0; i<nx; i++) y.push_back(0);
    
    // Apply the filter.
    for (int k=0; k<nx; k++)
    {
        if (k < nc + 1) y[k] = x[k];
        else
        {
            // Sum non-recursive terms.
            for (int i=1; i<=nc; i++)
            {
                if (k-i>0) y[k] += c[i]*x[k-i+1];
            }
            
            // Sum recursive terms.
            if (nd>0)
            {
                for (int i=1; i<=nd; i++)
                {
                    if (k-i>0) y[k] += d[i]*y[k-i];
                }
            }
        }
    }
    
    return y;
}

// Fit a line y(k) = a*k + b to n points and return a and b.
vector<double> LowPassFilter::fitLine(vector<double> y)
{
    double nd = y.size();
    double sumX = 0;
    double sumY = 0;
    double sumXY = 0;
    double sumXX = 0;
    for (int i = 0; i < (int)nd; ++i)
    {
        double x = (double)i;
        sumX += x;
        sumY += y[i];
        sumXY += x * y[i];
        sumXX += x * x;
    }
    double denom = nd * sumXX - sumX * sumX;
    double a = (nd * sumXY - sumX * sumY) / denom;
    double b = (sumXX * sumY - sumX * sumXY) / denom;
    
    vector<double> pfit;
    pfit.push_back(a);
    pfit.push_back(b);
    return pfit;
}

void LowPassFilter::vecCsv(vector<double> v, string strFn)
{
    int n = (int)v.size();
    ofstream f(strDir + "csvSeed1d/" + strFn + ".csv");
    for (int i = 0; i < n; ++i)
    {
        string strRow = to_string(i) + ", " + to_string(v[i]);
        f << strRow << endl;
    }
    f.close();
}
