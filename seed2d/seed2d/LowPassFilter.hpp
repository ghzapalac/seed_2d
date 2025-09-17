// Digital low-pass filter.
#ifndef LowPassFilter_hpp
#define LowPassFilter_hpp

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#include <iostream>
#include <fstream>
#include <string>
#include <vector>

using namespace std;

class LowPassFilter
{
public:
    LowPassFilter(int npts);
    ~LowPassFilter();
    vector<double> filter(vector<double> v);
private:
    vector<double> applyIIR(vector<double> data);
    double* c;
    double* d;
    int nc;
    int nd;
    int np;
    vector<double> fitLine(vector<double> y);
    void vecCsv(vector<double> y, string strFn);
    const string strDir = "ArcticCooling/Simulations/";
};

#endif // LowPassFilter_hpp
