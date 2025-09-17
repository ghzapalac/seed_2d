// Matrix operations including polynomial fit.
#ifndef matrix_h
#define matrix_h

#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

using std::string;

#define TINY 1.0e-20

class matrix
{
public:
    matrix() { }
    ~matrix() { }
    double* polyCoef(double* x, double* y, int n, int nOrder);
private:
    struct LUMatrix { string status; double** A; int* indx; double d; };
    struct LUMatrix ludcmp(double** a, int n);
    double* lubksb(double** a, int n, int* indx, double* b);
};

#endif
