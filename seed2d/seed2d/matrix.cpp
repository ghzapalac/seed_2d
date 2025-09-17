// Matrix operations including polynomial fit.

#include "matrix.hpp"

// Polynomial fit:
// n is the number of points
// m is the order of the polynomial
// The coefficients are ordered and in Matlab polyfit:
// yfit = C[1]*x^m + C[2]*x^(m-1) + ... + C[m]*x + C[m+1]
double* matrix::polyCoef(double* xpts, double* ypts, int n, int nOrder)
{
    int m = nOrder;
    double* C = (double*)malloc((m+2)*sizeof(double));
    double* Tx = (double*)malloc((2*m+1)*sizeof(double));
    double* Ty = (double*)malloc((m+1)*sizeof(double));
    double* sumTx = (double*)malloc((2*m+1)*sizeof(double));
    double* sumTy = (double*)malloc((m+1)*sizeof(double));
    
    double* B = (double*)malloc((m+2)*sizeof(double));
    double** A = (double**)malloc((m+2)*sizeof(double*));
    for (int i=0; i<m+2; i++) A[i] = (double*)malloc((m+2)*sizeof(double));
    
    for (int i=0; i<=2*m; i++) sumTx[i] = 0;
    for (int i=0; i<=m; i++) sumTy[i] = 0;
    
    for (int i=0; i<n; i++)
    {
        double x = xpts[i];
        double y = ypts[i];
        
        Tx[0] = 1;
        for (int i=1; i<=2*m; i++) Tx[i] = Tx[i-1]*x;
        for (int i=0; i<=2*m; i++) sumTx[i] += Tx[i];
        
        Ty[0] = y;
        for (int i=1; i<=m; i++) Ty[i] = Ty[i-1]*x;
        for (int i=0; i<=m; i++) sumTy[i] += Ty[i];
    }
    
    for (int i=1; i<=m+1; i++)
    {
        for (int j=1; j<=m+1; j++)
        {
            A[i][j] = sumTx[m+i-j];
        }
    }
    for (int i=1; i<=m+1; i++) B[i] = sumTy[i-1];
    
    struct LUMatrix result = ludcmp(A, m+1);
    C = lubksb(result.A, m+1, result.indx, B);
    return C;
}

struct matrix::LUMatrix matrix::ludcmp(double** a, int n)
{
    int i, imax = 0, j, k;
    double big, dum, sum, temp;
    double* vv = (double*)malloc((n+1)*sizeof(double));
    struct LUMatrix output;
    int* indx = (int*)malloc((n+1)*sizeof(int));
    output.status = "Nonsingular matrix.";
    
    double d = 1.0;
    for (i=1; i<=n; i++)
    {
        big = 0.0;
        for (j=1; j<=n; j++)
        {
            if ((temp = fabs(a[i][j])) > big) { big = temp; }
        }
        if (big==0)
        {
            output.status = "Singular matrix.";
            break;
        }
        vv[i] = 1.0/big;
    }
    
    if (output.status == "Nonsingular matrix.")
    {
        for (j=1; j<=n; j++)
        {
            for (i=1; i<j; i++)
            {
                sum = a[i][j];
                for (k=1; k<i; k++) sum -= a[i][k]*a[k][j];
                a[i][j] = sum;
            }
            
            big = 0.0;
            for (i=j; i<=n; i++)
            {
                sum = a[i][j];
                for (k=1; k<j; k++) sum -= a[i][k]*a[k][j];
                a[i][j] = sum;
                if ((dum=vv[i]*fabs(sum)) >= big)
                {
                    big = dum;
                    imax = i;
                }
            }
            
            if (j != imax)
            {
                for (k=1; k<=n; k++)
                {
                    dum = a[imax][k];
                    a[imax][k] = a[j][k];
                    a[j][k] = dum;
                }
                d = -d;
                vv[imax] = vv[j];
            }
            indx[j] = imax;
            
            if (a[j][j] == 0) a[j][j] = TINY;
            
            if (j != n)
            {
                dum = 1.0/a[j][j];
                for (i=j+1; i<=n; i++) a[i][j] *= dum;
            }
        }
    }
    
    // No errors.
    output.A = a;
    output.indx = indx;
    output.d = d;
    return output;
    
} // End of method ludcmp().

double* matrix::lubksb(double** a, int n, int* indx, double* b)
{
    int i, ii = 0, ip, j;
    double sum;
    
    for (i=1; i<=n; i++)
    {
        ip = indx[i];
        sum = b[ip];
        b[ip] = b[i];
        if (ii != 0)
        {
            for (j=ii; j<=i-1; j++) sum -= a[i][j]*b[j];
        }
        else if (sum != 0) ii = i;
        b[i] = sum;
    }
    
    for (i=n; i>=1; i--)
    {
        sum = b[i];
        for (j=i+1; j<=n; j++) sum -= a[i][j]*b[j];
        b[i] = sum/a[i][i];
    }
    
    return b;
} // End of method lubksb().
