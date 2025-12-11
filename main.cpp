#include <stdio.h>
#include <math.h>
#include <time.h>
#include "matrix.h"

#include <fenv.h>
int feenableexcept(int excepts);
int fedisableexcept(int excepts);
int fegetexcept(void);

int main(int argc, char **argv)
{
    feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW | FE_UNDERFLOW);

    int n, m, k;
    double eps;
    char *filename = nullptr;
    if (!((argc == 5 || argc == 6) && sscanf(argv[1], "%d", &n) == 1 && n > 0 && sscanf(argv[2], "%d", &m) == 1 && sscanf(argv[3], "%lf", &eps) == 1 && sscanf(argv[4], "%d", &k) == 1))
    {
        printf("Usage: %s n m eps k <filename>\n", argv[0]);
        return -1;
    }
    if (argc == 6)
    {
        filename = argv[5];
    }
    else if (argc == 5 && k == 0)
    {
        printf("Usage: %s n m eps 0 filename\n", argv[0]);
        return -1;
    }

    double *a = new double[n * n];
    io_status st = init_matrix(a, n, k, filename);
    switch (st)
    {
    case io_status::SUCCESS:
        break;
    case io_status::ERROR_OPEN:
        printf("Cannot open %s\n", filename);
        break;
    case io_status::ERROR_READ:
        printf("Cannot read %s\n", filename);
        break;
    }
    if (st != io_status::SUCCESS)
    {
        delete[] a;
        return -1;
    }

    printf("Initial matrix:\n");
    print_matrix(a, n, m);
    for (int i = 0; i < n; i++)
    {
        for (int j = i; j < n; j++)
        {
            if (!CMP(a[i * n + j], a[j * n + i]))
            {
                printf("This method works only for symmetric matrix\n");
                delete[] a;
                return 0;
            }
        }
    }

    double norm_matr_a = norm(a, n);
    double res1 = tr(a, n), res2 = l2_norm(a, n);

    double t1 = clock();
    to_threediagonal(a, n, norm_matr_a);
    t1 = (clock() - t1) / CLOCKS_PER_SEC;

    // printf("Matrix after first part of algorithm:\n");
    // print_matrix(a, n, m);

    double t2 = clock();
    int its = 0;
    find_eigenvalue(a, n, eps, norm_matr_a, its);
    t2 = (clock() - t2) / CLOCKS_PER_SEC;

    res1 = fabs(res1 - tr(a, n)) / norm_matr_a;
    double s = 0;
    for (int i = 0; i < n; i++)
    {
        s += a[i * n + i] * a[i * n + i];
    }
    s = sqrt(s);
    res2 = fabs(res2 - s) / norm_matr_a;

    // printf("Matrix after second part of algorithm:\n");
    // print_matrix(a, n, m);
    printf("Eigenvalues of matrix:\n");
    int nn = (m < n ? m : n);
    for (int i = 0; i < nn; i++)
    {
        printf(" %10.3e", a[i * n + i]);
    }
    printf("\n");
    // printf("%lf %lf\n", f1(n), f2(n));
    printf("%s : Residual1 = %e Residual2 = %e Iterations = %d Iterations1 = %d Elapsed1 = %.2f Elapsed2 = %.2f\n", argv[0], res1, res2, its, its / n, t1, t2);

    delete[] a;
}