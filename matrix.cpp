#include <stdio.h>
#include <iostream>
#include <math.h>
#include "matrix.h"
#include "io_status.h"

io_status init_matrix(double *a, int n, int k, const char *file_name)
{
    if (k != 0)
    {
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                a[i * n + j] = f(k, n, i, j);
            }
        }
    }
    else
    {
        FILE *fp;
        int i, j;
        if (!(fp = fopen(file_name, "r")))
            return io_status::ERROR_OPEN;

        for (i = 0; i < n; i++)
        {
            for (j = 0; j < n; j++)
            {
                if (fscanf(fp, "%lf", a + i * n + j) != 1)
                {
                    fclose(fp);
                    return ERROR_READ;
                }
            }
        }
        fclose(fp);
    }
    return io_status::SUCCESS;
}

double f(int k, int n, int i, int j)
{
    switch (k)
    {
    case 1:
        return n - std::max(i + 1, j + 1) + 1;
        break;
    case 2:
        if (i == j)
        {
            return 2;
        }
        else if (std::abs(i - j) == 1)
        {
            return -1;
        }
        return 0;
        break;
    case 3:
        if (i == j && j < n - 1)
        {
            return 1;
        }
        else if (j == n - 1)
        {
            return i + 1;
        }
        else if (i == n - 1)
        {
            return j + 1;
        }
        return 0;
        break;
    case 4:
        return 1. / (i + j + 1);
        break;
    }
    return 0;
}

void print_matrix(double *a, int n, int m, bool flag)
{
    if (flag)
    {
        printf("---------------------\n");
    }
    int nn = std::min(n, m);
    for (int i = 0; i < nn; i++)
    {
        for (int j = 0; j < nn; j++)
        {
            printf(" %10.3e", a[i * n + j]);
        }
        printf("\n");
    }
    if (flag)
    {
        printf("---------------------\n");
    }
}

double dot_product(double *a, double *b, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++)
    {
        s += a[i] * b[i];
    }
    return s;
}

double tr(double *a, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++)
    {
        s += a[i * n + i];
    }
    return s;
}
double l2_norm(double *a, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
        {
            s += a[i * n + j] * a[j * n + i];
        }
    }
    return sqrt(s);
}

double norm(double *a, int n)
{
    int i, j;
    double max = -1, s = 0;
    for (i = 0; i < n; i++)
    {
        s = 0;
        for (j = 0; j < n; j++)
        {
            s += fabs(a[i * n + j]);
        }
        if (max < s)
        {
            max = s;
        }
    }
    return max;
}
void to_threediagonal(double *a, int n)
{
    double *x = new double[n];
    double *y = new double[n];
    int i;
    int j;
    double s = 0;
    int k = 0;
    // printf("tr(a) = %lf\n", tr(a, n));
    // printf("l2_norm(a) = %lf\n", l2_norm(a, n));
    for (k = 0; k < n - 2; k++)
    {
        s = 0;
        for (j = k + 2; j < n; j++)
        {
            s += a[j * n + k] * a[j * n + k];
        }
        // double nrm_a = (a[(k + 1) * n + k] < 0 ? sqrt(a[(k + 1) * n + k] * a[(k + 1) * n + k] + s) : -sqrt(a[(k + 1) * n + k] * a[(k + 1) * n + k] + s));
        double nrm_a = sqrt(a[(k + 1) * n + k] * a[(k + 1) * n + k] + s);
        x[k + 1] = a[(k + 1) * n + k] - nrm_a;
        for (j = k + 2; j < n; j++)
        {
            x[j] = a[j * n + k];
        }
        double nrm = sqrt(x[k + 1] * x[k + 1] + s);
        if (nrm < EPS)
        {
            continue;
        }
        for (j = k + 1; j < n; j++)
        {
            x[j] = x[j] / nrm;
            // printf("%lf\n", x[j]);
        }
        // x - вектор отражения

        a[(k + 1) * n + k] = a[k * n + k + 1] = nrm_a;
        for (i = k + 2; i < n; i++)
        {
            a[i * n + k] = a[k * n + i] = 0;
        }

        for (i = k + 1; i < n; i++)
        {
            s = 0;
            for (j = k + 1; j < n; j++)
            {
                s += a[i * n + j] * x[j];
            }
            y[i] = s;
        }
        // print_matrix(a, n, 5);
        // printf("tr(a) = %lf\n", tr(a, n));

        double alpha = dot_product(x + k + 1, y + k + 1, n - k - 1);
        // printf("%lf\n", alpha);

        for (j = k + 1; j < n; j++)
        {
            y[j] = 2 * (y[j] - alpha * x[j]);
            // printf("%lf\n", y[j]);
        }

        for (i = k + 1; i < n; i++)
        {
            for (j = i; j < n; j++)
            {
                a[j * n + i] = a[i * n + j] = a[i * n + j] - y[i] * x[j] - x[i] * y[j];
            }
        }
        // print_matrix(a, n, 5);
        // printf("tr(a) = %lf\n", tr(a, n));
        //  printf("l2_norm(a) = %lf\n", l2_norm(a, n));
    }

    delete[] y;
    delete[] x;
}

void to_zero(double *a, int n, int nn)
{
    int i, j;
    for (i = 0; i < nn; i++)
    {
        for (j = 0; j < nn; j++)
        {
            if (i != j && i != j + 1 && j != i + 1)
            {
                a[i * n + j] = 0;
            }
        }
    }
}
void find_eigenvalue(double *a, int n, double eps, double norm_matr_a, int &its)
{
    int i, j, l;
    int k = 0;
    double s = 0;
    double *x0 = new double[n];
    for (i = 0; i < n; i++)
        x0[i] = 0;
    double *x1 = new double[n];
    for (i = 0; i < n; i++)
        x1[i] = 0;
    double *diag = new double[n]();
    double *diag_up = new double[n]();
    double *diag_down = new double[n]();

    print_matrix(a, n, 5);
    i = 0;
    diag_up[i] = a[i * n + i + 1];
    diag[i] = a[i * n + i];
    for (i = 1; i < n - 1; i++)
    {
        diag_up[i] = a[i * n + i + 1];
        diag[i] = a[i * n + i];
        diag_down[i - 1] = a[i * n + i - 1];
    }
    diag[i] = a[i * n + i];
    diag_down[i - 1] = a[i * n + i - 1];

    for (i = 0; i < n; i++)
    {
        printf("%lf ", diag_down[i]);
    }
    printf("\n");
    int iterate = 0;
    // double *y = new double[n];
    double alpha = 0;
    const double param = 0.9; // 0 <= param <= 1
    for (l = 0; l < n - 1; l++)
    {
        int nn = n - l;
        // if (fabs(a[(nn - 1) * n + nn - 2]) < eps * norm_matr_a)
        // {
        //     continue;
        // }
        // double shift = a[(nn - 1) * n + (nn - 1)] - 0.5 * a[(nn - 1) * n + (nn - 2)];
        // double shift = a[(nn - 1) * n + (nn - 1)] + 0.5 * a[(nn - 1) * n + (nn - 2)];
        double shift;
        double r = a[(nn - 1) * n + (nn - 1)] - 0.5 * a[(nn - 1) * n + (nn - 2)];
        double tr_a = a[(nn - 1) * n + (nn - 1)] + a[(nn - 2) * n + (nn - 2)];
        double det_a = a[(nn - 2) * n + (nn - 2)] * a[(nn - 1) * n + (nn - 1)] - a[(nn - 1) * n + (nn - 2)] * a[(nn - 2) * n + (nn - 1)];
        if (tr_a * tr_a - 4 * det_a >= 0)
        {
            double lambda1 = tr_a + sqrt(tr_a * tr_a - 4 * det_a);
            double lambda2 = tr_a - sqrt(tr_a * tr_a - 4 * det_a);
            double d1 = fabs(lambda1 - a[(nn - 1) * n + (nn - 1)]);
            double d2 = fabs(lambda2 - a[(nn - 1) * n + (nn - 1)]);
            if (d1 < d2)
            {
                shift = param * r + (1 - param) * lambda1;
            }
            else
            {
                shift = param * r + (1 - param) * lambda2;
            }
        }
        else
        {
            shift = r;
        }

        // shift = a[(nn - 1) * n + (nn - 1)];
        for (i = 0; i < nn; i++)
        {
            // a[i * n + i] -= shift;
            diag[i] -= shift;
        }
        for (iterate = 0; iterate < MAX_ITARATION; iterate++)
        {
            // №1 делаем свдиг
            // print_matrix(a, n, 51, true);

            // строим QR разложение для A_itr - shift * I
            for (k = 0; k < nn - 1; k++)
            {
                s = diag_down[k] * diag_down[k];
                double nrm_a = sqrt(diag[k] * diag[k] + s);
                // nrm_a = (a[k * n + k] < 0 ? nrm_a : -nrm_a);
                x0[k] = diag[k] - nrm_a;
                x1[k] = diag_down[k];
                double nrm = sqrt(x0[k] * x0[k] + s);
                if (nrm < EPS)
                {
                    continue;
                }
                x0[k] = x0[k] / nrm;
                x1[k] = x1[k] / nrm;

                diag[k] = nrm_a;
                diag_down[k] = 0;
                for (j = k + 1; j < nn; j++)
                {
                    alpha = 2 * (a[k * n + j] * x0[k] + a[(k + 1) * n + j] * x1[k]);
                    a[k * n + j] = a[k * n + j] - alpha * x0[k];
                    a[(k + 1) * n + j] = a[(k + 1) * n + j] - alpha * x1[k];
                }
            }
            // printf("iter  = %d\n", iterate);
            // print_matrix(a, n, 10, true);
            //  находим A_{itr+1} = RQ + shift * I
            for (k = 0; k < nn - 1; k++)
            {

                for (j = k; j < nn; j++)
                {
                    alpha = 2 * (a[j * n + k] * x0[k] + a[j * n + k + 1] * x1[k]);
                    a[j * n + k] = a[j * n + k] - alpha * x0[k];
                    a[j * n + (k + 1)] = a[j * n + (k + 1)] - alpha * x1[k];
                }
            }
            for (i = 0; i < nn; i++)
            {
                int h = (i + 3 < nn ? i + 3 : nn);
                for (j = i + 1; j < h; j++)
                {
                    // if (i != nn - 1)
                    // {
                    //     if (a[j * n + i] < eps * norm_matr_a)
                    //     {
                    //         a[j * n + i] += eps * norm_matr_a;
                    //     }
                    //     else if (a[j * n + i] > -eps * norm_matr_a)
                    //     {
                    //         a[j * n + i] -= eps * norm_matr_a;
                    //     }
                    // }
                    a[i * n + j] = a[j * n + i];
                }
                // a[i * n + i] += shift;
            }
            if (fabs(a[(nn - 1) * n + nn - 2]) < eps * norm_matr_a)
            {
                break;
            }
        }
        for (i = 0; i < nn; i++)
        {
            a[i * n + i] += shift;
        }
        /*if (iterate == MAX_ITARATION)
        {
            double tr_a = a[(nn - 1) * n + (nn - 1)] + a[(nn - 2) * n + (nn - 2)];
            double det_a = a[(nn - 2) * n + (nn - 2)] * a[(nn - 1) * n + (nn - 1)] - a[(nn - 1) * n + (nn - 2)] * a[(nn - 2) * n + (nn - 1)];
            if (tr_a * tr_a - 4 * det_a >= 0)
            {
                double lambda1 = tr_a + sqrt(tr_a * tr_a - 4 * det_a);
                double lambda2 = tr_a - sqrt(tr_a * tr_a - 4 * det_a);
                double d1 = fabs(lambda1 - a[(nn - 1) * n + (nn - 1)]);
                double d2 = fabs(lambda2 - a[(nn - 1) * n + (nn - 1)]);
                if (d1 < d2)
                {
                    shift = lambda1;
                }
                else
                {
                    shift = lambda2;
                }
            }
            else
            {
                continue;
            }
            for (iterate = 0; iterate < MAX_ITARATION; iterate++)
            {
                // №1 делаем свдиг
                for (i = 0; i < nn; i++)
                {
                    a[i * n + i] -= shift;
                }
                // print_matrix(a, n, 5, true);

                // строим QR разложение для A_itr - shift * I
                for (k = 0; k < nn - 1; k++)
                {
                    s = a[(k + 1) * n + k] * a[(k + 1) * n + k];
                    double nrm_a = sqrt(a[k * n + k] * a[k * n + k] + s);
                    // nrm_a = (a[k * n + k] < 0 ? nrm_a : -nrm_a);
                    x0[k] = a[k * n + k] - nrm_a;
                    x1[k] = a[(k + 1) * n + k];
                    double nrm = sqrt(x0[k] * x0[k] + s);
                    if (nrm < eps * norm_matr_a)
                    {
                        continue;
                    }
                    x0[k] = x0[k] / nrm;
                    x1[k] = x1[k] / nrm;

                    a[k * n + k] = nrm_a;
                    a[(k + 1) * n + k] = 0;
                    for (j = k + 1; j < nn; j++)
                    {
                        alpha = 2 * (a[k * n + j] * x0[k] + a[(k + 1) * n + j] * x1[k]);
                        a[k * n + j] = a[k * n + j] - alpha * x0[k];
                        a[(k + 1) * n + j] = a[(k + 1) * n + j] - alpha * x1[k];
                    }
                }
                // находим A_{itr+1} = RQ + shift * I
                for (k = 0; k < nn - 1; k++)
                {
                    for (j = k; j < nn; j++)
                    {
                        alpha = 2 * (a[j * n + k] * x0[k] + a[j * n + k + 1] * x1[k]);
                        a[j * n + k] = a[j * n + k] - alpha * x0[k];
                        a[j * n + (k + 1)] = a[j * n + (k + 1)] - alpha * x1[k];
                    }
                }
                for (i = 0; i < nn; i++)
                {
                    int h = (i + 3 < nn ? i + 3 : nn);
                    for (j = i; j < h; j++)
                    {
                        a[i * n + j] = a[j * n + i];
                    }
                    a[i * n + i] += shift;
                }
                if (fabs(a[(nn - 1) * n + nn - 2]) < eps * norm_matr_a)
                {
                    break;
                }
            }
        }*/
        its += iterate;
    }

    delete[] x0;
    delete[] x1;
}

double f1(int n)
{
    return 0.5 * (n + 1 + sqrt((double)(n - 1) * (4 * n - 3) * (n + 1) / 3.));
}
double f2(int n)
{
    return 0.5 * (n + 1 - sqrt((double)(n - 1) * (4 * n - 3) * (n + 1) / 3.));
}