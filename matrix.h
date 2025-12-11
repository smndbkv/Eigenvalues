#ifndef MATRIX_H
#define MATRIX_H

#include "io_status.h"

#define MAX_ITARATION 1000
#define SIGN(x) (x >= 0 ? 1 : -1)

io_status init_matrix(double *a, int n, int k, const char *file_name);
double f(int k, int n, int i, int j);
void print_matrix(double *a, int n, int m, bool flag = false);
void householder_qr(double *a, int n, double *q, double *r);
void to_threediagonal(double *a, int n, double norm_matr_a);
double tr(double *a, int n);
double l2_norm(double *a, int n);
void hessenberg(double *a, int n);
double norm(double *a, int n);
void to_zero(double *a, int n, int nn);
void find_eigenvalue(double *a, int n, double eps, double norm_matr_a, int &its);
double f1(int n);
double f2(int n);
#endif