#ifndef INVERSE_FIT_H
#define INVERSE_FIT_H

#include "vec.h"

Vec<6> gauss_jordan(Mat<6, 6> A, Vec<6> b);

void run_inverse_fit();

#endif