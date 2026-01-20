#include "const.h"

void calcWLPcoef(double* coef, double* array, double** Laguerre) {
    for(int q=0; q < q_MAX; q++) {
        double tmp = 0;
        for(int t=0; t < N_t; t++) {
            tmp += s * array[t] * Laguerre[q][t] * Delta_t;
        }
        coef[q] = tmp;
    }
}