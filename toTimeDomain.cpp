#include "const.h"

void toTimeDomain(double* timeDomain, double* WLPcoef, double** Laguerre) {
    for(int t=0; t < N_t; t++) {
        double tmp = 0;
        for(int p=0; p < q_MAX; p++) {
            tmp += WLPcoef[p] * Laguerre[p][t];
        }
        timeDomain[t] = tmp;
    }
}

void toTimeDomain_q(int q, double*** Er_t, double*** Etheta_t, double*** Hphi_t, double** Er_q, double** Etheta_q, double** Hphi_q, double** Laguerre) {
    for(int j=0; j <= N_THETA; j++) {
        for(int i=0; i < N_R; i++) {
            for(int t=0; t < N_t; t++) {
                Er_t[i][j][t] += Er_q[i][j] * Laguerre[q][t];
            }
        }
    }
    for(int i=0; i <= N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                Etheta_t[i][j][t] += Etheta_q[i][j] * Laguerre[q][t];
            }
        }
    }
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                Hphi_t[i][j][t] += Hphi_q[i][j] * Laguerre[q][t];
            }
        }
    }
}

void toTimedomain_eh_q(
    int q, 
    double*** etheta_t, double** etheta_q,
    double*** H_phir_t, double** H_phir_q,
    double*** H_phitheta_t, double** H_phitheta_q,
    double*** h_phir_t, double** h_phir_q,
    double*** h_phitheta_t, double** h_phitheta_q,
    double*** h_phi_t, double** hphi_q,
    double** Laguerre
) {
    for(int i=0; i <= N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                etheta_t[i][j][t] += etheta_q[i][j] * Laguerre[q][t];
            }
        }
    }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                H_phir_t[i][j][t] += H_phir_q[i][j] * Laguerre[q][t];
            }
        }
    }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                H_phitheta_t[i][j][t] += H_phitheta_q[i][j] * Laguerre[q][t];
            }
        }
    }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                h_phir_t[i][j][t] += h_phir_q[i][j] * Laguerre[q][t];
            }
        }
    }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                h_phitheta_t[i][j][t] += h_phitheta_q[i][j] * Laguerre[q][t];
            }
        }
    }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            for(int t=0; t < N_t; t++) {
                h_phi_t[i][j][t] += hphi_q[i][j] * Laguerre[q][t];
            }
        }
    }
}