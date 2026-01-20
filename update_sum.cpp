#include "const.h"

void update_sum_Er(double** Er_q, double** Er_sum) {
    for(int j=0; j <= N_THETA; j++) {
        for(int i=0; i < N_R; i++) {
            Er_sum[i][j] += Er_q[i][j];
        }
    }
}

void update_sum_Etheta(double** Etheta_q, double** Etheta_sum) {
    for(int i=0; i <= N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            Etheta_sum[i][j] += Etheta_q[i][j];
        }
    }
}

void update_sum_Hphi(double** Hphi_q, double** Hphi_sum) {
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            Hphi_sum[i][j] += Hphi_q[i][j];
        }
    }
}

// void update_sum(double** Er_q, double** Er_sum, double** Etheta_q, double** Etheta_sum, double** Hphi_q, double** Hphi_sum) {
//     for(int j=0; j <= N_THETA; j++) {
//         for(int i=0; i < N_R; i++) {
//             Er_sum[i][j] += Er_q[i][j];
//         }
//     }
//     for(int i=0; i <= N_R; i++) {
//         for(int j=0; j < N_THETA; j++) {
//             Etheta_sum[i][j] += Etheta_q[i][j];
//         }
//     }
//     for(int i=0; i < N_R; i++) {
//         for(int j=0; j < N_THETA; j++) {
//             Hphi_sum[i][j] += Hphi_q[i][j];
//         }
//     }
// }

// void update_eh_sum(
//     double** etheta_q, double** etheta_sum, 
//     double** h_phir_q, double** h_phir_sum, 
//     double** h_phitheta_q, double** h_phitheta_sum) {
//         for(int i=0; i <= N_R; i++) {
//             for(int j=0; j < N_THETA; j++) {
//                 etheta_sum[i][j] += etheta_q[i][j];
//             }
//         }

//         for(int i=0; i < N_R; i++) {
//             for(int j=0; j < N_THETA; j++) {
//                 h_phir_sum[i][j] += h_phir_q[i][j];
//                 h_phitheta_sum[i][j] += h_phitheta_q[i][j];
//             }
//         }
// }