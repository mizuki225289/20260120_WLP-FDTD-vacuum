#include "head.h"
#include "const.h"

void calc_etheta_q(double** etheta_q, double** Etheta_q, double** Etheta_sum, double** etheta_sum) {
    // /*領域A*/
    // for(int i = N_R - L; i <= N_R; i++) {
    //     for(int j=0; j < N_THETA - L; j++) {
    //         etheta_q[i][j]
    //         = P_r(i) * Etheta_q[i][j] 
    //         + 2.0 * r_i(i) * Etheta_sum[i][j]
    //         - 2.0 * etheta_sum[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i <= N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         etheta_q[i][j]
    //         = P_r(i) * Etheta_q[i][j] 
    //         + 2.0 * r_i(i) * Etheta_sum[i][j]
    //         - 2.0 * etheta_sum[i][j];
    //     }
    // }

    for(int i=0; i <= N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            etheta_q[i][j]
            = P_r(i) * Etheta_q[i][j] 
            + 2.0 * r_i(i) * Etheta_sum[i][j]
            - 2.0 * etheta_sum[i][j];
        }
    }
}

void calc_h_phir_q(double** h_phir_q, double** H_phir_q, double** H_phir_sum, double** h_phir_sum) {
    // /*領域A*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     for(int j = 0; j < N_THETA - L; j++) {
    //         h_phir_q[i][j] 
    //         = P_r(i+0.5) * H_phir_q[i][j]
    //         + 2.0 * r_i(i+0.5) * H_phir_sum[i][j] 
    //         - 2.0 * h_phir_sum[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i < N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         h_phir_q[i][j] 
    //         = P_r(i+0.5) * H_phir_q[i][j]
    //         + 2.0 * r_i(i+0.5) * H_phir_sum[i][j] 
    //         - 2.0 * h_phir_sum[i][j];
    //     }
    // }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            h_phir_q[i][j] 
            = P_r(i+0.5) * H_phir_q[i][j]
            + 2.0 * r_i(i+0.5) * H_phir_sum[i][j] 
            - 2.0 * h_phir_sum[i][j];
        }
    }
}

void calc_h_phitheta_q(double** h_phitheta_q, double** hphi_q, double** h_phir_q) {
    // /*領域A*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     for(int j = 0; j < N_THETA - L; j++) {
    //         h_phitheta_q[i][j] = hphi_q[i][j] - h_phir_q[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i < N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         h_phitheta_q[i][j] = hphi_q[i][j] - h_phir_q[i][j];
    //     }
    // }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            h_phitheta_q[i][j] = hphi_q[i][j] - h_phir_q[i][j];
        }
    }
}

void calc_hphi_q(double** hphi_q, double** Hphi_q, double** hphi_sum, double** Hphi_sum) {
    // /*領域A*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     for(int j = 0; j < N_THETA - L; j++) {
    //         hphi_q[i][j]
    //         = P_r(i+0.5) * Hphi_q[i][j]
    //         + 2.0 * r_i(i+0.5) * Hphi_sum[i][j]
    //         - 2.0 * hphi_sum[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i < N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         hphi_q[i][j]
    //         = P_r(i+0.5) * Hphi_q[i][j]
    //         + 2.0 * r_i(i+0.5) * Hphi_sum[i][j]
    //         - 2.0 * hphi_sum[i][j];
    //     }
    // }

    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            hphi_q[i][j]
            = P_r(i+0.5) * Hphi_q[i][j]
            + 2.0 * r_i(i+0.5) * Hphi_sum[i][j]
            - 2.0 * hphi_sum[i][j];
        }
    }
}