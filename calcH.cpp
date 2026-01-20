#include "const.h"
#include "head.h"

void calcH(double** Hphi_q, double** const Er_q, double** const Etheta_q, double** const Hphi_sum, double** const H_phir_q, double** const H_phitheta_q) {
    /*通常領域*/
    for(int i=0; i < N_R - L; i++) {
        for(int j=0; j < N_THETA - L; j++) {
            Hphi_q[i][j]
                = 2.0 / MU0 / s / r_i(i+0.5) / Delta_THETA * (Er_q[i][j+1] - Er_q[i][j])
                - 2.0 / MU0 / s / r_i(i+0.5) / Delta_R     * (r_i(i+1) * Etheta_q[i+1][j] - r_i(i) * Etheta_q[i][j])
                - 2.0 * Hphi_sum[i][j];
        }
    }

    /*領域A*/
    for(int i = N_R - L; i < N_R; i++) {
        for(int j = 0; j < N_THETA - L; j++) {
            Hphi_q[i][j] = H_phir_q[i][j] + H_phitheta_q[i][j];
        } 
    }

    /*領域B*/
    for(int i=0; i < N_R; i++) {
        for(int j = N_THETA - L; j < N_THETA; j++) {
            Hphi_q[i][j] = H_phir_q[i][j] + H_phitheta_q[i][j];
        }
    }
}

void calcH_phir(double** H_phir_q, double** const Etheta_q, double** const H_phir_sum, double** const Etheta_sum, double** const etheta_sum, double** const h_phir_sum) {
    /*全領域*/
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            double C1 = -beta_r(i+0.5) / MU0 / P_r(i+0.5);
            double C2 = -2.0 * r_i(i+0.5) / P_r(i+0.5);
            double C3 = -2.0 * beta_r(i+0.5) / MU0 / P_r(i+0.5);
            double C4 = -C3;
            double C5 = 2.0 * beta_r(i+0.5) * sigma_r(i+0.5) / P_r(i+0.5);

            H_phir_q[i][j] 
            = C1 * (1.0 / Delta_R) * (
                + P_r(i+1) * Etheta_q[i+1][j]
                - P_r(i  ) * Etheta_q[i  ][j]
            )
            + C2 * H_phir_sum[i][j]
            + C3 * (1.0 / Delta_R) * (
                + r_i(i+1) * Etheta_sum[i+1][j]
                - r_i(i  ) * Etheta_sum[i  ][j]
            )
            + C4 * (1.0 / Delta_R) * (
                + etheta_sum[i+1][j]
                - etheta_sum[i  ][j]
            )
            + C5 * h_phir_sum[i][j];
        }
    }

    // /*通常*/
    // for(int i=0; i < N_R - L; i++) {
    //     for(int j=0; j < N_THETA - L; j++) {
    //         H_phir_q[i][j] = 0;
    //     }
    // }

    // /*領域A*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     for(int j=0; j < N_THETA - L; j++) {
    //         double C1 = -beta_r(i+0.5) / MU0 / P_r(i+0.5);
    //         double C2 = -2.0 * r_i(i+0.5) / P_r(i+0.5);
    //         double C3 = -2.0 * beta_r(i+0.5) / MU0 / P_r(i+0.5);
    //         double C4 = -C3;
    //         double C5 = 2.0 * beta_r(i+0.5) * sigma_r(i+0.5) / P_r(i+0.5);

    //         H_phir_q[i][j] 
    //         = C1 * (1.0 / Delta_R) * (
    //             + P_r(i+1) * Etheta_q[i+1][j]
    //             - P_r(i  ) * Etheta_q[i  ][j]
    //         )
    //         + C2 * H_phir_sum[i][j]
    //         + C3 * (1.0 / Delta_R) * (
    //             + r_i(i+1) * Etheta_sum[i+1][j]
    //             - r_i(i  ) * Etheta_sum[i  ][j]
    //         )
    //         + C4 * (1.0 / Delta_R) * (
    //             + etheta_sum[i+1][j]
    //             - etheta_sum[i  ][j]
    //         )
    //         + C5 * h_phir_sum[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i < N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         double C1 = -beta_r(i+0.5) / MU0 / P_r(i+0.5);
    //         double C2 = -2.0 * r_i(i+0.5) / P_r(i+0.5);
    //         double C3 = -2.0 * beta_r(i+0.5) / MU0 / P_r(i+0.5);
    //         double C4 = -C3;
    //         double C5 = 2.0 * beta_r(i+0.5) * sigma_r(i+0.5) / P_r(i+0.5);

    //         H_phir_q[i][j] 
    //         = C1 * (1.0 / Delta_R) * (
    //             + P_r(i+1) * Etheta_q[i+1][j]
    //             - P_r(i  ) * Etheta_q[i  ][j]
    //         )
    //         + C2 * H_phir_sum[i][j]
    //         + C3 * (1.0 / Delta_R) * (
    //             + r_i(i+1) * Etheta_sum[i+1][j]
    //             - r_i(i  ) * Etheta_sum[i  ][j]
    //         )
    //         + C4 * (1.0 / Delta_R) * (
    //             + etheta_sum[i+1][j]
    //             - etheta_sum[i  ][j]
    //         )
    //         + C5 * h_phir_sum[i][j];
    //     }
    // }
}

void calcH_phitheta(double** H_phitheta_q, double** const Er_q, double** const H_phitheta_sum) {
    /*全領域*/
    for(int i = 0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            double C1 = beta_theta(j+0.5) / MU0 / r_i(i+0.5);
            double C2 = -s * beta_theta(j+0.5);

            H_phitheta_q[i][j]
            = C1 * (1.0 / Delta_THETA) * (
                + Er_q[i][j+1]
                - Er_q[i][j  ]
            )
            + C2 * H_phitheta_sum[i][j];
        }
    }

    // /*通常*/
    // for(int i=0; i < N_R - L; i++) {
    //     for(int j=0; j < N_THETA - L; j++) {
    //         H_phitheta_q[i][j] = 0;
    //     }
    // }

    // /*領域A*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     for(int j=0; j < N_THETA - L; j++) {
    //         double C1 = beta_theta(j+0.5) / MU0 / r_i(i+0.5);
    //         double C2 = -s * beta_theta(j+0.5);

    //         H_phitheta_q[i][j]
    //         = C1 * (1.0 / Delta_THETA) * (
    //             + Er_q[i][j+1]
    //             - Er_q[i][j  ]
    //         )
    //         + C2 * H_phitheta_sum[i][j];
    //     }
    // }

    // /*領域B*/
    // for(int i=0; i < N_R; i++) {
    //     for(int j = N_THETA - L; j < N_THETA; j++) {
    //         double C1 = beta_theta(j+0.5) / MU0 / r_i(i+0.5);
    //         double C2 = -s * beta_theta(j+0.5);

    //         H_phitheta_q[i][j]
    //         = C1 * (1.0 / Delta_THETA) * (
    //             + Er_q[i][j+1]
    //             - Er_q[i][j  ]
    //         )
    //         + C2 * H_phitheta_sum[i][j];
    //     }
    // }
}