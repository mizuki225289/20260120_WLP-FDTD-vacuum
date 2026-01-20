#include </eigen-3.4.0/Eigen/Sparse>
#include <iostream>
#include "head.h"
#include "const.h"

void update_beta(
    double* b, 
    double** const Hphi_sum, 
    double** const Er_sum, 
    double** const Etheta_sum, 
    double** const H_phir_sum,
    double** const H_phitheta_sum,
    double** const etheta_sum,
    double** const h_phir_sum,
    double** const h_phitheta_sum,
    bool isPEC) {
    /* ***** 通常領域 ***** */
    /*下端　i=0*/
    // std::cout << "aa" << std::endl;
    if(isPEC == true) {
        for(int j=0; j < N_THETA - L; j++) {
            b[index_theta(0, j)] = 0;
        }
    } else {
        for(int j=0; j < N_THETA - L; j++) {
            b[index_theta(0, j)] = (-s / 2.0 / C0) * (Etheta_sum[1][j] + Etheta_sum[0][j]);
        }
    }

    /*左端　j=0 回転中心*/
    // std::cout << "bb" << std::endl;
    for(int i=0; i < N_R - L; i++) {
        double R = r_i(i+0.5) * Delta_THETA / 2.0;
        b[index_r(i, 0)] = (-8.0 / EPS0 / s) * (1.0 / R) * Hphi_sum[i][0] - 2.0 * Er_sum[i][0];
    }

    /*その他・r方向*/
    // std::cout << "cc" << std::endl;
    for(int j=1; j < N_THETA - L; j++) {
        for(int i=0; i < N_R - L; i++) {
            b[index_r(i, j)]
                = (-4.0 / EPS0 / s) * (1.0 / r_i(i+0.5) / sin_j(j)) * (1.0 / Delta_THETA)
                * (sin_j(j+0.5) * Hphi_sum[i][j] - sin_j(j-0.5) * Hphi_sum[i][j-1])
                - 2.0 * Er_sum[i][j];
        }
    }

    /*その他・θ方向*/
    // std::cout << "dd" << std::endl;
    for(int i=1; i < N_R - L; i++) {
        for(int j=0; j < N_THETA - L; j++) {
            b[index_theta(i, j)]
                = (4.0 / EPS0 / s) * (1.0 / r_i(i) / Delta_R)
                * (r_i(i+0.5) * Hphi_sum[i][j] - r_i(i-0.5) * Hphi_sum[i-1][j])
                - 2.0 * Etheta_sum[i][j];
        }
    }

    /* ***** 領域A ***** */
    /* r方向 */
    /*左端（回転中心） j=0*/
    // std::cout << "ee" << std::endl;
    for(int i = N_R - L; i < N_R; i++) {
        double R = r_i(i+0.5) * Delta_THETA / 2.0;
        double C = 4.0 / EPS0 / s / R;

        double C1 = C * 2.0 * r_i(i+0.5) / P_r(i+0.5);
        double C2 = C * 2.0 * beta_r(i+0.5) / MU0 / P_r(i+0.5) / Delta_R;
        double C3 = C * 2.0 * beta_r(i+0.5) * sigma_r(i+0.5) / P_r(i+0.5);
        double C4 = C * s * beta_theta(0.5);

        b[index_r(i, 0)] =
            - C1 * H_phir_sum[i][0]
            - C2 * (r_i(i+1) * Etheta_sum[i+1][0] - r_i(i) * Etheta_sum[i][0])
            + C2 * (etheta_sum[i+1][0] - etheta_sum[i][0])
            + C3 * h_phir_sum[i][0]
            - C4 * H_phitheta_sum[i][0]
            - 2.0 * Er_sum[i][0];
    }

    /*それ以外*/
    // std::cout << "ff" << std::endl;
    for(int j=1; j < N_THETA - L; j++) {
        for(int i = N_R - L; i < N_R; i++) {
            double C1 = -s * beta_theta(j);
            double C2 = -2.0 * C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C3 = - 2.0 * beta_theta(j) / EPS0 / P_r(i+0.5) / sin_j(j);
            double C4 = - s * beta_theta(j) / EPS0 / r_i(i+0.5) / sin_j(j);
            double C5 = 2.0 * C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C6 = 2.0 * beta_r(i+0.5) * beta_theta(j) * sigma_r(i+0.5) / EPS0 / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);

            b[index_r(i, j)] 
                = C1 * Er_sum[i][j]
                + C2 * (1.0 / Delta_R / Delta_THETA) * (
                    + sin_j(j+0.5) * r_i(i+1) * Etheta_sum[i+1][j  ]
                    - sin_j(j-0.5) * r_i(i+1) * Etheta_sum[i+1][j-1]
                    - sin_j(j+0.5) * r_i(i  ) * Etheta_sum[i  ][j  ]
                    + sin_j(j-0.5) * r_i(i  ) * Etheta_sum[i  ][j-1]
                )
                + C3 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * H_phir_sum[i][j]
                    - sin_j(j-0.5) * H_phir_sum[i][j-1]
                )
                + C4 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * beta_theta(j+0.5) * H_phitheta_sum[i][j]
                    - sin_j(j-0.5) * beta_theta(j-0.5) * H_phitheta_sum[i][j-1]
                )
                + C5 * (1.0 / Delta_R / Delta_THETA) * (
                    + sin_j(j+0.5) * etheta_sum[i+1][j  ]
                    - sin_j(j-0.5) * etheta_sum[i+1][j-1]
                    - sin_j(j+0.5) * etheta_sum[i  ][j  ]
                    + sin_j(j-0.5) * etheta_sum[i  ][j-1]
                )
                + C6 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * h_phir_sum[i][j]
                    - sin_j(j-0.5) * h_phir_sum[i][j-1]
                );
        }
    }

    /* θ方向 */
    /*上端 i=N_R*/
    // std::cout << "gg" << std::endl;
    for(int j=0; j < N_THETA - L; j++) {
        b[index_theta(N_R, j)] = 0;
    }

    /*それ以外*/
    // std::cout << "hh" << std::endl;
    for(int i = N_R - L; i < N_R; i++) {
        for(int j=0; j < N_THETA - L; j++) {
            double C1 = -2.0 * r_i(i) / P_r(i);
            double C2 = 2.0 * C0 * C0 * beta_r(i) / P_r(i);
            double C3 = -beta_r(i) / EPS0 / P_r(i);
            double C4 = 2.0 * beta_r(i) * sigma_r(i) / P_r(i);
            double C5 = -2.0 * beta_r(i) * C0 * C0 / P_r(i);
            double C6 = 2.0 * beta_r(i) / EPS0 / P_r(i);
            double C7 = 2.0 * beta_r(i) / EPS0 / P_r(i);

            b[index_theta(i, j)]
            = C1 * Etheta_sum[i][j]
            + C2 * (1.0 / Delta_R / Delta_R) * (
                + beta_r(i+0.5) * r_i(i+1) * Etheta_sum[i+1][j]
                - (beta_r(i+0.5) + beta_r(i-0.5)) * r_i(i) * Etheta_sum[i][j]
                + beta_r(i-0.5) * r_i(i-1) * Etheta_sum[i-1][j]
            )
            + C3 * (1.0 / Delta_R) * (
                + (2.0 * r_i(i+0.5) - s * beta_theta(j+0.5) * P_r(i+0.5)) * H_phitheta_sum[i][j]
                - (2.0 * r_i(i-0.5) - s * beta_theta(j+0.5) * P_r(i-0.5)) * H_phitheta_sum[i-1][j]
            ) 
            + C4 * etheta_sum[i][j]
            + C5 * (1.0 / Delta_R / Delta_R) * (
                + beta_r(i+0.5) * etheta_sum[i+1][j]
                - (beta_r(i+0.5) + beta_r(i-0.5)) * etheta_sum[i][j]
                + beta_r(i-0.5) * etheta_sum[i-1][j]
            ) 
            + C6 * (1.0 / Delta_R) * (
                + (1.0 - beta_r(i+0.5) * sigma_r(i+0.5)) * h_phir_sum[i][j]
                - (1.0 - beta_r(i-0.5) * sigma_r(i-0.5)) * h_phir_sum[i-1][j]
            )
            + C7 * (1.0 / Delta_R) * (
                + h_phitheta_sum[i][j]
                - h_phitheta_sum[i-1][j]
            );
        }
    }

    /* ***** 領域B ***** */
    /* r方向 */
    /*右端 j = N_theta*/
    // std::cout << "ii" << std::endl;
    for(int i=0; i < N_R; i++) {
        b[index_r(i, N_THETA)] = 0;
    }

    /*その他*/
    // std::cout << "jj" << std::endl;
    for(int j = N_THETA - L; j < N_THETA; j++) {
        for(int i=0; i < N_R; i++) {
            double C1 = -s * beta_theta(j);
            double C2 = -2.0 * C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C3 = - 2.0 * beta_theta(j) / EPS0 / P_r(i+0.5) / sin_j(j);
            double C4 = - s * beta_theta(j) / EPS0 / r_i(i+0.5) / sin_j(j);
            double C5 = 2.0 * C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C6 = 2.0 * beta_r(i+0.5) * beta_theta(j) * sigma_r(i+0.5) / EPS0 / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);

            b[index_r(i, j)] 
                = C1 * Er_sum[i][j]
                + C2 * (1.0 / Delta_R / Delta_THETA) * (
                    + sin_j(j+0.5) * r_i(i+1) * Etheta_sum[i+1][j  ]
                    - sin_j(j-0.5) * r_i(i+1) * Etheta_sum[i+1][j-1]
                    - sin_j(j+0.5) * r_i(i  ) * Etheta_sum[i  ][j  ]
                    + sin_j(j-0.5) * r_i(i  ) * Etheta_sum[i  ][j-1]
                )
                + C3 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * H_phir_sum[i][j]
                    - sin_j(j-0.5) * H_phir_sum[i][j-1]
                )
                + C4 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * beta_theta(j+0.5) * H_phitheta_sum[i][j]
                    - sin_j(j-0.5) * beta_theta(j-0.5) * H_phitheta_sum[i][j-1]
                )
                + C5 * (1.0 / Delta_R / Delta_THETA) * (
                    + sin_j(j+0.5) * etheta_sum[i+1][j  ]
                    - sin_j(j-0.5) * etheta_sum[i+1][j-1]
                    - sin_j(j+0.5) * etheta_sum[i  ][j  ]
                    + sin_j(j-0.5) * etheta_sum[i  ][j-1]
                )
                + C6 * (1.0 / Delta_THETA) * (
                    + sin_j(j+0.5) * h_phir_sum[i][j]
                    - sin_j(j-0.5) * h_phir_sum[i][j-1]
                );
        }
    }

    /* θ方向 */
    /*上端 i=0, 下端 i = N_R*/
    // std::cout << "kk" << std::endl;
    for(int j = N_THETA - L; j < N_THETA; j++) {
        b[index_theta(0  , j)] = 0;
        b[index_theta(N_R, j)] = 0;
    }

    /*それ以外*/
    // std::cout << "ll" << std::endl;
    for(int i=1; i < N_R; i++) {
        for(int j = N_THETA - L; j < N_THETA; j++) {
            double C1 = -2.0 * r_i(i) / P_r(i);
            double C2 = 2.0 * C0 * C0 * beta_r(i) / P_r(i);
            double C3 = -beta_r(i) / EPS0 / P_r(i);
            double C4 = 2.0 * beta_r(i) * sigma_r(i) / P_r(i);
            double C5 = -2.0 * beta_r(i) * C0 * C0 / P_r(i);
            double C6 = 2.0 * beta_r(i) / EPS0 / P_r(i);
            double C7 = 2.0 * beta_r(i) / EPS0 / P_r(i);

            b[index_theta(i, j)]
            = C1 * Etheta_sum[i][j]
            + C2 * (1.0 / Delta_R / Delta_R) * (
                + beta_r(i+0.5) * r_i(i+1) * Etheta_sum[i+1][j]
                - (beta_r(i+0.5) + beta_r(i-0.5)) * r_i(i) * Etheta_sum[i][j]
                + beta_r(i-0.5) * r_i(i-1) * Etheta_sum[i-1][j]
            )
            + C3 * (1.0 / Delta_R) * (
                + (2.0 * r_i(i+0.5) - s * beta_theta(j+0.5) * P_r(i+0.5)) * H_phitheta_sum[i][j]
                - (2.0 * r_i(i-0.5) - s * beta_theta(j+0.5) * P_r(i-0.5)) * H_phitheta_sum[i-1][j]
            ) 
            + C4 * etheta_sum[i][j]
            + C5 * (1.0 / Delta_R / Delta_R) * (
                + beta_r(i+0.5) * etheta_sum[i+1][j]
                - (beta_r(i+0.5) + beta_r(i-0.5)) * etheta_sum[i][j]
                + beta_r(i-0.5) * etheta_sum[i-1][j]
            ) 
            + C6 * (1.0 / Delta_R) * (
                + (1.0 - beta_r(i+0.5) * sigma_r(i+0.5)) * h_phir_sum[i][j]
                - (1.0 - beta_r(i-0.5) * sigma_r(i-0.5)) * h_phir_sum[i-1][j]
            )
            + C7 * (1.0 / Delta_R) * (
                + h_phitheta_sum[i][j]
                - h_phitheta_sum[i-1][j]
            );
        }
    }

}


    // /*上端　i=Nr*/
    // for(int j=0; j < N_THETA; j++) {
    //     b[index_theta(N_R, j)] = (-s / 2.0 / C0) * (Etheta_sum[N_R][j] + Etheta_sum[N_R-1][j]);
    // }

    
    // /*右端　j=Ntheta*/
    // for(int i=0; i < N_R; i++) {
    //     b[index_r(i, N_THETA)] = (-s / 2.0 / C0) * (Er_sum[i][N_THETA] + Er_sum[i][N_THETA-1]);
    // }