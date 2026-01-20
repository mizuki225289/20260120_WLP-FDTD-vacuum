#include <vector>
#include <fstream>
#include <iostream>
#include "head.h"
#include "const.h"

int count = 0;

void composeMatA (std::vector <T> &t) {
    /* *****通常・r成分***** */
    /*左端（回転中心）　j=0*/
    for(int i=0; i < N_R - L; i++) {
        int idx = index_r(i, 0);
        double R = r_i(i + 0.5) * Delta_THETA / 2.0;
        double C1 = 8.0 / EPS0 / MU0 / s / s;
        
        int Center, Left, Right, UL, UR, LL, LR;
        index_around_r(i, 0, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

        t.push_back( T(idx, Center, 1.0 + C1 / R / r_i(i+0.5) / Delta_THETA) );
        t.push_back( T(idx, Right ,     - C1 / R / r_i(i+0.5) / Delta_THETA) );
        t.push_back( T(idx, UR    ,     + C1 * r_i(i+1) / R / r_i(i+0.5) / Delta_R) );
        t.push_back( T(idx, LR    ,     - C1 * r_i(i  ) / R / r_i(i+0.5) / Delta_R) );
        count++;
    }

    /*通常*/
    for(int j=1; j < N_THETA - L; j++) {
        for(int i=0; i < N_R - L; i++) {
            double p = 4.0 / EPS0 / MU0 / s / s;
            double C2 = p / r_i(i+0.5) / r_i(i+0.5) / sin_j(j);
            int idx = index_r(i, j);
            int Center, Left, Right, UL, UR, LL, LR;
            index_around_r(i, j, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

            t.push_back( T(idx, Center, 1.0 - C2 * (-sin_j(j-0.5) - sin_j(j+0.5)) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Left  , -C2 * sin_j(j-0.5)                   / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Right , -C2 * sin_j(j+0.5)                   / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, UR    ,  C2 * r_i(i+1) * sin_j(j+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -C2 * r_i(i+1) * sin_j(j-0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -C2 * r_i(i  ) * sin_j(j+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  C2 * r_i(i  ) * sin_j(j-0.5) / Delta_R / Delta_THETA) );
            count++;
        }
    }

    /* *****通常・θ成分***** */
    /*下端（Murの吸収境界）　i=0*/
    for(int j=0; j < N_THETA - L; j++) {
        int idx = index_theta(0, j);
        int Center, Upper, Lower, UL, UR, LL, LR;
        index_around_theta(0, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

        t.push_back( T(idx, Center, (s / 4.0 / C0) + (1.0 / Delta_R)) );
        t.push_back( T(idx, Upper , (s / 4.0 / C0) - (1.0 / Delta_R)) );
        count++;
    }

    /*通常*/
    for(int i=1; i < N_R - L; i++) {
        for(int j=0; j < N_THETA - L; j++) {
            int idx = index_theta(i, j);
            int Center, Upper, Lower, UL, UR, LL, LR;
            index_around_theta(i, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

            double p = 4.0 / EPS0 / MU0 / s / s;

            t.push_back( T(idx, Center, 1.0 + 2.0 * p / Delta_R / Delta_R) );
            t.push_back( T(idx, Upper , -p * r_i(i+1) / r_i(i) / Delta_R / Delta_R) );
            t.push_back( T(idx, Lower , -p * r_i(i-1) / r_i(i) / Delta_R / Delta_R) );
            t.push_back( T(idx, UR    ,  p / r_i(i) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -p / r_i(i) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -p / r_i(i) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  p / r_i(i) / Delta_R / Delta_THETA) );
            count++;
        }
    }

    /* *****領域A・r成分***** */
    /*左端 j=0 PML 回転中心の特殊処理*/
    for(int i = N_R - L; i < N_R; i++) {
        int idx = index_r(i, 0);
        double R = r_i(i + 0.5) * Delta_THETA / 2.0;
        double C1 = 4.0 / EPS0 / s / R / MU0;
        
        int Center, Left, Right, UL, UR, LL, LR;
        index_around_r(i, 0, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

        t.push_back( T(idx, Center, 1.0 + C1 * beta_theta(0.5) / r_i(i+0.5) / Delta_THETA) );
        t.push_back( T(idx, Right ,     - C1 * beta_theta(0.5) / r_i(i+0.5) / Delta_THETA) );
        t.push_back( T(idx, UR    ,     + C1 * beta_r(i+0.5) * P_r(i+1) / P_r(i+0.5) / Delta_R) );
        t.push_back( T(idx, LR    ,     - C1 * beta_r(i+0.5) * P_r(i  ) / P_r(i+0.5) / Delta_R) );
        count++;
        // int idx = index_r(i, 0);
        // t.push_back( T(idx, idx, 1.0) );
        // count++;
    }

    /*通常*/
    for(int j=1; j < N_THETA - L; j++) {
        for(int i = N_R - L; i < N_R; i++) {
            int idx = index_r(i, j);
            int Center, Left, Right, UL, UR, LL, LR;
            index_around_r(i, j, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

            double C3 = -C0 * C0 * beta_theta(j) / r_i(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C4 = C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);

            t.push_back( T(idx, Center, 1.0 -C3 * (sin_j(j-0.5) * beta_theta(j-0.5) + sin_j(j+0.5) * beta_theta(j+0.5)) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Left  , C3 * sin_j(j-0.5) * beta_theta(j-0.5) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Right , C3 * sin_j(j+0.5) * beta_theta(j+0.5) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, UR    ,  C4 * sin_j(j+0.5) * P_r(i+1) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -C4 * sin_j(j-0.5) * P_r(i+1) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -C4 * sin_j(j+0.5) * P_r(i)   / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  C4 * sin_j(j-0.5) * P_r(i)   / Delta_R / Delta_THETA) );
            count++;
        }
    }

    /* *****領域A・θ成分***** */
    /*上端 i=N_R PEC*/
    for(int j=0; j < N_THETA - L; j++) {
        int idx = index_theta(N_R, j);
        t.push_back( T(idx, idx, 1.0) );
        count++;
    }

    /*通常*/
    for(int i = N_R - L; i < N_R; i++) {
        for(int j=0; j < N_THETA - L; j++) {
            int idx = index_theta(i, j);
            int Center, Upper, Lower, UL, UR, LL, LR;
            index_around_theta(i, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

            double C3 = C0 * C0 * beta_r(i) * beta_theta(j+0.5) / P_r(i);
            double C4 = -C0 * C0 * beta_r(i) / P_r(i);

            t.push_back( T(idx, Center, 1.0 - C4 * (beta_r(i-0.5) + beta_r(i+0.5)) * P_r(i) / Delta_R / Delta_R) );
            t.push_back( T(idx, Upper , C4 * beta_r(i+0.5) * P_r(i+1) / Delta_R / Delta_R) );
            t.push_back( T(idx, Lower , C4 * beta_r(i-0.5) * P_r(i-1) / Delta_R / Delta_R) );
            t.push_back( T(idx, UR    ,  C3 * P_r(i+0.5) / r_i(i+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -C3 * P_r(i-0.5) / r_i(i-0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -C3 * P_r(i+0.5) / r_i(i+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  C3 * P_r(i-0.5) / r_i(i-0.5) / Delta_R / Delta_THETA) );
            count++;
        }
    }

    /* *****領域B・r成分***** */
    /*右端 j=N_theta PEC*/
    for(int i=0; i < N_R; i++) {
        int idx = index_r(i, N_THETA);
        t.push_back( T(idx, idx, 1.0) );
        count++;
    }

    /*通常*/
    for(int j = N_THETA - L; j < N_THETA; j++) {
        for(int i=0; i < N_R; i++) {
            int idx = index_r(i, j);
            int Center, Left, Right, UL, UR, LL, LR;
            index_around_r(i, j, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

            double C3 = -C0 * C0 * beta_theta(j) / r_i(i+0.5) / r_i(i+0.5) / sin_j(j);
            double C4 = C0 * C0 * beta_r(i+0.5) * beta_theta(j) / P_r(i+0.5) / r_i(i+0.5) / sin_j(j);

            t.push_back( T(idx, Center, 1.0 - C3 * (sin_j(j-0.5) * beta_theta(j-0.5) + sin_j(j+0.5) * beta_theta(j+0.5)) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Left  , C3 * sin_j(j-0.5) * beta_theta(j-0.5) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, Right , C3 * sin_j(j+0.5) * beta_theta(j+0.5) / Delta_THETA / Delta_THETA) );
            t.push_back( T(idx, UR    ,  C4 * sin_j(j+0.5) * P_r(i+1) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -C4 * sin_j(j-0.5) * P_r(i+1) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -C4 * sin_j(j+0.5) * P_r(i)   / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  C4 * sin_j(j-0.5) * P_r(i)   / Delta_R / Delta_THETA) );
            count++;
        }
    }

    /* *****領域B・θ成分***** */
    /*下端 i=0*/
    for(int j = N_THETA - L; j < N_THETA; j++) {
        int idx = index_theta(0, j);
        t.push_back( T(idx, idx, 1.0) );
        count++;
    }

    /*上端 i=N_R*/
    for(int j = N_THETA - L; j < N_THETA; j++) {
        int idx = index_theta(N_R, j);
        t.push_back( T(idx, idx, 1.0) );
        count++;
    }

    /*通常*/
    for(int i=1; i < N_R; i++) {
        for(int j = N_THETA - L; j < N_THETA; j++) {
            int idx = index_theta(i, j);
            int Center, Upper, Lower, UL, UR, LL, LR;
            index_around_theta(i, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

            double C3 = C0 * C0 * beta_r(i) * beta_theta(j+0.5) / P_r(i);
            double C4 = -C0 * C0 * beta_r(i) / P_r(i);

            t.push_back( T(idx, Center, 1.0 - C4 * (beta_r(i-0.5) + beta_r(i+0.5)) * P_r(i) / Delta_R / Delta_R) );
            t.push_back( T(idx, Upper , C4 * beta_r(i+0.5) * P_r(i+1) / Delta_R / Delta_R) );
            t.push_back( T(idx, Lower , C4 * beta_r(i-0.5) * P_r(i-1) / Delta_R / Delta_R) );
            t.push_back( T(idx, UR    ,  C3 * P_r(i+0.5) / r_i(i+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LR    , -C3 * P_r(i-0.5) / r_i(i-0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, UL    , -C3 * P_r(i+0.5) / r_i(i+0.5) / Delta_R / Delta_THETA) );
            t.push_back( T(idx, LL    ,  C3 * P_r(i-0.5) / r_i(i-0.5) / Delta_R / Delta_THETA) );
            count++;
        }
    }

    std::cout << "count = " << count << ", Matsize = " << Matsize << std::endl;
}

    // /*左端　j=0*/
    // for(int i=0; i < N_R; i++) {
    //     int idx = index_r(i, 0);
    //     double R = r_i(i + 0.5) * Delta_THETA / 2.0;
    //     double C1 = 8.0 / EPS0 / MU0 / s / s;
        
    //     int Center, Left, Right, UL, UR, LL, LR;
    //     index_around_r(i, 0, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

    //     t.push_back( T(idx, Center, 1.0 + C1 / R / r_i(i+0.5) / Delta_THETA) );
    //     t.push_back( T(idx, Right ,     - C1 / R / r_i(i+0.5) / Delta_THETA) );
    //     t.push_back( T(idx, UR    ,     + C1 * r_i(i+1) / R / r_i(i+0.5) / Delta_R) );
    //     t.push_back( T(idx, LR    ,     - C1 * r_i(i  ) / R / r_i(i+0.5) / Delta_R) );
    // }

    // /*右端　j=N_theta*/
    // for(int i=0; i < N_R; i++) {
    //     int idx = index_r(i, N_THETA);
    //     int Center, Left, Right, UL, UR, LL, LR;

    //     index_around_r(i, N_THETA, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

    //     t.push_back( T(idx, Center, (s / 4.0 / C0) + (1.0 / r_i(i+0.5) / Delta_THETA)) );
    //     t.push_back( T(idx, Left  , (s / 4.0 / C0) - (1.0 / r_i(i+0.5) / Delta_THETA)) );
    // }

    // /*下端　i=0*/
    // for(int j=0; j < N_THETA; j++) {
    //     int idx = index_theta(0, j);
    //     int Center, Upper, Lower, UL, UR, LL, LR;
    //     index_around_theta(0, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

    //     t.push_back( T(idx, Center, (s / 4.0 / C0) + (1.0 / Delta_R)) );
    //     t.push_back( T(idx, Upper , (s / 4.0 / C0) - (1.0 / Delta_R)) );
    // }

    // /*上端　i=N_R*/
    // for(int j=0; j < N_THETA; j++) {
    //     int idx = index_theta(N_R, j);
    //     int Center, Upper, Lower, UL, UR, LL, LR;
    //     index_around_theta(N_R, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

    //     t.push_back( T(idx, Center, (s / 4.0 / C0) + (1.0 / Delta_R)) );
    //     t.push_back( T(idx, Lower , (s / 4.0 / C0) - (1.0 / Delta_R)) );
    // }

    // /*通常　中心r*/
    // for(int j=1; j < N_THETA; j++) {
    //     for(int i=0; i < N_R; i++) {
    //         double C2 = p / r_i(i+0.5) / r_i(i+0.5) / sin_j(j);
    //         int idx = index_r(i, j);
    //         int Center, Left, Right, UL, UR, LL, LR;
    //         index_around_r(i, j, &Center, &Left, &Right, &UL, &UR, &LL, &LR);

    //         t.push_back( T(idx, Center, 1.0 - C2 * (-sin_j(j-0.5) - sin_j(j+0.5)) / Delta_THETA / Delta_THETA) );
    //         t.push_back( T(idx, Left  , -C2 * sin_j(j-0.5)                   / Delta_THETA / Delta_THETA) );
    //         t.push_back( T(idx, Right , -C2 * sin_j(j+0.5)                   / Delta_THETA / Delta_THETA) );
    //         t.push_back( T(idx, UR    ,  C2 * r_i(i+1) * sin_j(j+0.5) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, UL    , -C2 * r_i(i+1) * sin_j(j-0.5) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, LR    , -C2 * r_i(i  ) * sin_j(j+0.5) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, LL    ,  C2 * r_i(i  ) * sin_j(j-0.5) / Delta_R / Delta_THETA) );
    //     }
    // }

    // /*通常　中心theta*/
    // for(int i=1; i < N_R; i++) {
    //     for(int j=0; j < N_THETA; j++) {
    //         int idx = index_theta(i, j);
    //         int Center, Upper, Lower, UL, UR, LL, LR;
    //         index_around_theta(i, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);

    //         t.push_back( T(idx, Center, 1.0 + 2.0 * p / Delta_R / Delta_R) );
    //         t.push_back( T(idx, Upper , -p * r_i(i+1) / r_i(i) / Delta_R / Delta_R) );
    //         t.push_back( T(idx, Lower , -p * r_i(i-1) / r_i(i) / Delta_R / Delta_R) );
    //         t.push_back( T(idx, UR    ,  p / r_i(i) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, LR    , -p / r_i(i) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, UL    , -p / r_i(i) / Delta_R / Delta_THETA) );
    //         t.push_back( T(idx, LL    ,  p / r_i(i) / Delta_R / Delta_THETA) );
    //     }
    // }