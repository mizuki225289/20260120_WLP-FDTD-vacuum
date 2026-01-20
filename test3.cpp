#include "head.h"
#include "const.h"
#include <iostream>
#include <fstream>
#include <iomanip>

// constexpr double M {3.0};
// constexpr double R {1.0e-6};
// double sigma_r_max = -(M + 1.0) * C0 * log(R) / 2.0 / L / Delta_R;

// double r_i(int i) {
//     return R_MIN + Delta_R * i;
// }

// double r_i(double i) {
//     return R_MIN + Delta_R * i;
// }

// double sigma(int i) {
//     if(i < N_R - L) {
//         return 0;
//     }
//     double r = i * Delta_R;
//     double tmp = (r - (N_R - L) * Delta_R) / L / Delta_R;
//     return sigma_r_max * pow(tmp, M);
// }

// double sigma(double i) {
//     if(i < N_R - L) {
//         return 0;
//     }
//     double r = i * Delta_R;
//     double tmp = (r - (N_R - L) * Delta_R) / L / Delta_R;
//     return sigma_r_max * pow(tmp, M);
// }

// double sigma_tilde(double i) {
//     if(i < N_R - L) {
//         return 0;
//     }
//     double r = i * Delta_R;
//     double tmp = (r - (N_R - L) * Delta_R) / L / Delta_R;
//     return sigma_r_max * L * Delta_R / (M+1) * pow(tmp, M+1);
// }

// double sigma_tilde(int i) {
//     if(i < N_R - L) {
//         return 0;
//     }
//     double r = i * Delta_R;
//     double tmp = (r - (N_R - L) * Delta_R) / L / Delta_R;
//     return sigma_r_max * L * Delta_R / (M+1) * pow(tmp, M+1);
// }

int main(void) {
    // std::ofstream ofs_test("sigma_tilde.dat");
    // for(double i=0; i < N_R; i++) {
    //     ofs_test << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma(i) << " " << sigma_tilde(i) << std::endl;
    //     ofs_test << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma(i+0.5) << " " << sigma_tilde(i+0.5) << std::endl;
    // }
    // ofs_test.close();

    // double i;
    // std::cout << "i > ";
    // std::cin >> i;
    // std::cout << "s = " << s << std::endl;
    // std::cout << "sigma_r_tilde = " << sigma_r_tilde(i) << std::endl;
    // std::cout << "r = " << r_i(i) << std::endl ;
    // std::cout << P_r(i) << std::endl;
    // std::cout << "riron = " << r_i(i) + 2.0 * sigma_r_tilde(i) / s << std::endl;

    int j;
    std::cout << "j > ";
    std::cin >> j;
    // std::cout << 

    return 0;
}