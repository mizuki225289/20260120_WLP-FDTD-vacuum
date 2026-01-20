#define _USE_MATH_DEFINES
#include <math.h>
#include "head.h"
#include "const.h"
#include <iostream>
#include <fstream>
#include <iomanip>

constexpr double M {3.0};
constexpr double R {1.0e-6};

// double sigma_r_max = -(M + 1.0) * sqrt(EPS0 / MU0) * log(R) / 2.0 / L / Delta_R;
// double sigma_theta_max = -(M + 1.0) * sqrt(EPS0 / MU0) * log(R) / 2.0 / L / (R_MIN + R_HEIGHT) / Delta_THETA;
// double sigma_r_max = -(M + 1.0) * C0 * log(R) / 2.0 / L / Delta_R;
// double sigma_theta_max = -(M + 1.0) * C0 * log(R) / 2.0 / L / (R_MIN + R_HEIGHT) / Delta_THETA;

// extern double sigma_r_array[];
// extern double sigma_theta_array[];
// extern double sigma_r_tilde_array[];
// extern double gamma_i[];
// extern double gamma_j[];
// extern double beta_r_array[];
// extern double beta_theta_array[];
// extern double P_r_array[];

double calc_sigma_r(double i) {
    if(i <= N_R - L) {
        return 0;
    } else {
        // return sigma_r_max * pow(((1.0 * i - N_R + L) / L), M);
        return 0;
    }
}

double calc_sigma_theta(double j) {
    if(j <= N_THETA - L) {
        return 0;
    } else {
        // return sigma_theta_max * pow(((1.0 * j - N_THETA + L) / L), M);
        return 0;
    }
}

void make_sigma(double* sigma_r_array, double* sigma_theta_array) {
    for(int i = 0; i < N_R; i++) {
        sigma_r_array[2*i] = calc_sigma_r(double(i));
        sigma_r_array[2*i + 1] = calc_sigma_r(i+0.5);
    }

    for(int j = 0; j < N_THETA; j++) {
        sigma_theta_array[2*j] = calc_sigma_theta(double(j));
        sigma_theta_array[2*j + 1] = calc_sigma_theta(j+0.5);
    }
}

void make_sigma_tilde(double* sigma_r_array, double* sigma_r_tilde_array) {
    double tmp = 0.0;
    for(int i=0; i < 2 * N_R; i++) {
        tmp += sigma_r_array[i] * Delta_R / 2.0;
        sigma_r_tilde_array[i] = tmp;
    }
}

void make_gamma_r(double* sigma_r_array, double* gamma_i) {
    for(int i=0; i < N_R; i++) {
        gamma_i[2*i] = s/2.0 + sigma_r_array[2*i];
        gamma_i[2*i + 1] = s/2.0 + sigma_r_array[2*i + 1];
    }
}

void make_gamma_theta(double* sigma_theta_array, double* gamma_j) {
    for(int j=0; j < N_THETA; j++) {
        gamma_j[2*j] = s/2.0 + sigma_theta_array[2*j];
        gamma_j[2*j + 1] = s/2.0 + sigma_theta_array[2*j + 1];
    }
}

void make_beta_r(double* beta_r_array, double* gamma_i) {
    for(int i=0; i < 2 * N_R; i++) {
        beta_r_array[i] = 1.0 / gamma_i[i];
    }
}

void make_beta_theta(double* beta_theta_array, double* gamma_j) {
    for(int j=0; j < 2 * N_THETA; j++) {
        beta_theta_array[j] = 1.0 / gamma_j[j];
    }
}

void make_P_r(double* P_r_array, double* sigma_r_tilde_array) {
    for(int i=0; i < N_R; i++) {
        P_r_array[2*i] = r_i(i) + 2.0 * sigma_r_tilde_array[2*i] / s;
        P_r_array[2*i + 1] = r_i(i+0.5) + 2.0 * sigma_r_tilde_array[2*i + 1] / s;
    }
}

void parameter_test_r(double* sigma_r, double* sigma_r_tilde, double* gamma_i, double* beta_r, double* Pr) {
    std::ofstream ofs_test("parameter_test_r.dat");
    ofs_test << "# sigma_r sigma_r_tilde gamma_i beta_r Pr" << std::endl;
    for(int i = 0; i < N_R; i++) {
        ofs_test << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma_r[2*i] << " " << sigma_r_tilde[2*i] << " " << gamma_i[2*i] << " " << beta_r[2*i] << " " << Pr[2*i] << std::endl;
        ofs_test << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma_r[2*i+1] << " " << sigma_r_tilde[2*i+1] << " " << gamma_i[2*i+1] << " " << beta_r[2*i+1] << " " << Pr[2*i+1] << std::endl;
    } 
    ofs_test.close();
}

void parameter_test_theta(double* sigma_theta, double* gamma_j, double* beta_theta) {
    std::ofstream ofs_test("parameter_test_theta.dat");
    ofs_test << "# sigma_theta gamma_j beta_theta" << std::endl;
    for(int j = 0; j < N_THETA; j++) {
        ofs_test << R_MAX * theta_j(j) << " " << sigma_theta[2*j] << " " << gamma_j[2*j] << " " << beta_theta[2*j] << std::endl;
        ofs_test << R_MAX * theta_j(j+0.5) << " " << sigma_theta[2*j+1] << " " << gamma_j[2*j+1] << " " << beta_theta[2*j+1] << std::endl;
    }
    ofs_test.close();
}

// int main(void) {
//     // std::cout << log(R) << std::endl;
//     // std::cout << sigma_r_max << std::endl;
//     // std::cout << sigma_theta_max << std::endl;

//     std::cout << "aaa" << std::endl;
//     make_sigma();
//     std::cout << "bbb" << std::endl;
//     make_sigma_tilde();
//     std::cout << "ccc" << std::endl;

//     std::ofstream ofs_sigma("sigma_test.dat");
//     for(int i=0; i < N_R; i++) {
//         ofs_sigma << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma_r(i) << std::endl;
//         ofs_sigma << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma_r(i + 0.5) << std::endl;
//     }
//     ofs_sigma.close();

//     std::cout << "ddd" << std::endl;

//     std::ofstream ofs_sigma_theta("sigma_theta_test.dat");
//     for(int j=0; j < N_THETA; j++) {
//         ofs_sigma_theta << R_MAX * theta_j(j) << " " << sigma_theta(j) << std::endl;
//         ofs_sigma_theta << R_MAX * theta_j(j+0.5) << " " << sigma_theta(j+0.5) << std::endl;
//     }
//     ofs_sigma_theta.close();

//     std::cout << "eee" << std::endl;

//     std::ofstream ofs_sigma_tilde("sigma_tilde.dat");
//     for(int i=0; i < N_R; i++) {
//         ofs_sigma_tilde << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma_r_tilde(i) << std::endl;
//         ofs_sigma_tilde << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma_r_tilde(i + 0.5) << std::endl;
//     }
//     ofs_sigma_tilde.close();

//     std::cout << "fff" << std::endl;

//     return 0;
// }