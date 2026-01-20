#define _USE_MATH_DEFINES
#include <math.h>
#include <fstream>
#include "head.h"
#include "const.h"

constexpr double M {3.0};
constexpr double R {1.0e-6};

double sigma_r_max = -(M + 1.0) * C0 * log(R) / 2.0 / L / Delta_R;
double sigma_theta_max = -(M + 1.0) * C0 * log(R) / 2.0 / L / (R_MIN + R_HEIGHT) / Delta_THETA;

double sigma_r(int i) {
    double r = r_i(i);
    if(R_MIN + (N_R - L) * Delta_R < r) {
        double tmp = pow(((r - R_MIN) - (N_R - L) * Delta_R) / L / Delta_R, M);
        return sigma_r_max * tmp;
    } else {
        return 0;
    }
}

double sigma_r(double i) {
    double r = r_i(i);
    if(R_MIN + (N_R - L) * Delta_R < r) {
        double tmp = pow(((r - R_MIN) - (N_R - L) * Delta_R) / L / Delta_R, M);
        return sigma_r_max * tmp;
    } else {
        return 0;
    }
}

double sigma_r_tilde(int i) {
    double r = r_i(i);
    if(R_MIN + (N_R - L) * Delta_R < r) {
        double tmp = pow(((r - R_MIN) - (N_R - L) * Delta_R) / L / Delta_R, M + 1.0);
        return sigma_r_max * (L * Delta_R / (M+1.0)) * tmp;
    } else {
        return 0;
    }
}

double sigma_r_tilde(double i) {
    double r = r_i(i);
    if(R_MIN + (N_R - L) * Delta_R < r) {
        double tmp = pow(((r - R_MIN) - (N_R - L) * Delta_R) / L / Delta_R, M + 1.0);
        return sigma_r_max * (L * Delta_R / (M+1.0)) * tmp;
    } else {
        return 0;
    }
}

double beta_r(int i) {
    return 1.0 / (sigma_r(i) + s / 2.0);
}

double beta_r(double i) {
    return 1.0 / (sigma_r(i) + s / 2.0);
}

double gamma_r(int i) {
    return sigma_r(i) + s / 2.0;
}

double gamma_r(double i) {
    return sigma_r(i) + s / 2.0;
}

double P_r(int i) {
    double r = r_i(i);
    return r + 2.0 * sigma_r_tilde(i) / s;
}

double P_r(double i) {
    double r = r_i(i);
    return r + 2.0 * sigma_r_tilde(i) / s;
}

double sigma_theta(int j) {
    if(j <= N_THETA - L) {
        return 0;
    } else {
        double tmp = (1.0 * j - N_THETA + L) / L;
        return sigma_theta_max * pow(tmp, M); 
    }
}

double sigma_theta(double j) {
    if(j <= N_THETA - L) {
        return 0;
    } else {
        double tmp = (1.0 * j - N_THETA + L) / L;
        return sigma_theta_max * pow(tmp, M); 
    }
}

double beta_theta(int j) {
    return 1.0 / (sigma_theta(j) + s / 2.0);
}

double beta_theta(double j) {
    return 1.0 / (sigma_theta(j) + s / 2.0);
}

double gamma_theta(int j) {
    return (sigma_theta(j) + s / 2.0);
}

double gamma_theta(double j) {
    return (sigma_theta(j) + s / 2.0);
}

void parameter_test(std::time_t now, std::string file_txt) {
    /*PML関係のパラメータテスト*/
    std::ofstream ofs_pmltest1("PMLparam_test_r.dat");
    ofs_pmltest1 << "# " << std::ctime(&now) << file_txt;
    ofs_pmltest1 << "# sigma sigma_tilde P_r beta_r gamma_r" << std::endl;
    for(int i=0; i <= N_R; i++) {
        ofs_pmltest1 << i << " " << sigma_r(i) << " " << sigma_r_tilde(i) << " " << P_r(i) << " " << beta_r(i) << " " << gamma_r(i) << std::endl;
        ofs_pmltest1 << i+0.5 << " " << sigma_r(i+0.5) << " " << sigma_r_tilde(i+0.5) << " " << P_r(i+0.5) << " " << beta_r(i+0.5) << " " << gamma_r(i+0.5) << std::endl;
    }
    ofs_pmltest1.close();
    std::ofstream ofs_pmltest2("PMLparam_test_theta.dat");
    ofs_pmltest2 << "# " << std::ctime(&now) << file_txt;
    ofs_pmltest2 << "# sigma beta_theta gamma_theta" << std::endl;
    for(int j=0; j <= N_THETA; j++) {
        ofs_pmltest2 << R_MAX * theta_j(j) << " " << sigma_theta(j) << " " << beta_theta(j) << " " << gamma_theta(j) << std::endl;
        ofs_pmltest2 << R_MAX * theta_j(j+0.5) << " " << sigma_theta(j+0.5) << " " << beta_theta(j+0.5) << " " << gamma_theta(j+0.5) << std::endl;
    }
    ofs_pmltest2.close();
}
