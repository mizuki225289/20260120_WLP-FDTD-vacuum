#include "head.h"
#include "const.h"
#include <iostream>
#include <fstream>
#include <iomanip>

double sigma_r_array[2 * N_R];
double sigma_theta_array[2 * N_THETA];
double sigma_r_tilde_array[2 * N_R];
double gamma_i[2 * N_R];
double gamma_j[2 * N_THETA];
double beta_r_array[2 * N_R];
double beta_theta_array[2 * N_THETA];
double P_r_array[2 * N_R];

int main(void) {
    // std::cout << "aaa" << std::endl;
    make_sigma(sigma_r_array, sigma_theta_array);
    make_sigma_tilde(sigma_r_array, sigma_r_tilde_array);
    make_gamma_r(sigma_r_array, gamma_i);
    make_gamma_theta(sigma_theta_array, gamma_j);
    make_beta_r(beta_r_array, gamma_i);
    make_beta_theta(beta_theta_array, gamma_j);
    make_P_r(P_r_array, sigma_r_tilde_array);
    // std::cout << "ccc" << std::endl;

    std::ofstream ofs_sigma("sigma_test.dat");
    for(int i=0; i < N_R; i++) {
        ofs_sigma << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma_r(i) << std::endl;
        ofs_sigma << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma_r(i + 0.5) << std::endl;
    }
    ofs_sigma.close();

    // std::cout << "ddd" << std::endl;

    std::ofstream ofs_sigma_theta("sigma_theta_test.dat");
    for(int j=0; j < N_THETA; j++) {
        ofs_sigma_theta << R_MAX * theta_j(j) << " " << sigma_theta(j) << std::endl;
        ofs_sigma_theta << R_MAX * theta_j(j+0.5) << " " << sigma_theta(j+0.5) << std::endl;
    }
    ofs_sigma_theta.close();

    // std::cout << "eee" << std::endl;

    std::ofstream ofs_sigma_tilde("sigma_tilde.dat");
    for(int i=0; i < N_R; i++) {
        ofs_sigma_tilde << std::fixed << std::setprecision(4) << r_i(i) << " " << sigma_r_tilde(i) << std::endl;
        ofs_sigma_tilde << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << sigma_r_tilde(i + 0.5) << std::endl;
    }
    ofs_sigma_tilde.close();

    // std::cout << "fff" << std::endl;

    std::ofstream ofs_gamma_i("gamma_i.dat");
    for(int i=0; i < N_R; i++) {
        ofs_gamma_i << std::fixed << std::setprecision(4) << r_i(i) << " " << gamma_r(i) << std::endl;
        ofs_gamma_i << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << gamma_r(i + 0.5) << std::endl;
    }
    ofs_gamma_i.close();

    std::ofstream ofs_gamma_j("gamma_j.dat");
    for(int j=0; j < N_THETA; j++) {
        ofs_gamma_j << std::fixed << std::setprecision(4) << R_MAX * theta_j(j) << " " << gamma_theta(j) << std::endl;
        ofs_gamma_j << std::fixed << std::setprecision(4) << R_MAX * theta_j(j+0.5) << " " << gamma_theta(j+0.5) << std::endl;
    }
    ofs_gamma_j.close();

    std::ofstream ofs_beta_i("beta_i.dat");
    for(int i=0; i < N_R; i++) {
        ofs_beta_i << std::fixed << std::setprecision(15) << r_i(i) << " " << beta_r(i) << std::endl;
        ofs_beta_i << std::fixed << std::setprecision(15) << r_i(i+0.5) << " " << beta_r(i + 0.5) << std::endl;
    }
    ofs_beta_i.close();

    if(beta_r(0) != beta_r(99)) {
        std::cout << "OK!" << std::endl;
    }

    std::ofstream ofs_beta_j("beta_j.dat");
    for(int j=0; j < N_THETA; j++) {
        ofs_beta_j << std::fixed << std::setprecision(15) << R_MAX * theta_j(j) << " " << beta_theta(j) << std::endl;
        ofs_beta_j << std::fixed << std::setprecision(15) << R_MAX * theta_j(j+0.5) << " " << beta_theta(j+0.5) << std::endl;
    }
    ofs_beta_j.close();

    if(beta_theta(0) != beta_theta(99)) {
        std::cout << "OK!" << std::endl;
    }

    std::ofstream ofs_Pi("Pi.dat");
    for(int i=0; i < N_R; i++) {
        ofs_Pi << std::fixed << std::setprecision(4) << r_i(i) << " " << P_r(i) << std::endl;
        ofs_Pi << std::fixed << std::setprecision(4) << r_i(i+0.5) << " " << P_r(i + 0.5) << std::endl;
    }
    ofs_Pi.close();

    return 0;
}

    // constexpr int M {5};
    // constexpr int N {3};

    // double** matrix = allocate_memory2d(M, N, 1.0);
    // for(int i = 0; i < M; i++) {
    //     for(int j=0; j < N; j++) {
    //         matrix[i][j] = i + 0.1 * j;
    //         std::cout << matrix[i][j] << " ";
    //     }
    //     std::cout << std::endl;
    // }

    // for(int i=0; i < M*N; i++) {
    //     std::cout << i << " " << matrix[i] << std::endl;
    // }
    // std::cout << std::endl;

    // int array[10];
    // for(int i=0; i < 10; i++) {
    //     array[i] = 2 * i;
    // }

    // for(int i = -5; i < 15; i++) {
    //     std::cout << i << " " << array[i] << std::endl;
    // }

    // bool isPEC = true;
    // std::cout << isPEC << " " << !isPEC << std::endl;

    // double*** cube = allocate_memory3d(3, 4, 5, 0.0);
    // for(int i=0; i < 3; i++) {
    //     for(int j=0; j < 4; j++) {
    //         for(int k=0; k < 5; k++) {
    //             cube[i][j][k] = 100*i + 10*j + k;
    //         }
    //     }
    // }

    // for(int i=0; i < 3; i++) {
    //     for(int j=0; j < 4; j++) {
    //         for(int k=0; k < 5; k++) {
    //             std::cout << i << " " << j << " " << k << " " << cube[i][j][k] << std::endl;
    //         }
    //     }
    // }

    // deallocate_memory3d(cube);

    // for(int i=0; i < N_R; i++) {
    //     std::cout << i << " " << sin_j(i) << " " << sin_j(i+0.5) << std::endl;
    // }

    // for(int q=0; q < q_MAX; q++) {
    //     if((q % 10) == 0) {
    //         std::cout << "q = " << q << " / " << q_MAX << std::endl;
    //     }
    //     std::cout << q << "Hello, World!!" << std::endl;
    // }