#include <fstream>
#include <string>
#include <ctime>
#include <iostream>

#include "head.h"
#include "const.h"

void output_Et(std::time_t now, double*** Er_t, double*** Etheta_t, double*** Hphi_t, std::string file_txt) {
    /*Er_t書き出し*/
    // std::cout << "output Er_t ..." << std::endl;
    // for(int t=0; t < N_t; t++) {
    //     if((t % 25) == 0) {
    //         std::cout << t << " / " << N_t << std::endl;
    //     }
    //     std::ofstream ofs_Er("./result_Et/Er_t" + std::to_string(t) + ".dat");
    //     ofs_Er << "# " << std::ctime(&now) << file_txt;
    //     for(int j=0; j <= N_THETA; j++) {
    //         for(int i=0; i< N_R; i++) {
    //             ofs_Er << r_i(i+0.5) * theta_j(j) << " " << r_i(i+0.5) << " " << Er_t[i][j][t] << std::endl;
    //         }
    //         ofs_Er << std::endl;
    //     }
    //     ofs_Er.close();
    // }

    /*Etheta_t書き出し*/
    // std::cout << "output Etheta_t ..." << std::endl;
    // for(int t=0; t < N_t; t++) {
    //     if((t % 25) == 0) {
    //         std::cout << t << " / " << N_t << std::endl;
    //     }
    //     std::ofstream ofs_Etheta("./result_Et/Etheta_t" + std::to_string(t) + ".dat");
    //     ofs_Etheta << "# " << std::ctime(&now) << file_txt;
    //     for(int i=0; i <= N_R; i++) {
    //         for(int j=0; j < N_THETA; j++) {
    //             ofs_Etheta << r_i(i) * theta_j(j + 0.5) << " " << r_i(i) << " " << Etheta_t[i][j][t] << std::endl;
    //         }
    //         ofs_Etheta << std::endl;
    //     }
    //     ofs_Etheta.close();
    // }

    /*Hphi_t書き出し*/
    // std::cout << "output Hphi_t ..." << std::endl;
    // for(int t=0; t < N_t; t++) {
    //     if((t % 25) == 0) {
    //         std::cout << t << " / " << N_t << std::endl;
    //     }
    //     std::ofstream ofs_Hphi("./result_Et/Hphi_t" + std::to_string(t) + ".dat");
    //     ofs_Hphi << "# " << std::ctime(&now) << file_txt;
    //     for(int i=0; i < N_R; i++) {
    //         for(int j=0; j < N_THETA; j++) {
    //             ofs_Hphi << r_i(i+0.5) * theta_j(j + 0.5) << " " << r_i(i+0.5) << " " << Hphi_t[i][j][t] << std::endl;
    //         }
    //         ofs_Hphi << std::endl;
    //     }
    //     ofs_Hphi.close();
    // }

    /*|E|_t 書き出し*/
    std::cout << "output |E|t ..." << std::endl;
    for(int t=0; t < N_t; t++) {
        if((t % 25) == 0) {
            std::cout << t << " / " << N_t << std::endl;
        }
        std::ofstream ofs_Et("./result_Et/E_t" + std::to_string(t) + ".dat");
        ofs_Et << "# " << std::ctime(&now) << file_txt;
        for(int i=0; i < N_R; i++) {
            for(int j=0; j < N_THETA; j++) {
                double tmp = sqrt(
                    (Er_t[i][j][t] + Er_t[i][j+1][t]) * (Er_t[i][j][t] + Er_t[i][j+1][t]) / 4.0
                    + (Etheta_t[i][j][t] + Etheta_t[i+1][j][t]) * (Etheta_t[i][j][t] + Etheta_t[i+1][j][t]) / 4.0
                );
                ofs_Et << r_i(i+0.5) * theta_j(j + 0.5) << " " << r_i(i+0.5) << " " << tmp << std::endl;
            }
            ofs_Et << std::endl;
        }
        ofs_Et.close();
    }
    std::cout << "output_Et comp." << std::endl;

}

void output_Eij(std::time_t now, double*** Er_t, double*** Etheta_t, double*** Hphi_t, std::string file_txt) {
    // std::cout << "output Er_ij ..." << std::endl;
    // for(int j=0; j <= N_THETA; j = j+10) {
    //     for(int i=0; i < N_R; i = i+10) {
    //         std::ofstream ofs_Erij("./result_Eij/Er_i" + std::to_string(i) + "_j" + std::to_string(j) + ".dat");
    //         ofs_Erij << "# " << std::ctime(&now) << file_txt;
    //         for(int t=0; t < N_t; t++) {
    //             ofs_Erij << Delta_t * t << " " << Er_t[i][j][t] << std::endl;
    //         }
    //         ofs_Erij.close();
    //     }
    // }

    // std::cout << "output Etheta_ij ..." << std::endl;
    // for(int i=0; i <= N_R; i = i+10) {
    //     for(int j=0; j < N_THETA; j = j+10) {
    //         std::ofstream ofs_Ethetaij("./result_Eij/Etheta_i" + std::to_string(i) + "_j" + std::to_string(j) + ".dat");
    //         ofs_Ethetaij << "# " << std::ctime(&now) << file_txt;
    //         for(int t=0; t < N_t; t++) {
    //             ofs_Ethetaij << Delta_t * t << " " << Etheta_t[i][j][t] << std::endl;
    //         }
    //         ofs_Ethetaij.close();
    //     }
    // }

    // std::cout << "output Hphi_ij ..." << std::endl;
    // for(int i=0; i < N_R; i = i+10) {
    //     for(int j=0; j < N_THETA; j = j+10) {
    //         std::ofstream ofs_Hphiij("./result_Eij/Hphi_i" + std::to_string(i) + "_j" + std::to_string(j) + ".dat");
    //         ofs_Hphiij << "# " << std::ctime(&now) << file_txt;
    //         for(int t=0; t < N_t; t++) {
    //             ofs_Hphiij << Delta_t * t << " " << Hphi_t[i][j][t] << std::endl;
    //         }
    //         ofs_Hphiij.close();
    //     }
    // }

    std::cout << "output |E|ij ..." << std::endl;
    for(int i=0; i < N_R; i = i+10) {
        for(int j=0; j < N_THETA; j = j+10) {
            std::ofstream ofs_Eij("./result_Eij/E_i" + std::to_string(i) + "_j" + std::to_string(j) + ".dat");
            ofs_Eij << "# " << std::ctime(&now) << file_txt;
            for(int t=0; t < N_t; t++) {
                double tmp = sqrt(
                    (Er_t[i][j][t] + Er_t[i][j+1][t]) * (Er_t[i][j][t] + Er_t[i][j+1][t]) / 4.0
                    + (Etheta_t[i][j][t] + Etheta_t[i+1][j][t]) * (Etheta_t[i][j][t] + Etheta_t[i+1][j][t]) / 4.0
                );
                ofs_Eij << Delta_t * t << " " << tmp << std::endl;
            }
            ofs_Eij.close();
        }
    }
}