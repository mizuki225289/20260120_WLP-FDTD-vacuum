#include <fstream>
#include <string>
#include <ctime>

#include "head.h"
#include "const.h"

void output_Erq(int q, std::time_t now, double** Er_q, std::string file_txt) {
    std::ofstream ofs_Erq("./result_Eq/Er_q" + std::to_string(q) + ".dat");
    ofs_Erq << "# " << std::ctime(&now) << file_txt;
    for(int j=0; j <= N_THETA; j++) {
        for(int i=0; i < N_R; i++) {
            ofs_Erq << i << " " << j << " " << Er_q[i][j] << std::endl;
        }
    }
    ofs_Erq.close();
}

void output_Ethetaq(int q, std::time_t now, double** Etheta_q, std::string file_txt) {
    std::ofstream ofs_Ethetaq("./result_Eq/Etheta_q" + std::to_string(q) + ".dat");
    ofs_Ethetaq << "# " << std::ctime(&now) << file_txt;
    for(int i=0; i <= N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            ofs_Ethetaq << i << " " << j << " " << Etheta_q[i][j] << std::endl;
        }
    }
    ofs_Ethetaq.close();
}

void output_Hphiq(int q, std::time_t now, double** Hphi_q, std::string file_txt) {
    std::ofstream ofs_Hphiq("./result_Eq/Hphi_q" + std::to_string(q) + ".dat");
    ofs_Hphiq << "# " << std::ctime(&now) << file_txt;
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            ofs_Hphiq << i << " " << j << " " << Hphi_q[i][j] << std::endl;
        }
    }
    ofs_Hphiq.close();
}

void output_H_phir_q(int q, std::time_t now, double** Hphir_q, std::string file_txt) {
    std::ofstream ofs_Hphiq("./result_Eq/Hphir_q" + std::to_string(q) + ".dat");
    ofs_Hphiq << "# " << std::ctime(&now) << file_txt;
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            ofs_Hphiq << i << " " << j << " " << Hphir_q[i][j] << std::endl;
        }
    }
    ofs_Hphiq.close();
}

void output_H_phitheta_q(int q, std::time_t now, double** Hphitheta_q, std::string file_txt) {
    std::ofstream ofs_Hphiq("./result_Eq/Hphitheta_q" + std::to_string(q) + ".dat");
    ofs_Hphiq << "# " << std::ctime(&now) << file_txt;
    for(int i=0; i < N_R; i++) {
        for(int j=0; j < N_THETA; j++) {
            ofs_Hphiq << i << " " << j << " " << Hphitheta_q[i][j] << std::endl;
        }
    }
    ofs_Hphiq.close();
}