#include "head.h"
#include "const.h"

#include <iostream>
#include <fstream>
#include <ctime>

int main(void) {
    std::time_t now = std::time(nullptr);

    // std::ofstream ofs_IDeltal("I_Deltal_test.dat");
    // ofs_IDeltal << "#" << std::ctime(&now) << std::endl;
    // for(int i=0; i < N_t; i++) {
    //     ofs_IDeltal << i * Delta_t << " " << I_Deltal(i * Delta_t) << std::endl;
    // }
    // ofs_IDeltal.close();

    // std::ofstream ofs_DeltaV("DeltaV_test");
    // for(int i=0; i < N_R; i++) {
    //     ofs_DeltaV << i << " " << Delta_V(i) << std::endl;
    // }
    // ofs_DeltaV.close();

    std::ofstream ofs_Jr("Jr_test.dat");
    ofs_Jr << "#" << std::ctime(&now) << std::endl;
    double DeltaV = Delta_V(0);
    for(int i=0; i < N_t; i++) {
        ofs_Jr << i * Delta_t << " " << Jr(i * Delta_t, DeltaV) << std::endl;
    }
    ofs_Jr.close();

    double** Laguerre = allocate_memory2d(q_MAX, N_t, 0.0);
    makeLaguerreMat(Laguerre);

    // std::ofstream ofs_phi("phi_test.dat");
    // ofs_phi << "#" << std::ctime(&now) << std::endl;
    // for(int i=0; i < N_t; i++) {
    //     ofs_phi << i * Delta_t << " ";
    //     for(int q=0; q < q_MAX; q++) {
    //         ofs_phi << Laguerre[q][i] << " ";
    //     }
    //     ofs_phi << std::endl;
    // }
    // ofs_phi.close();

    // double DeltaV = Delta_V(50);
    double *Jr_array = new double [N_t];
    for(int i=0; i < N_t; i++) {
        Jr_array[i] = Jr(i * Delta_t, DeltaV);
    }

    double *Jrq_array = new double [q_MAX];
    calcWLPcoef(Jrq_array, Jr_array, Laguerre);

    double *Jr_array_calc = new double [N_t];
    toTimeDomain(Jr_array_calc, Jrq_array, Laguerre);

    std::ofstream ofs_Jrq("Jrq_test.dat");
    ofs_Jrq << "#" << std::ctime(&now) << std::endl;
    for(int i=0; i < q_MAX; i++) {
        ofs_Jrq << i << " " << Jrq_array[i] << std::endl;
    }
    ofs_Jrq.close();

    std::ofstream ofs_Jr_compare("Jr_compare.dat");
    ofs_Jr_compare << "#" << std::ctime(&now) << std::endl;
    for(int i=0; i < N_t; i++) {
        ofs_Jr_compare << i * Delta_t << " " << Jr_array[i] << " " << Jr_array_calc[i] << std::endl;
    }
    ofs_Jr_compare.close();

    /*s 大きくするphiがと圧縮される　_1のときs=1.0e9, 今1.0e10*/

    return 0;
}