#include <cmath>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include "const.h"

void makeLaguerreMat(double **Laguerre) {
    double Lbb[N_t] {}; /*L_(p-2)*/
    double Lb[N_t] {}; /*L_(p-1)*/
    double L[N_t] {}; /*L_p*/

    /*初期の例外処理*/
    for(int i=0; i < N_t; i++) {
        Lbb[i] = 1.0;
        Lb[i] = 1.0 - s * Delta_t * i;

        Laguerre[0][i] = exp(-s * i * Delta_t / 2.0) * Lbb[i];
        Laguerre[1][i] = exp(-s * i * Delta_t / 2.0) * Lb[i];
    }

    for(int p=2; p < q_MAX; p++) {
        for(int i=0; i < N_t; i++) {
            L[i] = ((2.0 * p - 1.0 - s * i * Delta_t) * Lb[i] - (p - 1.0) * Lbb[i]) / p;
            Laguerre[p][i] = exp(-s * i * Delta_t / 2.0) * L[i];
            Lbb[i] = Lb[i];
            Lb[i] = L[i];
        }
    }
}

void output_Laguerre(double** Laguerre, std::time_t now, std::string file_txt) {
    std::ofstream ofs_Laguerre("result_Laguerre.dat");
    ofs_Laguerre << "# " << std::ctime(&now) << file_txt;
    for(int t=0; t < N_t; t++) {
        ofs_Laguerre << t * Delta_t << " ";
        for(int p=0; p < q_MAX; p++) {
            ofs_Laguerre << Laguerre[p][t] << " ";
        }
        ofs_Laguerre << std::endl;
    }
    ofs_Laguerre.close();
}