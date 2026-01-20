#include <iostream>
#include <fstream>
#include <string>
#include <ctime>

#include "head.h"
#include "const.h"

void Jr_test(std::time_t now, double* Jq_array, double* Jt_array, double** Laguerre) {
    /*Jq_arrayのテスト1　係数をそのままファイルに書き出す*/
    std::ofstream ofs_Jq_test1("Jq_array_test.dat");
    ofs_Jq_test1 << "# " << std::ctime(&now);
    for(int i=0; i < q_MAX; i++) {
        ofs_Jq_test1 << i << " " << Jq_array[i] << std::endl;
    }
    ofs_Jq_test1.close();

    /*Jq_arrayのテスト2　復元した結果(Jt_calc)と元の式で計算した結果(Jt_array)を比較*/
    double* Jt_calc = new double [N_t];
    toTimeDomain(Jt_calc, Jq_array, Laguerre);
    std::ofstream ofs_Jq_test2("Jr_compare.dat");
    ofs_Jq_test2 << "# " << std::ctime(&now);
    ofs_Jq_test2 << "# time origin calc" << std::endl;
    for(int i=0; i < N_t; i++) {
        ofs_Jq_test2 << i * Delta_t << " " << Jt_array[i] << " " << Jt_calc[i] << std::endl;
    }
    ofs_Jq_test2.close();
    delete [] Jt_calc;
    std::cout << "Jq test OK" << std::endl;
}