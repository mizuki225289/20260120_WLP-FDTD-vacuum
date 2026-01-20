#include </eigen-3.4.0/Eigen/Sparse>
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <ctime>

#include "head.h"
#include "const.h"

using Solver = Eigen::SparseLU < spmat, Eigen::COLAMDOrdering <int> >;

int main(void) {
    /*i=0 での境界条件を設定*/
    bool isPEC;
    std::cout << "Mur or PEC at i=0 ? (Mur : 0, PEC : 1) > ";
    std::cin >> isPEC;
    // std::cout << isPEC << std::endl;

    /*電流印加点設定*/
    int input_i, input_j;
    // std::cout << "input_i > ";
    // std::cin >> input_i;
    // std::cout << "input_j > ";
    // std::cin >> input_j;
    input_i = 50;
    input_j = 0;
    int input_index = index_r(input_i, input_j);
    std::cout << "input_index = " << input_index << std::endl;
    double DeltaV = Delta_V(input_i); /*1ブロックの体積*/

    /*現在時刻取得（ファイルに記録する用）*/
    std::time_t now = std::time(nullptr);
    std::cout << std::ctime(&now);

    /*ファイル記録用コメント作成*/
    std::string file_txt = "# ";
    file_txt += "s = " + std::to_string(s) + ", ";
    file_txt += "q_max = " + std::to_string(q_MAX) + ", ";
    file_txt += "isPEC = " + std::to_string(isPEC) + ", ";
    file_txt += "input = ( " + std::to_string(input_i) + ", " + std::to_string(input_j) + " ), ";
    file_txt += "\n";

    /* Tripletの用意 */
    std::vector <T> CoefMatrix;
    CoefMatrix.reserve( 7 * Matsize ); /* 予め、記憶領域を確保しておく */
    composeMatA( CoefMatrix );

    /* 疎行列の用意 */
    spmat A(Matsize, Matsize);
    // A.reserve(7 * Matsize);
    A.setFromTriplets( CoefMatrix.begin(), CoefMatrix.end() );
    changePECboundary(A); /*PML領域の端点をPECに*/
    if(isPEC == true) {
        PECboundary(A);
    }
    A.makeCompressed();

    /* LU分解 */
    std::cout << "LU decomposition" << std::endl;
    Solver sol;
    sol.analyzePattern( A );
    sol.factorize( A );

    /*LU分解成功判定*/
    if(sol.info() == Eigen::Success) {
        std::cout << "Success!!" << std::endl;
    } else {
        std::cout << sol.lastErrorMessage() << std::endl;
        exit(1);
    }

    /*配列確保*/
    double** Er_q   = allocate_memory2d(N_R, N_THETA + 1, 0.0);
    double** Er_sum = allocate_memory2d(N_R, N_THETA + 1, 0.0);
    double** Etheta_q   = allocate_memory2d(N_R + 1, N_THETA, 0.0);
    double** Etheta_sum = allocate_memory2d(N_R + 1, N_THETA, 0.0);
    double** Hphi_q   = allocate_memory2d(N_R, N_THETA, 0.0);
    double** Hphi_sum = allocate_memory2d(N_R, N_THETA, 0.0);

    double*** Er_t     = allocate_memory3d(N_R    , N_THETA + 1, N_t, 0.0);
    double*** Etheta_t = allocate_memory3d(N_R + 1, N_THETA    , N_t, 0.0);
    double*** Hphi_t   = allocate_memory3d(N_R    , N_THETA    , N_t, 0.0);

    double** H_phir_q       = allocate_memory2d(N_R, N_THETA, 0.0);
    double** H_phir_sum     = allocate_memory2d(N_R, N_THETA, 0.0);
    double** H_phitheta_q   = allocate_memory2d(N_R, N_THETA, 0.0);
    double** H_phitheta_sum = allocate_memory2d(N_R, N_THETA, 0.0);

    double** etheta_q   = allocate_memory2d(N_R + 1, N_THETA, 0.0);
    double** etheta_sum = allocate_memory2d(N_R + 1, N_THETA, 0.0);
    double** hphi_q        = allocate_memory2d(N_R, N_THETA, 0.0);
    double** hphi_sum      = allocate_memory2d(N_R, N_THETA, 0.0);
    double** h_phir_q       = allocate_memory2d(N_R, N_THETA, 0.0);
    double** h_phir_sum     = allocate_memory2d(N_R, N_THETA, 0.0);
    double** h_phitheta_q   = allocate_memory2d(N_R, N_THETA, 0.0);
    double** h_phitheta_sum = allocate_memory2d(N_R, N_THETA, 0.0);

    /*テスト用*/
    // double*** H_phir_t     = allocate_memory3d(N_R, N_THETA, N_t, 0.0);
    // double*** H_phitheta_t = allocate_memory3d(N_R, N_THETA, N_t, 0.0);
    // double*** h_phir_t     = allocate_memory3d(N_R, N_THETA, N_t, 0.0);
    // double*** h_phitheta_t = allocate_memory3d(N_R, N_THETA, N_t, 0.0);
    // double*** h_phi_t      = allocate_memory3d(N_R, N_THETA, N_t, 0.0);
    // double*** etheta_t = allocate_memory3d(N_R+1, N_THETA, N_t, 0.0);

    /*右辺ベクトルb, 解のベクトルx*/
    double* beta = new double [Matsize];
    Eigen::VectorXd b(Matsize), x(Matsize);
    for(int i=0; i < Matsize; i++) {
        beta[i] = 0.0;
        b(i) = 0.0;
        x(i) = 0.0;
    }
    std::cout << "Mat ready OK" << std::endl;

    /*Laguerre作成*/
    double** Laguerre = allocate_memory2d(q_MAX, N_t, 0.0);
    makeLaguerreMat(Laguerre);
    output_Laguerre(Laguerre, now, file_txt);
    std::cout << "Laguerre OK" << std::endl;

    /*Jt_array, Jq_array作成*/
    double* Jt_array = new double [N_t];
    for(int i=0; i < N_t; i++) {
        Jt_array[i] = Jr(i * Delta_t, DeltaV);
    }
    double* Jq_array = new double [q_MAX];
    calcWLPcoef(Jq_array, Jt_array, Laguerre);

    /*Jr, PMLparameterの結果を確認する*/
    Jr_test(now, Jq_array, Jt_array, Laguerre);
    parameter_test(now, file_txt);
    
    /*電流印加点での展開係数を入れる配列*/
    double *Erq_input = new double [q_MAX];

    /*PML関係のパラメータテスト*/
    // std::ofstream ofs_pmltest1("PMLparam_test_r.dat");
    // ofs_pmltest1 << "# " << std::ctime(&now) << file_txt;
    // ofs_pmltest1 << "# sigma sigma_tilde P_r beta_r gamma_r" << std::endl;
    // for(int i=0; i <= N_R; i++) {
    //     ofs_pmltest1 << i << " " << sigma_r(i) << " " << sigma_r_tilde(i) << " " << P_r(i) << " " << beta_r(i) << " " << gamma_r(i) << std::endl;
    //     ofs_pmltest1 << i+0.5 << " " << sigma_r(i+0.5) << " " << sigma_r_tilde(i+0.5) << " " << P_r(i+0.5) << " " << beta_r(i+0.5) << " " << gamma_r(i+0.5) << std::endl;
    // }
    // ofs_pmltest1.close();
    // std::ofstream ofs_pmltest2("PMLparam_test_theta.dat");
    // ofs_pmltest2 << "# " << std::ctime(&now) << file_txt;
    // ofs_pmltest2 << "# sigma beta_theta gamma_theta" << std::endl;
    // for(int j=0; j <= N_THETA; j++) {
    //     ofs_pmltest2 << R_MAX * theta_j(j) << " " << sigma_theta(j) << " " << beta_theta(j) << " " << gamma_theta(j) << std::endl;
    //     ofs_pmltest2 << R_MAX * theta_j(j+0.5) << " " << sigma_theta(j+0.5) << " " << beta_theta(j+0.5) << " " << gamma_theta(j+0.5) << std::endl;
    // }
    // ofs_pmltest2.close();

    std::cout << "main" << std::endl;
    /*メインループ*/
    for(int q=0; q < q_MAX; q++) {
        if(q%20 == 0) {
            std::cout << "q = " << q << " / " << q_MAX << std::endl;
            // std::cout << "h_phir_t[95][95][30] = " << h_phir_t[95][95][30] << std::endl;
            // std::cout << "h_phitheta_t[95][95][30] = " << h_phitheta_t[95][95][30] << std::endl;
        }

        /*右辺更新*/
        // std::cout << "aaa" << std::endl;
        update_beta(beta, Hphi_sum, Er_sum, Etheta_sum, H_phir_sum, H_phitheta_sum, etheta_sum, h_phir_sum, h_phitheta_sum, isPEC);
        for(int i=0; i < Matsize; i++) {
            b[i] = beta[i];
        }
        b[input_index] += (-2.0 / EPS0 / s) * Jq_array[q];

        /*右辺ベクトル書き出し*/
        // std::cout << "bbb" << std::endl;
        std::ofstream ofs_bq("./result_bq/b_" + std::to_string(q) + ".dat");
        ofs_bq << "# " << std::ctime(&now) << file_txt;
        for(int i=0; i < Matsize; i++) {
            ofs_bq << i << " " << b[i] << std::endl;
        }
        ofs_bq.close();

        /*方程式解く*/
        // std::cout << "ccc" << std::endl;
        x = sol.solve(b);

        /*x から Er_q, Etheta_q作成*/
        // std::cout << "ddd" << std::endl;
        for(int j=0; j <= N_THETA; j++) {
            for(int i=0; i < N_R; i++) {
                Er_q[i][j] = x[index_r(i, j)];
            }
        }
        for(int i=0; i <= N_R; i++) {
            for(int j=0; j < N_THETA; j++) {
                Etheta_q[i][j] = x[index_theta(i, j)];
            }
        }

        /*e_theta*/
        calc_etheta_q(etheta_q, Etheta_q, Etheta_sum, etheta_sum);

        /*Hphi_q, H_phir_q, H_phitheta_q 計算*/
        // std::cout << "eee" << std::endl;
        calcH_phir(H_phir_q, Etheta_q, H_phir_sum, Etheta_sum, etheta_sum, h_phir_sum);
        calcH_phitheta(H_phitheta_q, Er_q, H_phitheta_sum);
        calcH(Hphi_q, Er_q, Etheta_q, Hphi_sum, H_phir_q, H_phitheta_q);

        /*calc e_theta, h_phir, h_phitheta*/
        // std::cout << "fff" << std::endl;
        calc_hphi_q(hphi_q, Hphi_q, hphi_sum, Hphi_sum);
        calc_h_phir_q(h_phir_q, H_phir_q, H_phir_sum, h_phir_sum);
        calc_h_phitheta_q(h_phitheta_q, hphi_q, h_phir_q);

        /*各点の展開係数をファイルに書き出し*/
        // std::cout << "ggg" << std::endl;
        // output_Erq(q, now, Er_q, file_txt);
        // output_Ethetaq(q, now, Etheta_q, file_txt);
        // output_Hphiq(q, now, Hphi_q, file_txt);
        // output_H_phir_q(q, now, h_phir_q, file_txt);
        // output_H_phitheta_q(q, now, h_phitheta_q, file_txt);

        /*sum 更新*/
        // std::cout << "hhh" << std::endl;
        update_sum_Er(Er_q, Er_sum);
        update_sum_Etheta(Etheta_q, Etheta_sum);
        update_sum_Etheta(etheta_q, etheta_sum);
        update_sum_Hphi(Hphi_q, Hphi_sum);
        update_sum_Hphi(H_phir_q, H_phir_sum);
        update_sum_Hphi(H_phitheta_q, H_phitheta_sum);
        update_sum_Hphi(hphi_q, hphi_sum);
        update_sum_Hphi(h_phir_q, h_phir_sum);
        update_sum_Hphi(h_phitheta_q, h_phitheta_sum);
        // update_sum(Er_q, Er_sum, Etheta_q, Etheta_sum, Hphi_q, Hphi_sum);
        // update_eh_sum(etheta_q, etheta_sum, h_phir_q, h_phir_sum, h_phitheta_q, h_phitheta_sum);

        /*時間波形計算（逐次更新）*/
        // std::cout << "iii" << std::endl;
        toTimeDomain_q(q, Er_t, Etheta_t, Hphi_t, Er_q, Etheta_q, Hphi_q, Laguerre);
        // toTimedomain_eh_q(
        //     q, 
        //     etheta_t, etheta_q, 
        //     H_phir_t, H_phir_q, 
        //     H_phitheta_t, H_phitheta_q, 
        //     h_phir_t, h_phir_q, 
        //     h_phitheta_t, h_phitheta_q, 
        //     h_phi_t, hphi_q, 
        //     Laguerre
        // );

        Erq_input[q] = Er_q[input_i][input_j];

        // if(q%5 == 0) {
        //     // std::cout << "q = " << q << " / " << q_MAX << std::endl;
        //     std::cout << "Hphi_q[95][95] = " << Hphi_q[95][95] << std::endl;
        //     std::cout << "H_phir_q[95][95] = " << H_phir_q[95][95] << std::endl;
        //     std::cout << "H_phitheta_q[95][95] = " << H_phitheta_q[95][95] << std::endl;
        //     std::cout << "hphi_q[95][95] = " << hphi_q[95][95] << std::endl;
        //     std::cout << "h_phir_q[95][95] = " << h_phir_q[95][95] << std::endl;
        //     std::cout << "h_phitheta_q[95][95] = " << h_phitheta_q[95][95] << std::endl;
        //     std::cout << "etheta_q[95][95] = " << etheta_q[95][95] << std::endl;
        // }
    }
    std::cout << "main loop comp." << std::endl;

    // exit(0);

    /*電流印加点の展開係数と時間波形を出力*/
    std::ofstream ofs_input1("result_Eq.dat");
    ofs_input1 << "# " << std::ctime(&now) << file_txt;
    for(int q=0; q < q_MAX; q++) {
        ofs_input1 << q << " " << Erq_input[q] << std::endl;
    }
    ofs_input1.close();

    double* Ert_input = new double [N_t];
    toTimeDomain(Ert_input, Erq_input, Laguerre);
    std::ofstream ofs_input2("result_Et.dat");
    ofs_input2 << "# " << std::ctime(&now) << file_txt;
    for(int t=0; t < N_t; t++) {
        ofs_input2 << t * Delta_t << " " << Ert_input[t] << std::endl;
    }
    ofs_input2.close();
    delete [] Erq_input;
    delete [] Ert_input;

    output_Et(now, Er_t, Etheta_t, Hphi_t, file_txt);
    output_Eij(now, Er_t, Etheta_t, Hphi_t, file_txt);
    // output_etheta(now, etheta_t, file_txt);
    // output_H_phir(now, H_phir_t, file_txt);
    // output_H_phitheta(now, H_phitheta_t, file_txt);
    // output_h_phi(now, h_phi_t, file_txt);
    // output_h_phir(now, h_phir_t, file_txt);
    // output_h_phitheta(now, h_phitheta_t, file_txt);

    // std::cout << "output h_phir_t ..." << std::endl;
    // for(int t=0; t < N_t; t=t+5) {
    //     if((t % 25) == 0) {
    //         std::cout << t << " / " << N_t << std::endl;
    //     }
    //     std::ofstream ofs_Hphi3("./result_forPML/h_phi_r_t" + std::to_string(t) + ".dat");
    //     ofs_Hphi3 << "# " << std::ctime(&now) << file_txt;

    //     for(int i=0; i < N_R; i++) {
    //         for(int j=0; j < N_THETA; j++) {
    //             ofs_Hphi3 << r_i(i+0.5) * theta_j(j + 0.5) << " " << r_i(i+0.5) << " " << h_phir_t[i][j][t] << std::endl;
    //         }
    //         ofs_Hphi3 << std::endl;
    //     }
    //     ofs_Hphi3.close();
    // }

    deallocate_memory2d(Er_q);
    deallocate_memory2d(Er_sum);
    deallocate_memory2d(Etheta_q);
    deallocate_memory2d(Etheta_sum);
    deallocate_memory2d(Hphi_q);
    deallocate_memory2d(Hphi_sum);

    deallocate_memory3d(Er_t);
    deallocate_memory3d(Etheta_t);
    deallocate_memory3d(Hphi_t);

    std::cout << "Complete." << std::endl;

    return 0;
}