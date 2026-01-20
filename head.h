#ifndef __HEAD__
#define __HEAD__

#include </eigen-3.4.0/Eigen/Sparse>
#include <ctime> 

using T = Eigen::Triplet <double>;
using spmat = Eigen::SparseMatrix <double, Eigen::ColMajor>;

void composeMatA(std::vector <T> &t);

/*2dMemory.cpp*/
double** allocate_memory2d(const int M, const int N, const double init_value);
void deallocate_memory2d(double** v);
double*** allocate_memory3d(const int P, const int Q, const int R, double init_value);
void deallocate_memory3d(double*** v);

/*calc_eh.cpp*/
void calc_etheta_q(double** etheta_q, double** Etheta_q, double** Etheta_sum, double** etheta_sum);
void calc_h_phir_q(double** h_phir_q, double** H_phir_q, double** H_phir_sum, double** h_phir_sum);
// void calc_h_phitheta_q(double** h_phitheta_q, double** H_phitheta_q, double** H_phitheta_sum, double** h_phitheta_sum);
void calc_h_phitheta_q(double** h_phitheta_q, double** hphi_q, double** h_phir_q);
void calc_hphi_q(double** hphi_q, double** Hphi_q, double** hphi_sum, double** Hphi_sum);

/*calcH.cpp*/
// void calcH(double** Hphi_q, double** const Er_q, double** const Etheta_q, double** const Hphi_sum);
void calcH(double** Hphi_q, double** const Er_q, double** const Etheta_q, double** const Hphi_sum, double** const H_phir_q, double** const H_phitheta_q);
void calcH_phir(double** H_phir_q, double** const Etheta_q, double** const H_phir_sum, double** const Etheta_sum, double** const etheta_sum, double** const h_phir_sum);
void calcH_phitheta(double** H_phitheta_q, double** const Er_q, double** const H_phitheta_sum);

/*calcWLPcoef.cpp*/
void calcWLPcoef(double* coef, double* array, double** Laguerre);

/*composeMatA.cpp*/
void composeMatA (std::vector <T> &t);

/*index.cpp*/
int index_r(int i, int j);
int index_theta(int i, int j);
void index_around_r(int i, int j, int* Center, int* Left, int* Right, int* UL, int* UR, int* LL, int* LR);
void index_around_theta(int i, int j, int* Center, int* Upper, int* Lower, int* UL, int* UR, int* LL, int* LR);

/*Jr_test.cpp*/
void Jr_test(std::time_t now, double* Jq_array, double* Jt_array, double** Laguerre);

/*Jr.cpp*/
double I_Deltal(double t);
double Delta_V(int input_i);
double Jr(double t, double Delta_V);

/*Laguerre.cpp*/
void makeLaguerreMat(double **Laguerre);
void output_Laguerre(double** Laguerre, std::time_t now, std::string file_txt);

/*makePMLarray.cpp*/
void parameter_test_r(double* sigma_r, double* sigma_r_tilde, double* gamma_i, double* beta_r, double* Pr);
void parameter_test_theta(double* sigma_theta, double* gamma_j, double* beta_theta);

/*output_b.cpp*/
// void output_b(Eigen::VectorXd b, int q, std::time_t now, std::string file_txt);

/*output_Eq.cpp*/
void output_Erq(int q, std::time_t now, double** Er_q, std::string file_txt);
void output_Ethetaq(int q, std::time_t now, double** Etheta_q, std::string file_txt);
void output_Hphiq(int q, std::time_t now, double** Hphi_q, std::string file_txt);
void output_H_phir_q(int q, std::time_t now, double** Hphir_q, std::string file_txt);
void output_H_phitheta_q(int q, std::time_t now, double** Hphitheta_q, std::string file_txt);

/*output_Et.cpp*/
void output_Et(std::time_t now, double*** Er_t, double*** Etheta_t, double*** Hphi_t, std::string file_txt);
void output_Eij(std::time_t now, double*** Er_t, double*** Etheta_t, double*** Hphi_t, std::string file_txt);
void output_etheta(std::time_t now, double*** etheta_t, std::string file_txt);
void output_H_phir(std::time_t now, double*** H_phir_t, std::string file_txt);
void output_H_phitheta(std::time_t now, double*** H_phitheta_t, std::string file_txt);
void output_h_phir(std::time_t now, double*** h_phir_t, std::string file_txt);
void output_h_phitheta(std::time_t now, double*** h_phitheta_t, std::string file_txt);
void output_h_phi(std::time_t now, double*** h_phi_t, std::string file_txt);

/*PECboundary.cpp*/
void PECboundary(spmat &A);
void changePECboundary(spmat &A);

/*PMLparameter.cpp*/
double sigma_r(int i);
double sigma_r(double i);
double sigma_theta(int j);
double sigma_theta(double j);
double sigma_r_tilde(int i);
double sigma_r_tilde(double i);
double gamma_r(int i);
double gamma_r(double i);
double gamma_theta(int j);
double gamma_theta(double j);
double beta_r(int i);
double beta_r(double i);
double beta_theta(int i);
double beta_theta(double i);
double P_r(int i);
double P_r(double i);
void parameter_test(std::time_t now, std::string file_txt);

/*r_theta.cpp*/
double r_i(int i);
double r_i(double i);
double theta_j(int j);
double theta_j(double j);
double sin_j(int j);
double sin_j(double j);

/*toTimeDomain.cpp*/
void toTimeDomain(double* timeDomain, double* WLPcoef, double** Laguerre);
void toTimeDomain_q(
    int q, 
    double*** Er_t, double*** Etheta_t, double*** Hphi_t,
    double** Er_q, double** Etheta_q, double** Hphi_q,
    double** Laguerre);
void toTimedomain_eh_q(
    int q, 
    double*** etheta_t, double** etheta_q,
    double*** H_phir_t, double** H_phir_q,
    double*** H_phitheta_t, double** H_phitheta_q,
    double*** h_phir_t, double** h_phir_q,
    double*** h_phitheta_t, double** h_phitheta_q,
    double*** h_phi_t, double** hphi_q,
    double** Laguerre
);

/*update_beta.cpp*/
// void update_beta(double* b, double** const Hphi_sum, double** const Er_sum, double** const Etheta_sum, bool isPEC);
// Eigen::VectorXd update_beta(double** const Hphi_sum, double** const Er_sum, double** const Etheta_sum, bool isPEC);
void update_beta(
    double* b, 
    double** const Hphi_sum, 
    double** const Er_sum, 
    double** const Etheta_sum, 
    double** const H_phir_sum,
    double** const H_phitheta_sum,
    double** const etheta_sum,
    double** const h_phir_sum,
    double** const h_phitheta_sum,
    bool isPEC);

/*update_sum.cpp*/
void update_sum_Er(double** Er_q, double** Er_sum);
void update_sum_Etheta(double** Etheta_q, double** Etheta_sum);
void update_sum_Hphi(double** Hphi_q, double** Hphi_sum);
// void update_sum(double** Er_q, double** Er_sum, double** Etheta_q, double** Etheta_sum, double** Hphi_q, double** Hphi_sum);
// void update_eh_sum(
//     double** etheta_q, double** etheta_sum, 
//     double** h_phir_q, double** h_phir_sum, 
//     double** h_phitheta_q, double** h_phitheta_sum);

/*xtomat.cpp*/
// void xtomat(Eigen::VectorXd x, double** Er_q, double** Etheta_q);

/*makePMLarray.cpp*/
void make_sigma(double* sigma_r_array, double* sigma_theta_array);
void make_sigma_tilde(double* sigma_r_array, double* sigma_r_tilde_array);
void make_gamma_r(double* sigma_r_array, double* gamma_i);
void make_gamma_theta(double* sigma_theta_array, double* gamma_j);
void make_beta_r(double* beta_r, double* gamma_i);
void make_beta_theta(double* beta_theta, double* gamma_j);
void make_P_r(double* P_r, double* sigma_r_tilde_array);

/*PMLparameter.cpp*/
double sigma_r(int i);
double sigma_r(double i);
double sigma_theta(int j);
double sigma_theta(double j);
double sigma_r_tilde(int i);
double sigma_r_tilde(double i);
double gamma_r(int i);
double gamma_r(double i);
double gamma_theta(int j);
double gamma_theta(double j);
double beta_r(int i);
double beta_r(double i);
double beta_theta(int i);
double beta_theta(double i);
double P_r(int i);
double P_r(double i);

#endif