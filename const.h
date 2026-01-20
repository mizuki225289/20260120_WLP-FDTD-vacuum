#ifndef __CONST__
#define __CONST__

#define _USE_MATH_DEFINES
#include <math.h>

/*物理定数*/
constexpr double C0 {2.99792458e8};
constexpr double MU0 {4.0 * M_PI * 1.0e-7};
constexpr double EPS0 {1.0 / MU0 / C0 / C0};

/*シミュレーション領域について*/
constexpr double R_MIN {1000.0};
constexpr double R_HEIGHT {1.0};
constexpr double R_MAX {R_MIN + R_HEIGHT};
constexpr double THETA_MAX {1.0 / R_MIN};
constexpr int N_R {100};
constexpr int N_THETA {100};
constexpr double Delta_R {R_HEIGHT / N_R};
constexpr double Delta_THETA {THETA_MAX / N_THETA};
constexpr int Matsize {(N_R + 1) * N_THETA + (N_THETA + 1) * N_R};
constexpr int L {10}; //PMLのレイヤー数

/*シミュレーション実行について*/
constexpr int q_MAX {301};
constexpr double t_MAX {25.0e-9};
constexpr int N_t {500};
constexpr double Delta_t {t_MAX / N_t};
constexpr double s {3.0e10};

#endif