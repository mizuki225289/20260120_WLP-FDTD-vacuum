#include "const.h"
#define _USE_MATH_DEFINES
#include <cmath>

constexpr double sigma {5.0e-10};
constexpr double tau0 {8.0 * sigma};

double I_Deltal(double t) {
    return (t - tau0) * exp(-(t - tau0) * (t - tau0) / (2.0 * sigma * sigma)) / sigma;
}

double Delta_V(int input_i) {
    return M_PI * ((R_MIN + (input_i + 0.5) * Delta_R) * Delta_THETA / 2.0) * ((R_MIN + (input_i + 0.5) * Delta_R) * Delta_THETA / 2.0) * Delta_R;
}

double Jr(double t, double Delta_V) {
    return I_Deltal(t) / Delta_V;
}