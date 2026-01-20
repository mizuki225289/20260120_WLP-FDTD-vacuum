#include <cmath>
#include "const.h"

double r_i(int i) {
    return R_MIN + Delta_R * i;
}

double r_i(double i) {
    return R_MIN + Delta_R * i;
}

double theta_j(int j) {
    return Delta_THETA * j;
}

double theta_j(double j) {
    return Delta_THETA * j;
}

double sin_j(int j) {
    return sin(theta_j(j));
}

double sin_j(double j) {
    return sin(theta_j(j));
}