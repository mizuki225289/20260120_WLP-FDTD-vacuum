#include "const.h"
#include "head.h"
#include <iostream>

void PECboundary(spmat &A) { /*通常領域の下端をPECに*/
    /*下端　i=0*/
    int Center, Upper, Lower, UL, UR, LL, LR;
    for(int j=0; j < N_THETA - L; j++) {
        index_around_theta(0, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);
        A.coeffRef(Center, Center) = 1.0;
        A.coeffRef(UL, Center) = 0;
        A.coeffRef(UR, Center) = 0;
        A.coeffRef(Upper, Center) = 0;
        A.coeffRef(Center, UL) = 0;
        A.coeffRef(Center, UR) = 0;
        A.coeffRef(Center, Upper) = 0;
    }
}

void changePECboundary(spmat &A) {
    /*左端 j=0*/
    // for(int i = N_R - L; i < N_R; i++) {
    //     int Center, Left, Right, UL, UR, LL, LR;
    //     index_around_r(i, 0, &Center, &Left, &Right, &UL, &UR, &LL, &LR);
    //     A.coeffRef(Center, Center) = 1.0;
    //     A.coeffRef(Center, Right) = 0;
    //     A.coeffRef(Right, Center) = 0;
    //     A.coeffRef(Center, UR) = 0;
    //     A.coeffRef(UR, Center) = 0;
    //     A.coeffRef(Center, LR) = 0;
    //     A.coeffRef(LR, Center) = 0;
    // }

    /*上端 i=N_R*/
    for(int j=0; j < N_THETA; j++) {
        int Center, Upper, Lower, UL, UR, LL, LR;
        index_around_theta(N_R, 0, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);
        A.coeffRef(Center, Center) = 1.0;
        A.coeffRef(Center, Lower) = 0;
        A.coeffRef(Lower, Center) = 0;
        A.coeffRef(Center, LL) = 0;
        A.coeffRef(LL, Center) = 0;
        A.coeffRef(Center, LR) = 0;
        A.coeffRef(LR, Center) = 0;
    }

    /*右端 j=N_theta*/
    for(int i=0; i < N_R; i++) {
        int Center, Left, Right, UL, UR, LL, LR;
        index_around_r(i, N_THETA, &Center, &Left, &Right, &UL, &UR, &LL, &LR);
        A.coeffRef(Center, Center) = 1.0;
        A.coeffRef(Center, Left) = 0;
        A.coeffRef(Left, Center) = 0;
        A.coeffRef(Center, UL) = 0;
        A.coeffRef(UL, Center) = 0;
        A.coeffRef(Center, LL) = 0;
        A.coeffRef(LL, Center) = 0;
    }

    /*下端 i=0*/
    int Center, Upper, Lower, UL, UR, LL, LR;
    for(int j = N_THETA - L; j < N_THETA; j++) {
        index_around_theta(0, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);
        A.coeffRef(Center, Center) = 1.0;
        A.coeffRef(UL, Center) = 0;
        A.coeffRef(UR, Center) = 0;
        A.coeffRef(Upper, Center) = 0;
        A.coeffRef(Center, UL) = 0;
        A.coeffRef(Center, UR) = 0;
        A.coeffRef(Center, Upper) = 0;
    }
}