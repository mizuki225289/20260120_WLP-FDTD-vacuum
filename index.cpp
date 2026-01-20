#include <iostream>
#include "const.h"

/* **************
dir : direction
r方向のとき0，θ方向のとき1
***************** */

int index_r(int i, int j) { 
    if((i < 0) || (N_R <= i) || (j < 0) || (N_THETA < j)) {
        return -1;
    }
    return j * N_R + i;
}

int index_theta(int i, int j) {
    if((i < 0) || (N_R < i) || (j < 0) || (N_THETA <= j)) {
        return -1;
    }
    return N_R * (N_THETA + 1) + N_THETA * i + j;
}

void index_around_r(int i, int j, int* Center, int* Left, int* Right, int* UL, int* UR, int* LL, int* LR) {
    *Center = index_r(i, j  );
    *Left   = index_r(i, j-1);
    *Right  = index_r(i, j+1);
    *UL = index_theta(i+1, j-1);
    *UR = index_theta(i+1, j  );
    *LL = index_theta(i  , j-1);
    *LR = index_theta(i  , j  );    
}

void index_around_theta(int i, int j, int* Center, int* Upper, int* Lower, int* UL, int* UR, int* LL, int* LR) {
    *Center = index_theta(i  , j);
    *Upper  = index_theta(i+1, j);
    *Lower  = index_theta(i-1, j);
    *UL = index_r(i  , j  );
    *UR = index_r(i  , j+1);
    *LL = index_r(i-1, j  );
    *LR = index_r(i-1, j+1);
}

// int main(void) {
//     // int i, j;
//     // std::cout << "i > ";
//     // std::cin >> i;
//     // std::cout << "j > ";
//     // std::cin >> j;

//     // std::cout << index_r(i, j) << " " << index_theta(i, j) << std::endl;

//     // int Center, Left, Right, UL, UR, LL, LR;
//     // index_around_r(i, j, &Center, &Left, &Right, &UL, &UR, &LL, &LR);
//     // std::cout << Center << " " << Left << " " << Right << std::endl;
//     // std::cout << UL << " " << UR << " " << LL << " " << LR << std::endl;

//     // int Center, Upper, Lower, UL, UR, LL, LR;
//     // index_around_theta(i, j, &Center, &Upper, &Lower, &UL, &UR, &LL, &LR);
//     // std::cout << Center << " " << Upper << " " << Lower << std::endl;
//     // std::cout << UL << " " << UR << " " << LL << " " << LR << std::endl;

//     for(int j=0; j <= N_THETA; j++) {
//         for(int i=0; i < N_R; i++) {
//             std::cout << index_r(i, j) << " ";
//         }
//         std::cout << std::endl;
//     }

//     for(int i=0; i <= N_R; i++) {
//         for(int j=0; j < N_THETA; j++) {
//             std::cout << index_theta(i, j) << " ";
//         }
//         std::cout << std::endl;
//     }

//     return 0;
// }