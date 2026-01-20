#include <vector>
// #include <eigen3/Eigen/Sparse>
#include </eigen-3.4.0/Eigen/Sparse>


#include "wlp_fdtd_plasma.h"

void compose_matrix(std::vector <T> &t){

  t.push_back( T(0, 0, 1.0) );
  t.push_back( T(0, 1, 1.0) );
  t.push_back( T(1, 1, 1.0) );
  t.push_back( T(1, 2, 1.0) );
  t.push_back( T(2, 2, 1.0) );
  t.push_back( T(2, 3, 1.0) );
  t.push_back( T(3, 3, 1.0) );
  t.push_back( T(3, 0, -1.0) );

}
