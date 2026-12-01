#pragma once
#include <Eigen/Householder>
#include <fep_kinematics/FEPKinematics.h>

namespace fep::detail {

using TaskColumns = Eigen::Matrix<double,7,6>;

// Factor J^T with Householder reflectors, then apply them in reverse to e7.
// Keep Eigen's vector reduction order when forming each reflector. This
// matters when dependent task rows leave several possible null directions.
template<int Column>
void applyNullReflectors(TaskColumns& columns, Joints& direction) {
    constexpr int rows = 7-Column;
    double tau, beta;
    columns.col(Column).tail(rows).makeHouseholderInPlace(tau,beta);
    const auto essential = columns.col(Column).tail(rows-1);
    double scratch[6];
    if constexpr (Column < 5) {
        columns.bottomRightCorner<rows,5-Column>().applyHouseholderOnTheLeft(essential,tau,scratch);
        applyNullReflectors<Column+1>(columns,direction);
    }
    direction.tail<rows>().applyHouseholderOnTheLeft(essential,tau,scratch);
}

inline Joints poseNullDirection(const Eigen::Matrix<double,6,7>& jacobian) {
    TaskColumns columns = jacobian.transpose();
    Joints direction = Joints::Unit(6);
    applyNullReflectors<0>(columns,direction);
    return direction;
}

} // namespace fep::detail
