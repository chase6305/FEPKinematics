#pragma once

#include <fep_kinematics/FEPKinematics.h>
#include <cmath>

namespace fep::detail {

struct JointStepBox {
    Joints lo, hi;

    JointStepBox(const Joints& previous, double step, const Joints& lower, const Joints& upper)
        : lo(lower.cwiseMax((previous.array()-step).matrix())),
          hi(upper.cwiseMin((previous.array()+step).matrix())) {
        // Rounding previous +/- step can put the endpoint one ulp outside.
        for (int j = 0; j < 7; ++j) {
            if (previous[j]-lo[j] > step) lo[j] = std::nextafter(lo[j],previous[j]);
            if (hi[j]-previous[j] > step) hi[j] = std::nextafter(hi[j],previous[j]);
        }
    }

    bool intersectStep(const Joints& neighbor, double step) {
        *this = JointStepBox(neighbor,step,lo,hi);
        return (lo.array() <= hi.array()).all();
    }
};

} // namespace fep::detail
