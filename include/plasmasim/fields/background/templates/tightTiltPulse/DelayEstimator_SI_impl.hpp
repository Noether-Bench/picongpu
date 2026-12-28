

#pragma once

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace templates
    {
        namespace tightTiltPulse
        {
            namespace detail
            {
                template<unsigned T_spaceDim>
                class DelayEstimator
                {
                public:
                    HOST_DEVICE_INLINE scalar_64 operator()(
                        bool const auto_delay,
                        scalar_64 const user_delay_SI,
                        NdVector<spatialDims> const& halfGlobalSize,
                        scalar_64 const pulse_duration_SI,
                        scalar_64 const focal_pos_SI,
                        scalar_64 const phi,
                        scalar_64 const vel_ratio) const;
                };

                template<>
                HOST_DEVICE_INLINE scalar_64 DelayEstimator<AXES3>::operator()(
                    bool const auto_delay,
                    scalar_64 const user_delay_SI,
                    NdVector<spatialDims> const& halfGlobalSize,
                    scalar_64 const pulse_duration_SI,
                    scalar_64 const focal_pos_SI,
                    scalar_64 const phi,
                    scalar_64 const vel_ratio) const
                {
                    if(auto_delay)
                    {
                        scalar_64 const eta = (PI / 2) - (phi / 2);
                        scalar_64 const y1 = scalar_64(halfGlobalSize[2] * plasmasim::sim.si.getCellExtent().z())
                                            * math::abs(math::cos(eta));
                        scalar_64 const m = 3.;
                        scalar_64 const y2 = m * (pulse_duration_SI * plasmasim::sim.si.getLightVelocity()) / math::cos(eta);
                        scalar_64 const y3 = focal_pos_SI;
                        scalar_64 const initialTimeShift = (y1 + y2 + y3) / (plasmasim::sim.si.getLightVelocity() * vel_ratio);

                        return initialTimeShift;
                    }
                    else
                        return user_delay_SI;
                }

                template<>
                HOST_DEVICE_INLINE scalar_64 DelayEstimator<AXES2>::operator()(
                    bool const auto_delay,
                    scalar_64 const user_delay_SI,
                    NdVector<spatialDims> const& halfGlobalSize,
                    scalar_64 const pulse_duration_SI,
                    scalar_64 const focal_pos_SI,
                    scalar_64 const phi,
                    scalar_64 const vel_ratio) const
                {
                    if(auto_delay)
                    {
                        scalar_64 const eta = (PI / 2) - (phi / 2);
                        scalar_64 const y1 = scalar_64(halfGlobalSize[0] * plasmasim::sim.si.getCellExtent().x())
                                            * math::abs(math::cos(eta));
                        scalar_64 const m = 3.;
                        scalar_64 const y2 = m * (pulse_duration_SI * plasmasim::sim.si.getLightVelocity()) / math::cos(eta);
                        scalar_64 const y3 = focal_pos_SI;
                        scalar_64 const initialTimeShift = (y1 + y2 + y3) / (plasmasim::sim.si.getLightVelocity() * vel_ratio);

                        return initialTimeShift;
                    }
                    else
                        return user_delay_SI;
                }

                template<unsigned T_DimensionCount>
                HOST_DEVICE_INLINE scalar_64 estimateDelay_SI(
                    NdVector<T_DimensionCount> const& halfGlobalSize,
                    scalar_64 const pulse_duration_SI,
                    scalar_64 const focal_pos_SI,
                    scalar_64 const phi,
                    scalar_64 const vel_ratio,
                    bool const auto_delay,
                    scalar_64 const user_delay_SI)
                {
                    return DelayEstimator<T_DimensionCount>()(
                        auto_delay,
                        user_delay_SI,
                        halfGlobalSize,
                        pulse_duration_SI,
                        focal_pos_SI,
                        phi,
                        vel_ratio);
                }

            }
        }
    }
}
