

#pragma once

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace templates
    {
        namespace twts
        {
            namespace detail
            {
                struct PulseDelayInputs
                {
                    bool auto_delay;
                    scalar_64 user_delay_SI;
                    scalar_64 pulse_duration_SI;
                    scalar_64 focal_pos_SI;
                    scalar_X phi;
                    scalar_X vel_ratio;
                };

                template<unsigned T_spaceDim>
                class DelayEstimator
                {
                public:
                    HOST_DEVICE_INLINE scalar_64 operator()(
                        PulseDelayInputs const& pulse,
                        NdVector<spatialDims> const& halfGlobalSize) const;
                };

                template<>
                HOST_DEVICE_INLINE scalar_64 DelayEstimator<AXES3>::operator()(
                    PulseDelayInputs const& pulse,
                    NdVector<spatialDims> const& halfGlobalSize) const
                {
                    if(pulse.auto_delay)
                    {
                        scalar_64 const eta = (PI / 2) - (pulse.phi / 2);
                        scalar_64 const y1 = scalar_64(halfGlobalSize[2] * plasmasim::sim.si.getCellExtent().z())
                                            * math::abs(math::cos(eta));
                        scalar_64 const m = 3.;
                        scalar_64 const y2 = m * (pulse.pulse_duration_SI * plasmasim::sim.si.getLightVelocity()) / math::cos(eta);
                        scalar_64 const y3 = pulse.focal_pos_SI;
                        scalar_64 const initialTimeShift = (y1 + y2 + y3) / (plasmasim::sim.si.getLightVelocity() * pulse.vel_ratio);

                        return initialTimeShift;
                    }
                    else
                        return pulse.user_delay_SI;
                }

                template<>
                HOST_DEVICE_INLINE scalar_64 DelayEstimator<AXES2>::operator()(
                    PulseDelayInputs const& pulse,
                    NdVector<spatialDims> const& halfGlobalSize) const
                {
                    if(pulse.auto_delay)
                    {
                        scalar_64 const eta = (PI / 2) - (pulse.phi / 2);
                        scalar_64 const y1 = scalar_64(halfGlobalSize[0] * plasmasim::sim.si.getCellExtent().x())
                                            * math::abs(math::cos(eta));
                        scalar_64 const m = 3.;
                        scalar_64 const y2 = m * (pulse.pulse_duration_SI * plasmasim::sim.si.getLightVelocity()) / math::cos(eta);
                        scalar_64 const y3 = pulse.focal_pos_SI;
                        scalar_64 const initialTimeShift = (y1 + y2 + y3) / (plasmasim::sim.si.getLightVelocity() * pulse.vel_ratio);

                        return initialTimeShift;
                    }
                    else
                        return pulse.user_delay_SI;
                }

                template<unsigned T_DimensionCount>
                HOST_DEVICE_INLINE scalar_64 estimateDelay_SI(
                    PulseDelayInputs const& pulse,
                    NdVector<T_DimensionCount> const& halfGlobalSize)
                {
                    return DelayEstimator<T_DimensionCount>()(pulse, halfGlobalSize);
                }

            }
        }
    }
}
