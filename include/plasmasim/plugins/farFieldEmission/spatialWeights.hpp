
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/algorithms/math/Constants.hpp>

#include <cmath>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {


            namespace emissionTaperTriangle
            {
                struct SpatialWindowFunction
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const coordinate_x, scalar_X const L_x) const
                    {
                        scalar_X x = coordinate_x - scalar_X(0.5) * L_x;
                        return scalar_X(math::abs(x) <= scalar_X(0.5) * L_x)
                               * (scalar_X(1.0) - scalar_X(2.0) / L_x * math::abs(x));
                    }
                };
            }

            namespace emissionTaperHamming
            {
                struct SpatialWindowFunction
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const coordinate_x, scalar_X const L_x) const
                    {
                        scalar_X const x = coordinate_x - L_x * scalar_X(0.5);
                        scalar_X const a = 0.08;
                        scalar_X const cosineComponent = math::cos(acclib::math::Pi<scalar_X>::value * x / L_x);
                        return scalar_X(math::abs(x) <= scalar_X(0.5) * L_x)
                               * (a + (scalar_X(1.0) - a) * cosineComponent * cosineComponent);
                    }
                };
            }

            namespace emissionTaperTriplet
            {
                struct SpatialWindowFunction
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const coordinate_x, scalar_X const L_x) const
                    {
                        scalar_X const x = coordinate_x - L_x * scalar_X(0.5);
                        scalar_X const lambda = scalar_X(5.0) / L_x;
                        scalar_X const cosineComponent = math::cos(acclib::math::Pi<scalar_X>::value * x / L_x);
                        return scalar_X(math::abs(x) <= scalar_X(0.5) * L_x)
                               * (math::exp(scalar_X(-1.0) * lambda * math::abs(x)) * cosineComponent * cosineComponent);
                    }
                };
            }

            namespace emissionTaperGauss
            {
                struct SpatialWindowFunction
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const coordinate_x, scalar_X const L_x) const
                    {
                        scalar_X const x = coordinate_x - L_x * scalar_X(0.5);
                        scalar_X const sigma = scalar_X(0.4) * L_x;
                        scalar_X const normalizedPosition = x / sigma;
                        return scalar_X(math::abs(x) <= scalar_X(0.5) * L_x)
                               * (math::exp(scalar_X(-0.5) * normalizedPosition * normalizedPosition));
                    }
                };
            }

            namespace emissionTaperNone
            {
                struct SpatialWindowFunction
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const coordinate_x, scalar_X const L_x) const
                    {
                        return scalar_X(1.0);
                    }
                };
            }


        }
    }
}
