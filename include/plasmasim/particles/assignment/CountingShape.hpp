
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>
#include <acclib/memory/Array.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace shapes
        {
            namespace detail
            {
                struct Counter
                {
                    static constexpr uint32_t support = 0;
                };

            }

            struct Counter
            {
                static constexpr uint32_t depositShapeOrder = 0u;

                struct ChargeDepositShape : public detail::Counter
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {

                        bool const in_bin = -1.0_X < x && x <= 0.0_X;

                        return scalar_X(in_bin);
                    }
                };

                struct ChargeDepositOnSupport : public detail::Counter
                {
                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        bool const in_bin = 0.0_X <= x && x < 1.0_X;

                        return scalar_X(in_bin);
                    }
                };
            };

        }
    }
}
