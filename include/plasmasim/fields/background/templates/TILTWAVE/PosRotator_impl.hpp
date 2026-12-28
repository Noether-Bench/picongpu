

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
                template<typename T_Item, typename T_AngleScalar>
                struct PosRotator;

                template<typename T_Item, uint32_t T_spaceDim, typename T_AngleScalar>
                struct PosRotator<acclib::math::Vector<T_Item, T_spaceDim>, T_AngleScalar>
                {
                    static_assert(T_spaceDim == 2u || T_spaceDim == 3u, "positions are rotated in 2D or 3D only");

                    using result = acclib::math::Vector<T_Item, T_spaceDim>;
                    using AngleScalar = T_AngleScalar;

                    HOST_DEVICE_INLINE result operator()(result const& samplePos, AngleScalar const phi) const
                    {
                        auto const sinAngle = math::sin(AngleScalar(phi));
                        auto const cosAngle = math::cos(AngleScalar(phi));

                        if constexpr(T_spaceDim == 3u)
                        {
                            auto const yz = rotateInPlane(samplePos.y(), samplePos.z(), sinAngle, cosAngle);
                            return result(samplePos.x(), yz[0], yz[1]);
                        }
                        else
                            return rotateInPlane(samplePos.y(), samplePos.x(), sinAngle, cosAngle);
                    }

                    //! rotate the (along, across) pair of a position into the pulse frame
                    template<typename T_Trig>
                    HOST_DEVICE_INLINE static acclib::math::Vector<T_Item, 2u> rotateInPlane(
                        T_Item const along,
                        T_Item const across,
                        T_Trig const sinAngle,
                        T_Trig const cosAngle)
                    {
                        return acclib::math::Vector<T_Item, 2u>(
                            -sinAngle * along - cosAngle * across,
                            +cosAngle * along - sinAngle * across);
                    }
                };

                template<typename T_Item, typename T_AngleScalar>
                HOST_DEVICE_INLINE typename PosRotator<T_Item, T_AngleScalar>::result rotatePos(
                    T_Item const& samplePos,
                    T_AngleScalar const phi)
                {
                    return PosRotator<T_Item, T_AngleScalar>()(samplePos, phi);
                }

            }
        }
    }
}
