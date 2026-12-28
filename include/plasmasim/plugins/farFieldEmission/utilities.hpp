
#pragma once

#include <acclib/attribute/FunctionQualifiers.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace ionMath
            {

                template<typename A>
                HOST_DEVICE_INLINE A square(A a)
                {
                    return a * a;
                }

                template<typename A, typename R>
                HOST_DEVICE_INLINE R square(A a)
                {
                    return a * a;
                }

                template<typename A>
                HOST_DEVICE_INLINE A cube(A a)
                {
                    return a * a * a;
                }

                template<typename A, typename R>
                HOST_DEVICE_INLINE R cube(A a)
                {
                    return a * a * a;
                }

                template<typename A, typename R = A>
                struct CubicPower
                {
                    HOST_DEVICE_INLINE R operator()(A a)
                    {
                        return a * a * a;
                    }
                };

                template<typename A, typename R = A>
                struct Square
                {
                    HOST_DEVICE_INLINE R operator()(A a) const
                    {
                        return a * a;
                    }
                };

            }

        }

    }

}
