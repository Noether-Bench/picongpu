

#pragma once


#include <acclib/attribute/FunctionQualifiers.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            namespace ionMath
            {
                template<typename A>
                HOST_DEVICE_INLINE A square(A a)
                {
                    return a * a;
                }

                template<typename A>
                HOST_DEVICE_INLINE A cube(A a)
                {
                    return a * a * a;
                }

                template<typename A>
                HOST_DEVICE_INLINE A fourthPow(A a)
                {
                    A const b = a * a;
                    return b * b;
                }

                template<typename A, typename R>
                HOST_DEVICE_INLINE R square(A a)
                {
                    return a * a;
                }

                template<typename A, typename R>
                HOST_DEVICE_INLINE R cube(A a)
                {
                    return a * a * a;
                }

                template<typename A, typename R>
                HOST_DEVICE_INLINE R fourthPow(A a)
                {
                    R const b = a * a;
                    return b * b;
                }

            }

        }
    }
}
