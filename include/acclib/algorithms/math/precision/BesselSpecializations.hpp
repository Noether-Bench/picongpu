
#pragma once

#include "acclib/types.hpp"

#include <cmath>

namespace acclib
{
    namespace math
    {
        namespace besselFuncs
        {
            template<>
            struct I0<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::cyl_bessel_i0f(x);
#else
                    return std::cyl_bessel_i(0.f, x);
#endif
                }
            };

            template<>
            struct I1<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::cyl_bessel_i1f(x);
#else
                    return std::cyl_bessel_i(1.f, x);
#endif
                }
            };

            template<>
            struct J0<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::j0f(x);
#else
                    return std::cyl_bessel_j(0.f, x);
#endif
                }
            };

            template<>
            struct J1<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::j1f(x);
#else
                    return std::cyl_bessel_j(1.f, x);
#endif
                }
            };

            template<>
            struct Jn<int, float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(int const& n, result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::jnf(n, x);
#else
                    return std::cyl_bessel_j(static_cast<float>(n), x);
#endif
                }
            };

            template<>
            struct Y0<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::y0f(x);
#else
                    return std::cyl_neumann(0.f, x);
#endif
                }
            };

            template<>
            struct Y1<float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::y1f(x);
#else
                    return std::cyl_neumann(1.f, x);
#endif
                }
            };

            template<>
            struct Yn<int, float>
            {
                using result = float;

                HOST_DEVICE_INLINE result operator()(int const& n, result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::ynf(n, x);
#else
                    return std::cyl_neumann(static_cast<float>(n), x);
#endif
                }
            };

        }
    }

    namespace math
    {
        namespace besselFuncs
        {
            template<>
            struct I0<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::cyl_bessel_i0(x);
#else
                    return std::cyl_bessel_i(0, x);
#endif
                }
            };

            template<>
            struct I1<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::cyl_bessel_i1(x);
#else
                    return std::cyl_bessel_i(1, x);
#endif
                }
            };

            template<>
            struct J0<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::j0(x);
#else
                    return std::cyl_bessel_j(0, x);
#endif
                }
            };

            template<>
            struct J1<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::j1(x);
#else
                    return std::cyl_bessel_j(1, x);
#endif
                }
            };

            template<>
            struct Jn<int, double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(int const& n, result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::jn(n, x);
#else
                    return std::cyl_bessel_j(n, x);
#endif
                }
            };

            template<>
            struct Y0<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::y0(x);
#else
                    return std::cyl_neumann(0, x);
#endif
                }
            };

            template<>
            struct Y1<double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::y1(x);
#else
                    return std::cyl_neumann(1, x);
#endif
                }
            };

            template<>
            struct Yn<int, double>
            {
                using result = double;

                HOST_DEVICE_INLINE result operator()(int const& n, result const& x)
                {
#if (ACCLIB_DEVICE_COMPILE == 1)
                    return ::yn(n, x);
#else
                    return std::cyl_neumann(n, x);
#endif
                }
            };

        }
    }
}
