
#pragma once

#include "acclib/algorithms/TypeConvert.hpp"
#include "acclib/algorithms/math.hpp"
#include "acclib/math/complex/Complex.hpp"
#include "acclib/mpi/MpiStructDescriptor.hpp"
#include "acclib/traits/ComponentElementType.hpp"
#include "acclib/traits/ComponentCountTrait.hpp"

#include <cmath>

namespace acclib
{
    namespace math
    {

        template<typename T_Item>
        struct Euler;

        template<typename T_Item>
        HOST_DEVICE_INLINE typename Euler<T_Item>::result polarToComplex(T_Item const& magnitude, T_Item const& phase)
        {
            return Euler<T_Item>()(magnitude, phase);
        }

        template<typename T_Item>
        HOST_DEVICE_INLINE typename Euler<T_Item>::result polarToComplex(
            T_Item const& magnitude,
            T_Item const& sinResult,
            T_Item const& cosineOut)
        {
            return Euler<T_Item>()(magnitude, sinResult, cosineOut);
        }

        template<typename T_Item>
        struct Euler
        {
            using result = alpaka::Complex<T_Item>;

            HOST_DEVICE_INLINE result operator()(T_Item const& magnitude, T_Item const& phase)
            {
                return result(magnitude * acclib::math::cos(phase), magnitude * acclib::math::sin(phase));
            }

            HOST_DEVICE_INLINE result operator()(T_Item const& magnitude, T_Item const& sinResult, T_Item const& cosineOut)
            {
                return result(magnitude * cosineOut, magnitude * sinResult);
            }
        };

        template<typename T_Item>
        struct Magnitude<alpaka::Complex<T_Item>>
        {
            using result = typename alpaka::Complex<T_Item>::value_type;

            HOST_DEVICE_INLINE result operator()(alpaka::Complex<T_Item> const& other)
            {
                return other.real() * other.real() + other.imag() * other.imag();
            }
        };

    }
}

namespace acclib
{
    namespace algorithms
    {
        namespace precisionConvert
        {

            template<typename T_CastTarget>
            struct TypeConvert<T_CastTarget, alpaka::Complex<T_CastTarget>>
            {
                using result = alpaka::Complex<T_CastTarget> const;

                HOST_DEVICE_INLINE result operator()(alpaka::Complex<T_CastTarget> const& sourceComplex) const
                {
                    return sourceComplex;
                }
            };

            template<typename T_CastTarget, typename T_SourceScalar>
            struct TypeConvert<T_CastTarget, alpaka::Complex<T_SourceScalar>>
            {
                using result = alpaka::Complex<T_CastTarget>;

                HOST_DEVICE_INLINE result operator()(alpaka::Complex<T_SourceScalar> const& sourceComplex) const
                {
                    return result(sourceComplex);
                }
            };

        }
    }

    namespace mpi
    {
        template<>
        HOST_INLINE MPI_RepeatedDatatype getMPI_RepeatedDatatype<alpaka::Complex<float>>()
        {
            using ComplexMpiElement = alpaka::Complex<float>;
            MPI_RepeatedDatatype result = getMPI_RepeatedDatatype<ComplexMpiElement::value_type>();
            result.repeatCount *= uint32_t(sizeof(ComplexMpiElement) / sizeof(ComplexMpiElement::value_type));
            return result;
        };

        template<>
        HOST_INLINE MPI_RepeatedDatatype getMPI_RepeatedDatatype<alpaka::Complex<double>>()
        {
            using ComplexMpiElement = alpaka::Complex<double>;
            MPI_RepeatedDatatype result = getMPI_RepeatedDatatype<ComplexMpiElement::value_type>();
            result.repeatCount *= uint32_t(sizeof(ComplexMpiElement) / sizeof(ComplexMpiElement::value_type));
            return result;
        };

    }
}
