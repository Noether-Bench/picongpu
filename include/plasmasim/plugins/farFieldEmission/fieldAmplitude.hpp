
#pragma once

#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/utilities.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/math/Complex.hpp>
#include <acclib/mpi/MpiStructDescriptor.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            template<typename T_Precision = plasmasim::scalar_64>
            class ComplexFieldSum
            {
            public:
                using complex_pulse = alpaka::Complex<T_Precision>;
                static constexpr uint32_t fieldComponentCount
                    = uint32_t(3) * uint32_t(sizeof(complex_pulse) / sizeof(typename complex_pulse::value_type));

                HOST_DEVICE_INLINE ComplexFieldSum(void)
                {
                }

                HOST_DEVICE_INLINE ComplexFieldSum(
                    plasmasim::scalar_64 const x_real,
                    plasmasim::scalar_64 const x_imag,
                    plasmasim::scalar_64 const y_real,
                    plasmasim::scalar_64 const y_imag,
                    plasmasim::scalar_64 const z_real,
                    plasmasim::scalar_64 const z_imag)
                    : field_sum_x(x_real, x_imag)
                    , field_sum_y(y_real, y_imag)
                    , field_sum_z(z_real, z_imag)
                {
                }

                HOST_DEVICE_INLINE ComplexFieldSum(complex_pulse const& x, complex_pulse const& y, complex_pulse const& z)
                    : field_sum_x(x)
                    , field_sum_y(y)
                    , field_sum_z(z)
                {
                }

                HOST_DEVICE_INLINE static ComplexFieldSum zero(void)
                {
                    ComplexFieldSum result;
                    result.field_sum_x = complex_pulse{};
                    result.field_sum_y = complex_pulse{};
                    result.field_sum_z = complex_pulse{};
                    return result;
                }

                HOST_DEVICE_INLINE ComplexFieldSum& operator+=(ComplexFieldSum const& other)
                {
                    field_sum_x += other.field_sum_x;
                    field_sum_y += other.field_sum_y;
                    field_sum_z += other.field_sum_z;
                    return *this;
                }

                HOST_DEVICE_INLINE ComplexFieldSum& operator-=(ComplexFieldSum const& other)
                {
                    field_sum_x -= other.field_sum_x;
                    field_sum_y -= other.field_sum_y;
                    field_sum_z -= other.field_sum_z;
                    return *this;
                }

                DEVICE_INLINE void accumulateParticleTerm(
                    vector_double const& realVectorTerm,
                    scalar_X const phase,
                    scalar_X const formFactorSample)
                {
                    alpaka::Complex<scalar_64> const phasor = weightedPhasor(phase, formFactorSample);
                    addRotated(field_sum_x, realVectorTerm.x(), phasor);
                    addRotated(field_sum_y, realVectorTerm.y(), phasor);
                    addRotated(field_sum_z, realVectorTerm.z(), phasor);
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 computeSpectralIntensity(void)
                {
                    return intensityPrefactor() * squaredMagnitude();
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 debug(void)
                {
                    return field_sum_x.real();
                }

                HOST_DEVICE_INLINE complex_pulse getFieldSumX() const
                {
                    return this->field_sum_x;
                }

                HOST_DEVICE_INLINE complex_pulse getFieldSumY() const
                {
                    return this->field_sum_y;
                }

                HOST_DEVICE_INLINE complex_pulse getFieldSumZ() const
                {
                    return this->field_sum_z;
                }

            private:
                HOST_DEVICE_INLINE static plasmasim::scalar_64 intensityPrefactor()
                {
                    return 1.0
                           / (16. * ionMath::cube(acclib::math::Pi<plasmasim::scalar_64>::value) * plasmasim::sim.scaledUnits.getPermittivity()
                              * plasmasim::sim.scaledUnits.getLightVelocity());
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 squaredMagnitude() const
                {
                    return acclib::math::norm(field_sum_x) + acclib::math::norm(field_sum_y) + acclib::math::norm(field_sum_z);
                }

                DEVICE_INLINE static alpaka::Complex<scalar_64> weightedPhasor(scalar_X const phase, scalar_X const formFactorSample)
                {
                    scalar_X sinResult, cosineOut;
                    acclib::math::sincos(phase, sinResult, cosineOut);
                    return alpaka::Complex<scalar_64>{scalar_64{cosineOut * formFactorSample}, scalar_64{sinResult * formFactorSample}};
                }

                DEVICE_INLINE static void addRotated(
                    complex_pulse& component,
                    scalar_64 const projection,
                    alpaka::Complex<scalar_64> const& phasor)
                {
                    component += complex_pulse{projection * phasor.real(), projection * phasor.imag()};
                }

                complex_pulse field_sum_x;
                complex_pulse field_sum_y;
                complex_pulse field_sum_z;
            };
        }
    }
}

namespace acclib
{
    namespace mpi
    {
        template<>
        HOST_INLINE MPI_RepeatedDatatype getMPI_RepeatedDatatype<plasmasim::plugins::farFieldEmission::ComplexFieldSum<>>()
        {
            MPI_RepeatedDatatype result
                = getMPI_RepeatedDatatype<plasmasim::plugins::farFieldEmission::ComplexFieldSum<>::complex_pulse::value_type>();
            result.repeatCount *= plasmasim::plugins::farFieldEmission::ComplexFieldSum<>::fieldComponentCount;
            return result;
        };

    }
}

namespace acclib
{
    namespace algorithms
    {
        namespace precisionConvert
        {
            template<typename ConvertedType>
            struct TypeConvert<ConvertedType, plasmasim::plugins::farFieldEmission::ComplexFieldSum<ConvertedType>>
            {
                using result = plasmasim::plugins::farFieldEmission::ComplexFieldSum<ConvertedType> const;

                HOST_DEVICE_INLINE result operator()(result const& fieldAmplitude) const
                {
                    return fieldAmplitude;
                }
            };

            template<typename ConvertedType, typename SourceElemType>
            struct TypeConvert<ConvertedType, plasmasim::plugins::farFieldEmission::ComplexFieldSum<SourceElemType>>
            {
                using result = plasmasim::plugins::farFieldEmission::ComplexFieldSum<ConvertedType>;
                using InputValueType = plasmasim::plugins::farFieldEmission::ComplexFieldSum<SourceElemType>;

                HOST_DEVICE_INLINE result operator()(InputValueType const& fieldAmplitude) const
                {
                    result Result(
                        precisionConvert<result::complex_pulse::type>(fieldAmplitude.getFieldSumX()),
                        precisionConvert<result::complex_pulse::type>(fieldAmplitude.getFieldSumY()),
                        precisionConvert<result::complex_pulse::type>(fieldAmplitude.getFieldSumZ()));
                    return Result;
                }
            };

        }
    }
}
