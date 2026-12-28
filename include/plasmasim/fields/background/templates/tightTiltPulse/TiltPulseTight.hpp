

#pragma once
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/fieldComponentCount.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

#include <array>
#include <tuple>

namespace plasmasim::templates::tightTiltPulse
{
    using float_pulse = scalar_X;
    using float3_Field = ::acclib::math::Vector<float_pulse, 3u>;
    using complex_pulse = alpaka::Complex<float_pulse>;
    using complex_double = alpaka::Complex<scalar_64>;

    struct EnvelopeCoords
    {
        float_pulse x, y, z, t, nu, xi;
    };

    constexpr uint32_t cutoffSigmas = 6;

    template<typename T_GridQuantity>
    struct TiltPulseTight
    {
    public:
        HOST_DEVICE_INLINE static std::array<float_pulse, 11u> computeBasicTerms(
            scalar_64 const& phi,
            scalar_64 const& vel_ratio,
            scalar_64 const& carrier_wavelength_SI,
            scalar_64 const& pulse_duration_SI,
            scalar_64 const& waist_x_SI);

        HOST_DEVICE_INLINE static std::array<float_pulse, 7u> computeTrigTerms(
            std::array<float_pulse, 11u> const& basicTILTWAVETerms,
            float_pulse const& beamPolarizationAngle);

        ACCLIB_ALIGN(halfGlobalSize, NdVector<spatialDims> const);
        ACCLIB_ALIGN(focal_pos_SI, scalar_64 const);
        ACCLIB_ALIGN(carrier_wavelength_SI, scalar_64 const);
        ACCLIB_ALIGN(pulse_duration_SI, scalar_64 const);
        ACCLIB_ALIGN(waist_x_SI, scalar_64 const);
        ACCLIB_ALIGN(phi, scalar_64 const);
        ACCLIB_ALIGN(phiSign, scalar_X const);
        ACCLIB_ALIGN(vel_ratio, scalar_64 const);
        ACCLIB_ALIGN(user_delay_SI, scalar_64 const);
        ACCLIB_ALIGN(focus_z_shift_SI, scalar_64 const);
        ACCLIB_ALIGN(dt, scalar_64 const);
        ACCLIB_ALIGN(meters_per_code_length, scalar_64 const);
        ACCLIB_ALIGN(auto_delay, bool const);
        ACCLIB_ALIGN(initialTimeShift, scalar_64 const);
        ACCLIB_ALIGN(beamPolarizationAngle, scalar_64 const);
        ACCLIB_ALIGN(I, complex_pulse const);
        ACCLIB_ALIGN(basicTILTWAVETerms, std::array<float_pulse, 11u> const);
        ACCLIB_ALIGN(trigTerms, std::array<float_pulse, 7u> const);

        HOST_INLINE
        TiltPulseTight(
            scalar_64 const focal_pos_SI,
            scalar_64 const carrier_wavelength_SI,
            scalar_64 const pulse_duration_SI,
            scalar_64 const waist_x_SI,
            scalar_64 const phi = 90. * (PI / 180.),
            scalar_64 const vel_ratio = 1.0,
            scalar_64 const user_delay_SI = 0.0,
            bool const auto_delay = true,
            scalar_64 const focus_z_shift_SI = 0.0,
            scalar_64 const beamPolarizationAngle = 0. * (PI / 180.));


        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const;

        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& tileCellCoord, scalar_X const currentStep) const;


        template<uint32_t T_componentIdx>
        HOST_DEVICE_INLINE scalar_X fieldComponentAt(vecD_X const& tileCellCoord, scalar_X const currentStep) const;

        HOST_DEVICE_INLINE vec3_X sampleField(
            vecD_X const& tileCellCoord,
            acclib::math::Vector<vecD_X, detail::fieldComponentCount> const& extraOffsets,
            scalar_X const currentStep) const;

        HOST_DEVICE_INLINE bool isOutsideTILTWAVEEnvelope(EnvelopeCoords const& envelopeCoords) const;

        HOST_DEVICE_INLINE EnvelopeCoords toEnvelopeCoords(vec3_64 const& pos, scalar_64 const& time) const;

        HOST_DEVICE_INLINE
        std::tuple<std::array<float_pulse, 6u>, std::array<complex_pulse, 6u>> computeSharedHelpers(
            EnvelopeCoords const& envelopeCoords) const;

        HOST_DEVICE_INLINE complex_pulse defineTILTWAVEEnvelope(
            EnvelopeCoords const& envelopeCoords,
            std::tuple<std::array<float_pulse, 6u>, std::array<complex_pulse, 6u>> const& sharedHelperTuple) const;

        HOST_DEVICE_INLINE float_pulse calcTILTWAVEFieldX(vec3_64 const& pos, scalar_64 const time) const;

        HOST_DEVICE_INLINE float_pulse calcTILTWAVEFieldY(vec3_64 const& pos, scalar_64 const time) const;

        HOST_DEVICE_INLINE float_pulse calcTILTWAVEFieldZ(vec3_64 const& pos, scalar_64 const time) const;

        HOST_DEVICE_INLINE vec3_X getTILTWAVEField_Normalized(
            acclib::math::Vector<vecD_64, detail::fieldComponentCount> const& samplePos_SI,
            scalar_64 const time) const;
    };

}

#include "plasmasim/fields/background/templates/tightTiltPulse/TILTWAVETight_impl.hpp"
