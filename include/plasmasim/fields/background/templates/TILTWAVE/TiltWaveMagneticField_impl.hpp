

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/TiltWaveMagneticField.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/DelayEstimator_SI_impl.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/PosRotator_impl.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/computeSamplePos_SI_impl.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/mappings/simulation/GridPartition.hpp>
#include <acclib/math/Complex.hpp>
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
                HOST_DEVICE_INLINE acclib::math::Vector<vec3_64, fieldComponentCount> embedSamplePositions(
                    acclib::math::Vector<vecD_64, fieldComponentCount> const& samplePos_SI,
                    uint32_t const numAxes,
                    uint32_t const firstAxis)
                {
                    using PosBatch = acclib::math::Vector<vec3_64, fieldComponentCount>;
                    PosBatch pos(PosBatch::create(vec3_64::create(0.0)));

                    for(uint32_t k = 0; k < fieldComponentCount; ++k)
                    {
                        for(uint32_t i = 0; i < numAxes; ++i)
                            pos[k][i + firstAxis] = samplePos_SI[k][i];
                    }
                    return pos;
                }

                //! SI positions of the staggered magnetic field components of a cell, relative to the pulse
                HOST_DEVICE_INLINE acclib::math::Vector<vecD_64, fieldComponentCount> magneticSamplePos_SI(
                    NdVector<spatialDims> const& tileCellCoord,
                    PulseGeometry const& geometry)
                {
                    traits::FieldStagger<fields::StaggeredCell, MagneticField> const bStagger;
                    return computeSamplePos_SI(tileCellCoord, bStagger(), geometry);
                }

                //! pulse parameters and sample coordinates in normalized code units
                struct PulseFrame
                {
                    TiltWaveMagneticField::float_pulse doubleTilt;
                    TiltWaveMagneticField::float_pulse speedCode;
                    TiltWaveMagneticField::float_pulse om0;
                    TiltWaveMagneticField::float_pulse temporalWidth;
                    TiltWaveMagneticField::float_pulse rayleighRange;
                    TiltWaveMagneticField::float_pulse wy;
                    TiltWaveMagneticField::float_pulse k;
                    TiltWaveMagneticField::float_pulse x;
                    TiltWaveMagneticField::float_pulse y;
                    TiltWaveMagneticField::float_pulse z;
                    TiltWaveMagneticField::float_pulse t;
                    TiltWaveMagneticField::float_pulse sinDouble;
                    TiltWaveMagneticField::float_pulse cosDouble;
                };

                HOST_DEVICE_INLINE PulseFrame makePulseFrame(
                    TiltWaveMagneticField const& field,
                    vec3_64 const& pos,
                    scalar_64 const time,
                    scalar_64 const VELOCITY_SCALE,
                    scalar_64 const STEP_TIME_SI,
                    scalar_64 const STEP_LENGTH_SI)
                {
                    using float_pulse = TiltWaveMagneticField::float_pulse;

                    auto const velRatio = float_pulse(field.vel_ratio);
                    auto const absFrontAngle = float_pulse(math::abs(field.phi));
                    float_pulse const tiltAngle
                        = math::atan2(float_pulse(1.0) - velRatio * math::cos(absFrontAngle), velRatio * math::sin(absFrontAngle));

                    auto const speedCode = float_pulse(sim.si.getLightVelocity() / VELOCITY_SCALE);
                    auto const codeWavelength = float_pulse(field.carrier_wavelength_SI / STEP_LENGTH_SI);
                    auto const w0 = float_pulse(field.waist_x_SI / STEP_LENGTH_SI);

                    PulseFrame frame;
                    frame.doubleTilt = float_pulse(2.0) * tiltAngle;
                    frame.speedCode = speedCode;
                    frame.om0 = float_pulse(2.0 * PI * speedCode / codeWavelength);
                    frame.temporalWidth = float_pulse(field.pulse_duration_SI * 2.0 / STEP_TIME_SI);
                    frame.rayleighRange = float_pulse(PI * w0 * w0 / codeWavelength);
                    frame.wy = float_pulse(field.waist_y_SI / STEP_LENGTH_SI);
                    frame.k = float_pulse(2.0 * PI / codeWavelength);
                    frame.x = float_pulse(field.phiSign * pos.x() / STEP_LENGTH_SI);
                    frame.y = float_pulse(field.phiSign * pos.y() / STEP_LENGTH_SI);
                    frame.z = float_pulse(pos.z() / STEP_LENGTH_SI);
                    frame.t = float_pulse(time / STEP_TIME_SI);
                    frame.sinDouble = math::sin(frame.doubleTilt);
                    frame.cosDouble = math::cos(frame.doubleTilt);
                    return frame;
                }

                //! sum of the phase terms of the y component, before the division by the focal terms
                HOST_DEVICE_INLINE auto byPhaseSum(PulseFrame const& frame, TiltWaveMagneticField::float_pulse const halfAngleTangent)
                {
                    using float_pulse = TiltWaveMagneticField::float_pulse;
                    using complex_pulse = alpaka::Complex<float_pulse>;

                    auto const speedCode = frame.speedCode;
                    auto const om0 = frame.om0;
                    auto const temporalWidth = frame.temporalWidth;
                    auto const rayleighRange = frame.rayleighRange;
                    auto const wy = frame.wy;
                    auto const k = frame.k;
                    auto const x = frame.x;
                    auto const y = frame.y;
                    auto const z = frame.z;
                    auto const t = frame.t;
                    auto const sinDouble = frame.sinDouble;
                    auto const cosDouble = frame.cosDouble;
                    float_pulse const cotDouble = math::tan(float_pulse(PI / 2) - frame.doubleTilt);

                    return speedCode * speedCode * k * om0 * temporalWidth * temporalWidth * wy * wy * x * x
                    + float_pulse(2.0) * speedCode * speedCode * om0 * t * t * wy * wy * rayleighRange
                    - complex_pulse(0, 2) * speedCode * speedCode * om0 * om0 * t * temporalWidth * temporalWidth * wy * wy * rayleighRange
                    + float_pulse(2.0) * speedCode * speedCode * om0 * temporalWidth * temporalWidth * y * y * rayleighRange
                    - float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange
                    + complex_pulse(0, 2) * speedCode * om0 * om0 * temporalWidth * temporalWidth * wy * wy * z * rayleighRange
                    + float_pulse(2.0) * om0 * wy * wy * z * z * rayleighRange
                    + float_pulse(4.0) * speedCode * om0 * t * wy * wy * y * rayleighRange * halfAngleTangent
                    - float_pulse(4.0) * om0 * wy * wy * y * z * rayleighRange * halfAngleTangent
                    - complex_pulse(0, 2) * speedCode * k * wy * wy * x * x * z * halfAngleTangent * halfAngleTangent
                    + float_pulse(2.0) * om0 * wy * wy * y * y * rayleighRange * halfAngleTangent * halfAngleTangent
                    - float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange * halfAngleTangent * halfAngleTangent
                    - complex_pulse(0, 4) * speedCode * y * y * z * rayleighRange * halfAngleTangent * halfAngleTangent
                    + float_pulse(4.0) * om0 * wy * wy * z * z * rayleighRange * halfAngleTangent * halfAngleTangent
                    - complex_pulse(0, 2) * speedCode * k * wy * wy * x * x * y * cotDouble
                          * halfAngleTangent * halfAngleTangent
                    - float_pulse(4.0) * speedCode * om0 * t * wy * wy * y * rayleighRange * cotDouble
                          * halfAngleTangent * halfAngleTangent
                    - complex_pulse(0, 4) * speedCode * y * y * y * rayleighRange * cotDouble * halfAngleTangent
                          * halfAngleTangent
                    + float_pulse(4.0) * om0 * wy * wy * y * z * rayleighRange * cotDouble * halfAngleTangent
                          * halfAngleTangent
                    + float_pulse(2.0) * z * sinDouble
                          * (+om0
                                 * (+speedCode * speedCode
                                        * (complex_pulse(0, 1) * t * t * wy * wy + om0 * t * temporalWidth * temporalWidth * wy * wy
                                           + complex_pulse(0, 1) * temporalWidth * temporalWidth * y * y)
                                    - speedCode * (complex_pulse(0, 2) * t + om0 * temporalWidth * temporalWidth) * wy * wy * z
                                    + complex_pulse(0, 1) * wy * wy * z * z)
                             + complex_pulse(0, 2) * om0 * wy * wy * y * (speedCode * t - z) * halfAngleTangent
                             + complex_pulse(0, 1) * halfAngleTangent * halfAngleTangent
                                   * (complex_pulse(0, -2) * speedCode * y * y * z
                                      + om0 * wy * wy * (y * y - float_pulse(2.0) * (speedCode * t - z) * z)))
                    + float_pulse(2.0) * y * cosDouble
                          * (+om0
                                 * (+speedCode * speedCode
                                        * (complex_pulse(0, 1) * t * t * wy * wy + om0 * t * temporalWidth * temporalWidth * wy * wy
                                           + complex_pulse(0, 1) * temporalWidth * temporalWidth * y * y)
                                    - speedCode * (complex_pulse(0, 2) * t + om0 * temporalWidth * temporalWidth) * wy * wy * z
                                    + complex_pulse(0, 1) * wy * wy * z * z)
                             + complex_pulse(0, 2) * om0 * wy * wy * y * (speedCode * t - z) * halfAngleTangent
                             + complex_pulse(0, 1)
                                   * (complex_pulse(0, -4) * speedCode * y * y * z
                                      + om0 * wy * wy * (y * y - float_pulse(4.0) * (speedCode * t - z) * z)
                                      - float_pulse(2.0) * y
                                            * (+speedCode * om0 * t * wy * wy + complex_pulse(0, 1) * speedCode * y * y
                                               - om0 * wy * wy * z)
                                            * cotDouble)
                                   * halfAngleTangent * halfAngleTangent);
                }

                //! exponent of the transverse component for x polarization, with the focal and envelope terms the field is scaled by
                struct BzPolXPhase
                {
                    alpaka::Complex<TiltWaveMagneticField::float_pulse> exponent;
                    alpaka::Complex<TiltWaveMagneticField::float_pulse> focal;
                    alpaka::Complex<TiltWaveMagneticField::float_pulse> envelope;
                };

                HOST_DEVICE_INLINE BzPolXPhase bzPolXPhase(
                    PulseFrame const& frame,
                    TiltWaveMagneticField::float_pulse const sinTilt,
                    TiltWaveMagneticField::float_pulse const cosTilt,
                    TiltWaveMagneticField::float_pulse const halfAngleTangent)
                {
                    using float_pulse = TiltWaveMagneticField::float_pulse;
                    using complex_pulse = alpaka::Complex<float_pulse>;

                    auto const doubleTilt = frame.doubleTilt;
                    auto const speedCode = frame.speedCode;
                    auto const om0 = frame.om0;
                    auto const temporalWidth = frame.temporalWidth;
                    auto const rayleighRange = frame.rayleighRange;
                    auto const wy = frame.wy;
                    auto const k = frame.k;
                    auto const x = frame.x;
                    auto const y = frame.y;
                    auto const z = frame.z;
                    auto const t = frame.t;
                    auto const sinDouble = frame.sinDouble;
                    auto const cosDouble = frame.cosDouble;

                    complex_pulse const subExpr1 = -(speedCode * z) - speedCode * y * math::tan(float_pulse(PI / 2) - doubleTilt)
                                               + complex_pulse(0, 1) * speedCode * rayleighRange / sinDouble;
                    complex_pulse const subExpr2 = complex_pulse(0, 1) * rayleighRange - y * cosDouble - z * sinDouble;
                    complex_pulse const subExpr3 = subExpr2 * speedCode;
                    complex_pulse const subExpr4 = speedCode * om0 * temporalWidth * temporalWidth
                                               - complex_pulse(0, 1) * y * cosDouble / cosTilt / cosTilt * halfAngleTangent
                                               - complex_pulse(0, 2) * z * halfAngleTangent * halfAngleTangent;
                    complex_pulse const subExpr5
                        = float_pulse(2.0) * speedCode * t - complex_pulse(0, 1) * speedCode * om0 * temporalWidth * temporalWidth - float_pulse(2.0) * z
                          + float_pulse(8.0) * y / sinDouble / sinDouble / sinDouble * sinTilt * sinTilt * sinTilt * sinTilt
                          - float_pulse(2.0) * z * halfAngleTangent * halfAngleTangent;

                    float_pulse const spectralSpread = om0 * om0 * temporalWidth * temporalWidth;

                    BzPolXPhase phase;
                    phase.focal = subExpr3;
                    phase.envelope = subExpr4;
                    phase.exponent
                        = ((om0 * y * rayleighRange / cosTilt / cosTilt / cosTilt / cosTilt) / subExpr1
                           - (complex_pulse(0, 2) * k * x * x) / subExpr2
                           - (complex_pulse(0, 1) * om0 * om0 * temporalWidth * temporalWidth * rayleighRange) / subExpr2
                           - (complex_pulse(0, 4) * y * y * rayleighRange) / (wy * wy * subExpr2)
                           + (spectralSpread * y * cosDouble) / subExpr2
                           + (float_pulse(4.0) * y * y * y * cosDouble) / (wy * wy * subExpr2)
                           + (spectralSpread * z * sinDouble) / subExpr2
                           + (float_pulse(4.0) * y * y * z * sinDouble) / (wy * wy * subExpr2)
                           + (complex_pulse(0, 2) * om0 * y * y * cosDouble / cosTilt / cosTilt * halfAngleTangent) / subExpr3
                           + (om0 * y * rayleighRange * cosDouble / cosTilt / cosTilt * halfAngleTangent) / subExpr3
                           + (complex_pulse(0, 1) * om0 * y * y * cosDouble * cosDouble / cosTilt / cosTilt * halfAngleTangent) / subExpr3
                           + (complex_pulse(0, 4) * om0 * y * z * halfAngleTangent * halfAngleTangent) / subExpr3
                           - (float_pulse(2.0) * om0 * z * rayleighRange * halfAngleTangent * halfAngleTangent) / subExpr3
                           - (complex_pulse(0, 2) * om0 * z * z * sinDouble * halfAngleTangent * halfAngleTangent) / subExpr3
                           - (om0 * subExpr5 * subExpr5) / (speedCode * subExpr4))
                          / float_pulse(4.0);
                    return phase;
                }

                //! sum of the phase terms of the transverse component for y-z polarization, before the division by the focal terms
                HOST_DEVICE_INLINE auto bzPolYZPhaseSum(
                    PulseFrame const& frame,
                    TiltWaveMagneticField::float_pulse const sinTilt,
                    TiltWaveMagneticField::float_pulse const cosTilt,
                    TiltWaveMagneticField::float_pulse const halfAngleTangent)
                {
                    using float_pulse = TiltWaveMagneticField::float_pulse;
                    using complex_pulse = alpaka::Complex<float_pulse>;

                    auto const doubleTilt = frame.doubleTilt;
                    auto const speedCode = frame.speedCode;
                    auto const om0 = frame.om0;
                    auto const temporalWidth = frame.temporalWidth;
                    auto const rayleighRange = frame.rayleighRange;
                    auto const wy = frame.wy;
                    auto const k = frame.k;
                    auto const x = frame.x;
                    auto const y = frame.y;
                    auto const z = frame.z;
                    auto const t = frame.t;
                    auto const sinDouble = frame.sinDouble;
                    auto const cosDouble = frame.cosDouble;

                    return -speedCode * speedCode * k * om0 * temporalWidth * temporalWidth * wy * wy * x * x
                        - float_pulse(2.0) * speedCode * speedCode * om0 * t * t * wy * wy * rayleighRange
                        + complex_pulse(0, 2) * speedCode * speedCode * om0 * om0 * t * temporalWidth * temporalWidth * wy * wy * rayleighRange
                        - float_pulse(2.0) * speedCode * speedCode * om0 * temporalWidth * temporalWidth * y * y * rayleighRange
                        + float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange
                        - complex_pulse(0, 2) * speedCode * om0 * om0 * temporalWidth * temporalWidth * wy * wy * z * rayleighRange
                        - float_pulse(2.0) * om0 * wy * wy * z * z * rayleighRange
                        - complex_pulse(0, 8) * om0 * wy * wy * y * (speedCode * t - z) * z * sinTilt * sinTilt
                        + complex_pulse(0, 8) / sinDouble
                              * (float_pulse(2.0) * z * z
                                     * (speedCode * om0 * t * wy * wy + complex_pulse(0, 1) * speedCode * y * y
                                        - om0 * wy * wy * z)
                                 + y
                                       * (speedCode * k * wy * wy * x * x
                                          - complex_pulse(0, 2) * speedCode * om0 * t * wy * wy * rayleighRange
                                          + float_pulse(2.0) * speedCode * y * y * rayleighRange
                                          + complex_pulse(0, 2) * om0 * wy * wy * z * rayleighRange)
                                       * math::tan(float_pulse(PI) / float_pulse(2.0) - doubleTilt) / sinDouble)
                              * sinTilt * sinTilt * sinTilt * sinTilt
                        - complex_pulse(0, 2) * speedCode * speedCode * om0 * t * t * wy * wy * z * sinDouble
                        - float_pulse(2.0) * speedCode * speedCode * om0 * om0 * t * temporalWidth * temporalWidth * wy * wy * z * sinDouble
                        - complex_pulse(0, 2) * speedCode * speedCode * om0 * temporalWidth * temporalWidth * y * y * z * sinDouble
                        + complex_pulse(0, 4) * speedCode * om0 * t * wy * wy * z * z * sinDouble
                        + float_pulse(2.0) * speedCode * om0 * om0 * temporalWidth * temporalWidth * wy * wy * z * z * sinDouble
                        - complex_pulse(0, 2) * om0 * wy * wy * z * z * z * sinDouble
                        - float_pulse(4.0) * speedCode * om0 * t * wy * wy * y * rayleighRange * halfAngleTangent
                        + float_pulse(4.0) * om0 * wy * wy * y * z * rayleighRange * halfAngleTangent
                        + complex_pulse(0, 2) * y * y
                              * (speedCode * om0 * t * wy * wy + complex_pulse(0, 1) * speedCode * y * y - om0 * wy * wy * z)
                              * cosDouble * cosDouble / cosTilt / cosTilt * halfAngleTangent
                        + complex_pulse(0, 2) * speedCode * k * wy * wy * x * x * z * halfAngleTangent * halfAngleTangent
                        - float_pulse(2.0) * om0 * wy * wy * y * y * rayleighRange * halfAngleTangent * halfAngleTangent
                        + float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange * halfAngleTangent * halfAngleTangent
                        + complex_pulse(0, 4) * speedCode * y * y * z * rayleighRange * halfAngleTangent * halfAngleTangent
                        - float_pulse(4.0) * om0 * wy * wy * z * z * rayleighRange * halfAngleTangent * halfAngleTangent
                        - complex_pulse(0, 2) * om0 * wy * wy * y * y * z * sinDouble * halfAngleTangent * halfAngleTangent
                        - float_pulse(2.0) * y * cosDouble
                              * (om0
                                     * (speedCode * speedCode
                                            * (complex_pulse(0, 1) * t * t * wy * wy + om0 * t * temporalWidth * temporalWidth * wy * wy
                                               + complex_pulse(0, 1) * temporalWidth * temporalWidth * y * y)
                                        - speedCode * (complex_pulse(0, 2) * t + om0 * temporalWidth * temporalWidth) * wy * wy * z
                                        + complex_pulse(0, 1) * wy * wy * z * z)
                                 + complex_pulse(0, 2) * om0 * wy * wy * y * (speedCode * t - z) * halfAngleTangent
                                 + complex_pulse(0, 1)
                                       * (complex_pulse(0, -4) * speedCode * y * y * z
                                          + om0 * wy * wy * (y * y - float_pulse(4.0) * (speedCode * t - z) * z))
                                       * halfAngleTangent * halfAngleTangent);
                }
            }

            HOST_INLINE
            TiltWaveMagneticField::TiltWaveMagneticField(
                scalar_64 const focal_pos_SI,
                scalar_64 const carrier_wavelength_SI,
                scalar_64 const pulse_duration_SI,
                scalar_64 const waist_x_SI,
                scalar_64 const waist_y_SI,
                scalar_X const phi,
                scalar_X const vel_ratio,
                scalar_64 const user_delay_SI,
                bool const auto_delay,
                PulsePolarMode const pol)
                : focal_pos_SI(focal_pos_SI)
                , carrier_wavelength_SI(carrier_wavelength_SI)
                , pulse_duration_SI(pulse_duration_SI)
                , waist_x_SI(waist_x_SI)
                , waist_y_SI(waist_y_SI)
                , phi(phi)
                , phiSign(scalar_X(1.0))
                , vel_ratio(vel_ratio)
                , user_delay_SI(user_delay_SI)
                , dt(sim.si.getStepSize())
                , meters_per_code_length(sim.unit.length())
                , auto_delay(auto_delay)
                , pol(pol)
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                halfGlobalSize = gridPartition.getGlobalRegion().size / 2;
                initialTimeShift = detail::estimateDelay_SI(
                    detail::PulseDelayInputs{auto_delay, user_delay_SI, pulse_duration_SI, focal_pos_SI, phi, vel_ratio},
                    halfGlobalSize);
                if(phi < scalar_X(0.0))
                    phiSign = scalar_X(-1.0);
            }

            template<unsigned T_spaceDim>
            HOST_DEVICE_INLINE vec3_X TiltWaveMagneticField::getTILTWAVEBfield_Normalized(detail::FieldSamples const& samples) const
            {
                //! in-plane axis normal to y: z in 3D, x in 2D
                constexpr uint32_t acrossAxis = (T_spaceDim == AXES3) ? 2u : 0u;
                constexpr uint32_t firstAxis = (T_spaceDim == AXES3) ? 0u : 1u;
                constexpr uint32_t numAxes = (T_spaceDim == AXES3) ? uint32_t(spatialDims) : uint32_t(AXES2);

                auto const pos = detail::embedSamplePositions(samples.pos_SI, numAxes, firstAxis);
                auto const transverseAt = [&](vec3_64 const& samplePos) -> scalar_64
                {
                    if constexpr(T_spaceDim == AXES3)
                        return calcTILTWAVEBz_polX(samplePos, samples.time);
                    else
                        return -calcTILTWAVEBz_polX(samplePos, samples.time);
                };

                //! samples on the y axis [0] and on the in-plane axis normal to it [1]
                uint32_t const sampledAxes[2] = {1u, acrossAxis};
                scalar_64 bySamples[2];
                scalar_64 btSamples[2];
                for(uint32_t s = 0; s < 2u; ++s)
                {
                    bySamples[s] = calcTILTWAVEBy(pos[sampledAxes[s]], samples.time);
                    btSamples[s] = transverseAt(pos[sampledAxes[s]]);
                }

                auto const sinAngle = math::sin(phi);
                auto const cosAngle = math::cos(phi);

                vec3_X field = vec3_X::create(scalar_X(0.0));
                field[1] = scalar_X(-sinAngle * bySamples[0] + cosAngle * btSamples[0]);
                field[acrossAxis] = scalar_X(-cosAngle * bySamples[1] - sinAngle * btSamples[1]);
                return field;
            }

            template<unsigned T_spaceDim>
            HOST_DEVICE_INLINE vec3_X TiltWaveMagneticField::getTILTWAVEBfield_Normalized_Ey(detail::FieldSamples const& samples) const
            {
                constexpr uint32_t acrossAxis = (T_spaceDim == AXES3) ? 2u : 0u;
                constexpr uint32_t normalAxis = (T_spaceDim == AXES3) ? 0u : 2u;
                constexpr uint32_t firstAxis = (T_spaceDim == AXES3) ? 0u : 1u;
                constexpr uint32_t numAxes = (T_spaceDim == AXES3) ? uint32_t(spatialDims) : uint32_t(AXES2);

                auto const pos = detail::embedSamplePositions(samples.pos_SI, numAxes, firstAxis);
                auto const transverseAt = [&](vec3_64 const& samplePos) -> scalar_64
                {
                    if constexpr(T_spaceDim == AXES3)
                        return calcTILTWAVEBz_polYZ(samplePos, samples.time);
                    else
                        return -calcTILTWAVEBz_polX(samplePos, samples.time);
                };

                //! transverse samples, stored at the axis they are taken on
                vec3_64 transverse = vec3_64::create(0.0);
                for(uint32_t axis = 0; axis < 3u; ++axis)
                    if(axis != normalAxis)
                        transverse[axis] = transverseAt(pos[axis]);

                vec3_X field = vec3_X::create(scalar_X(0.0));
                field[normalAxis] = scalar_X(calcTILTWAVEBx(pos[normalAxis], samples.time));
                field[1] = scalar_X(+math::cos(phi) * transverse[1]);
                field[acrossAxis] = scalar_X(-math::sin(phi) * transverse[acrossAxis]);
                return field;
            }

            HOST_DEVICE_INLINE vec3_X TiltWaveMagneticField::operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
            {
                detail::FieldSamples const samples{
                    detail::magneticSamplePos_SI(
                        tileCellCoord,
                        detail::PulseGeometry{halfGlobalSize, meters_per_code_length, focal_pos_SI, phi}),
                    scalar_64(currentStep) * dt - initialTimeShift};
                switch(pol)
                {
                case POLARIZED_X:
                    return getTILTWAVEBfield_Normalized<spatialDims>(samples);

                case POLARIZED_YZ:
                    return getTILTWAVEBfield_Normalized_Ey<spatialDims>(samples);
                }
                return getTILTWAVEBfield_Normalized<spatialDims>(samples);
            }

            HOST_DEVICE_INLINE TiltWaveMagneticField::float_pulse TiltWaveMagneticField::calcTILTWAVEBy(vec3_64 const& pos, scalar_64 const time) const
            {
                using complex_pulse = alpaka::Complex<float_pulse>;
                using complex_double = alpaka::Complex<scalar_64>;
                scalar_64 const VELOCITY_SCALE = sim.si.getLightVelocity();
                scalar_64 const STEP_TIME_SI = sim.si.getStepSize();
                scalar_64 const STEP_LENGTH_SI = STEP_TIME_SI * VELOCITY_SCALE;

                detail::PulseFrame const frame
                    = detail::makePulseFrame(*this, pos, time, VELOCITY_SCALE, STEP_TIME_SI, STEP_LENGTH_SI);
                auto const doubleTilt = frame.doubleTilt;
                auto const speedCode = frame.speedCode;
                auto const om0 = frame.om0;
                auto const temporalWidth = frame.temporalWidth;
                auto const rayleighRange = frame.rayleighRange;
                auto const wy = frame.wy;
                auto const y = frame.y;
                auto const z = frame.z;
                auto const t = frame.t;
                auto const sinDouble = frame.sinDouble;
                auto const cosDouble = frame.cosDouble;
                float_pulse const cosTilt = math::cos(doubleTilt / 2.0);
                float_pulse const halfAngleTangent = math::tan(doubleTilt / 2.0);
                float_pulse const cotDouble = math::tan(float_pulse(PI / 2) - doubleTilt);
                float_pulse const frontOffset = -z - y * cotDouble;

                complex_pulse const subExpr1 = rayleighRange + complex_pulse(0, 1) * y * cosDouble + complex_pulse(0, 1) * z * sinDouble;
                complex_pulse const subExpr2
                    = speedCode * om0 * temporalWidth * temporalWidth
                      + complex_pulse(0, 2) * frontOffset * halfAngleTangent * halfAngleTangent;
                complex_pulse const subExpr3 = complex_pulse(0, 1) * rayleighRange - y * cosDouble - z * sinDouble;

                complex_pulse const subExpr4
                    = float_pulse(-1.0) * detail::byPhaseSum(frame, halfAngleTangent)
                      * complex_pulse(scalar_64(1.0) / complex_double(float_pulse(2.0) * speedCode * wy * wy * subExpr1 * subExpr2));

                complex_pulse const subExpr5
                    = complex_pulse(0, -1) * speedCode * om0 * temporalWidth * temporalWidth
                      + frontOffset * halfAngleTangent * halfAngleTangent * float_pulse(2.0);
                complex_pulse const subExpr6 = (speedCode * subExpr2) / (om0 * rayleighRange);
                complex_pulse const result
                    = (math::exp(subExpr4) * temporalWidth / cosTilt / cosTilt
                       * subExpr1
                       * (complex_pulse(0, 2) * speedCode * t + speedCode * om0 * temporalWidth * temporalWidth - complex_pulse(0, 4) * z
                          + speedCode * (complex_pulse(0, 2) * t + om0 * temporalWidth * temporalWidth) * cosDouble
                          + complex_pulse(0, 2) * y * halfAngleTangent)
                       * math::pow(subExpr3, float_pulse(-1.5)))
                      / (float_pulse(2.0) * subExpr5 * math::sqrt(subExpr6));

                return result.real() / VELOCITY_SCALE;
            }

            HOST_DEVICE_INLINE TiltWaveMagneticField::float_pulse TiltWaveMagneticField::calcTILTWAVEBz_polX(vec3_64 const& pos, scalar_64 const time) const
            {
                using complex_pulse = alpaka::Complex<float_pulse>;
                scalar_64 const VELOCITY_SCALE = sim.si.getLightVelocity();
                scalar_64 const STEP_TIME_SI = SI::TIME_STEP_SI;
                scalar_64 const STEP_LENGTH_SI = STEP_TIME_SI * VELOCITY_SCALE;

                detail::PulseFrame const frame
                    = detail::makePulseFrame(*this, pos, time, VELOCITY_SCALE, STEP_TIME_SI, STEP_LENGTH_SI);
                auto const doubleTilt = frame.doubleTilt;
                auto const speedCode = frame.speedCode;
                auto const om0 = frame.om0;
                auto const temporalWidth = frame.temporalWidth;
                auto const rayleighRange = frame.rayleighRange;
                auto const y = frame.y;
                auto const z = frame.z;
                auto const t = frame.t;
                float_pulse const sinTilt = math::sin(doubleTilt / float_pulse(2.0));
                float_pulse const cosTilt = math::cos(doubleTilt / float_pulse(2.0));
                float_pulse const halfAngleTangent = math::tan(doubleTilt / float_pulse(2.0));

                detail::BzPolXPhase const phase = detail::bzPolXPhase(frame, sinTilt, cosTilt, halfAngleTangent);

                complex_pulse const result = float_pulse(phiSign)
                                         * (complex_pulse(0, 2) * math::exp(phase.exponent) * temporalWidth * halfAngleTangent
                                            * (speedCode * t - z + y * halfAngleTangent) * math::sqrt((om0 * rayleighRange) / phase.focal))
                                         / math::pow(phase.envelope, float_pulse(1.5));

                return result.real() / VELOCITY_SCALE;
            }

            HOST_DEVICE_INLINE TiltWaveMagneticField::float_pulse TiltWaveMagneticField::calcTILTWAVEBx(vec3_64 const& pos, scalar_64 const time) const
            {
                return -calcTILTWAVEBy(pos, time);
            }

            HOST_DEVICE_INLINE TiltWaveMagneticField::float_pulse TiltWaveMagneticField::calcTILTWAVEBz_polYZ(vec3_64 const& pos, scalar_64 const time) const
            {
                using complex_pulse = alpaka::Complex<float_pulse>;
                using complex_double = alpaka::Complex<scalar_64>;
                scalar_64 const VELOCITY_SCALE = sim.si.getLightVelocity();
                scalar_64 const STEP_TIME_SI = SI::TIME_STEP_SI;
                scalar_64 const STEP_LENGTH_SI = STEP_TIME_SI * VELOCITY_SCALE;

                detail::PulseFrame const frame
                    = detail::makePulseFrame(*this, pos, time, VELOCITY_SCALE, STEP_TIME_SI, STEP_LENGTH_SI);
                auto const doubleTilt = frame.doubleTilt;
                auto const speedCode = frame.speedCode;
                auto const om0 = frame.om0;
                auto const temporalWidth = frame.temporalWidth;
                auto const rayleighRange = frame.rayleighRange;
                auto const wy = frame.wy;
                auto const k = frame.k;
                auto const x = frame.x;
                auto const y = frame.y;
                auto const z = frame.z;
                auto const sinDouble = frame.sinDouble;
                auto const cosDouble = frame.cosDouble;
                float_pulse const sinTilt = math::sin(doubleTilt / float_pulse(2.0));
                float_pulse const cosTilt = math::cos(doubleTilt / float_pulse(2.0));
                float_pulse const halfAngleTangent = math::tan(doubleTilt / float_pulse(2.0));

                complex_pulse const subExpr1 = complex_pulse(0, -1) * speedCode * om0 * temporalWidth * temporalWidth
                                           - y * cosDouble / cosTilt / cosTilt * halfAngleTangent
                                           - float_pulse(2.0) * z * halfAngleTangent * halfAngleTangent;
                complex_pulse const subExpr2 = complex_pulse(0, 1) * rayleighRange - y * cosDouble - z * sinDouble;

                complex_pulse const subExpr3
                    = detail::bzPolYZPhaseSum(frame, sinTilt, cosTilt, halfAngleTangent)
                      * complex_pulse(scalar_64(1.0) / complex_double(float_pulse(2.0) * speedCode * wy * wy * subExpr2 * subExpr1));

                complex_pulse const subExpr4 = (speedCode * om0
                                            * (speedCode * om0 * temporalWidth * temporalWidth
                                               - complex_pulse(0, 8) * y * math::tan(float_pulse(PI) / float_pulse(2.0) - doubleTilt)
                                                     / sinDouble / sinDouble * sinTilt * sinTilt * sinTilt * sinTilt
                                               - complex_pulse(0, 2) * z * halfAngleTangent * halfAngleTangent))
                                           / rayleighRange;

                complex_pulse const result = float_pulse(phiSign) * float_pulse(-1.0)
                                         * (speedCode * math::exp(subExpr3) * k * temporalWidth * x
                                            * math::pow(subExpr2, float_pulse(-1.5)) / math::sqrt(subExpr4));

                return result.real() / VELOCITY_SCALE;
            }

        }
    }
}
