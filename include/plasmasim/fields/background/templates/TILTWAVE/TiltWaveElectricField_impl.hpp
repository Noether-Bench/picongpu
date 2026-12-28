

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/TiltWaveElectricField.hpp"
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
                //! place the sample positions of a T_spaceDim simulation into the 3D pulse coordinates
                template<unsigned T_spaceDim>
                HOST_DEVICE_INLINE acclib::math::Vector<vec3_64, fieldComponentCount> toVolumePositions(
                    TiltWaveElectricField::SamplePositions const& samplePos_SI)
                {
                    //! a 2D simulation spans the (y, z) plane of the pulse
                    constexpr uint32_t firstAxis = (T_spaceDim == AXES3) ? 0u : 1u;
                    constexpr uint32_t numAxes = (T_spaceDim == AXES3) ? spatialDims : AXES2;

                    using PosBatch = acclib::math::Vector<vec3_64, fieldComponentCount>;
                    PosBatch pos(PosBatch::create(vec3_64::create(0.0)));
                    for(uint32_t k = 0; k < fieldComponentCount; ++k)
                    {
                        for(uint32_t i = 0; i < numAxes; ++i)
                            pos[k][i + firstAxis] = samplePos_SI[k][i];
                    }
                    return pos;
                }

                //! tilted pulse parameters in normalized code units
                struct TiltedPulseShape
                {
                    TiltWaveElectricField::float_pulse speedCode;
                    TiltWaveElectricField::float_pulse om0;
                    TiltWaveElectricField::float_pulse temporalWidth;
                    TiltWaveElectricField::float_pulse rayleighRange;
                    TiltWaveElectricField::float_pulse wy;
                    TiltWaveElectricField::float_pulse k;
                    TiltWaveElectricField::float_pulse sinDouble;
                    TiltWaveElectricField::float_pulse cosDouble;
                    TiltWaveElectricField::float_pulse sinTilt;
                    TiltWaveElectricField::float_pulse cosTilt;
                    TiltWaveElectricField::float_pulse halfAngleTangent;
                    TiltWaveElectricField::float_pulse cotDouble;
                };

                HOST_DEVICE_INLINE TiltedPulseShape makeTiltedPulseShape(
                    TiltWaveElectricField const& field,
                    scalar_64 const VELOCITY_SCALE,
                    scalar_64 const STEP_TIME_SI,
                    scalar_64 const STEP_LENGTH_SI)
                {
                    using float_pulse = TiltWaveElectricField::float_pulse;

                    auto const velRatio = float_pulse(field.vel_ratio);
                    auto const absFrontAngle = float_pulse(math::abs(field.phi));
                    float_pulse const tiltAngle
                        = math::atan2(float_pulse(1.0) - velRatio * math::cos(absFrontAngle), velRatio * math::sin(absFrontAngle));
                    float_pulse const doubleTilt = float_pulse(2.0) * tiltAngle;
                    float_pulse const halfTilt = doubleTilt / float_pulse(2.0);

                    auto const speedCode = float_pulse(sim.si.getLightVelocity() / VELOCITY_SCALE);
                    auto const codeWavelength = float_pulse(field.carrier_wavelength_SI / STEP_LENGTH_SI);
                    auto const w0 = float_pulse(field.waist_x_SI / STEP_LENGTH_SI);

                    TiltedPulseShape shape;
                    shape.speedCode = speedCode;
                    shape.om0 = float_pulse(2.0 * PI * speedCode / codeWavelength);
                    shape.temporalWidth = float_pulse(field.pulse_duration_SI * 2.0 / STEP_TIME_SI);
                    shape.rayleighRange = float_pulse(PI * w0 * w0 / codeWavelength);
                    shape.wy = float_pulse(field.waist_y_SI / STEP_LENGTH_SI);
                    shape.k = float_pulse(2.0 * PI / codeWavelength);
                    shape.sinDouble = math::sin(doubleTilt);
                    shape.cosDouble = math::cos(doubleTilt);
                    shape.sinTilt = math::sin(halfTilt);
                    shape.cosTilt = math::cos(halfTilt);
                    shape.halfAngleTangent = math::tan(halfTilt);
                    shape.cotDouble = math::tan(float_pulse(PI / 2.0) - doubleTilt);
                    return shape;
                }

                //! complex exponent of the pulse at (x, y, z, t), before the division by the focal terms
                HOST_DEVICE_INLINE auto tiltedPulseExponent(
                    TiltedPulseShape const& shape,
                    TiltWaveElectricField::float_pulse const x,
                    TiltWaveElectricField::float_pulse const y,
                    TiltWaveElectricField::float_pulse const z,
                    TiltWaveElectricField::float_pulse const t)
                {
                    using float_pulse = TiltWaveElectricField::float_pulse;
                    using complex_pulse = alpaka::Complex<float_pulse>;

                    auto const speedCode = shape.speedCode;
                    auto const om0 = shape.om0;
                    auto const temporalWidth = shape.temporalWidth;
                    auto const rayleighRange = shape.rayleighRange;
                    auto const wy = shape.wy;
                    auto const k = shape.k;
                    auto const sinDouble = shape.sinDouble;
                    auto const cosDouble = shape.cosDouble;
                    auto const sinTilt = shape.sinTilt;
                    auto const cosTilt = shape.cosTilt;
                    auto const halfAngleTangent = shape.halfAngleTangent;
                    auto const cotDouble = shape.cotDouble;

                    return (-(speedCode * speedCode * k * om0 * temporalWidth * temporalWidth * wy * wy * x * x)
                           - float_pulse(2.0) * speedCode * speedCode * om0 * t * t * wy * wy * rayleighRange
                           + complex_pulse(0, 2) * speedCode * speedCode * om0 * om0 * t * temporalWidth * temporalWidth * wy * wy * rayleighRange
                           - float_pulse(2.0) * speedCode * speedCode * om0 * temporalWidth * temporalWidth * y * y * rayleighRange
                           + float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange
                           - complex_pulse(0, 2) * speedCode * om0 * om0 * temporalWidth * temporalWidth * wy * wy * z * rayleighRange
                           - float_pulse(2.0) * om0 * wy * wy * z * z * rayleighRange
                           - complex_pulse(0, 8) * om0 * wy * wy * y * (speedCode * t - z) * z * sinTilt * sinTilt
                           + complex_pulse(0, 8) / sinDouble
                                 * (+float_pulse(2.0) * z * z
                                        * (speedCode * om0 * t * wy * wy + complex_pulse(0, 1) * speedCode * y * y
                                           - om0 * wy * wy * z)
                                    + y
                                          * (+speedCode * k * wy * wy * x * x
                                             - complex_pulse(0, 2) * speedCode * om0 * t * wy * wy * rayleighRange
                                             + float_pulse(2.0) * speedCode * y * y * rayleighRange
                                             + complex_pulse(0, 2) * om0 * wy * wy * z * rayleighRange)
                                          * cotDouble / sinDouble)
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
                                 * (+speedCode * om0 * t * wy * wy + complex_pulse(0, 1) * speedCode * y * y - om0 * wy * wy * z)
                                 * cosDouble * cosDouble / cosTilt / cosTilt * halfAngleTangent
                           + complex_pulse(0, 2) * speedCode * k * wy * wy * x * x * z * halfAngleTangent * halfAngleTangent
                           - float_pulse(2.0) * om0 * wy * wy * y * y * rayleighRange * halfAngleTangent * halfAngleTangent
                           + float_pulse(4.0) * speedCode * om0 * t * wy * wy * z * rayleighRange * halfAngleTangent * halfAngleTangent
                           + complex_pulse(0, 4) * speedCode * y * y * z * rayleighRange * halfAngleTangent * halfAngleTangent
                           - float_pulse(4.0) * om0 * wy * wy * z * z * rayleighRange * halfAngleTangent * halfAngleTangent
                           - complex_pulse(0, 2) * om0 * wy * wy * y * y * z * sinDouble * halfAngleTangent * halfAngleTangent
                           - float_pulse(2.0) * y * cosDouble
                                 * (+om0
                                        * (+speedCode * speedCode
                                               * (complex_pulse(0, 1) * t * t * wy * wy + om0 * t * temporalWidth * temporalWidth * wy * wy
                                                  + complex_pulse(0, 1) * temporalWidth * temporalWidth * y * y)
                                           - speedCode * (complex_pulse(0, 2) * t + om0 * temporalWidth * temporalWidth) * wy * wy * z
                                           + complex_pulse(0, 1) * wy * wy * z * z)
                                    + complex_pulse(0, 2) * om0 * wy * wy * y * (speedCode * t - z) * halfAngleTangent
                                    + complex_pulse(0, 1) * halfAngleTangent * halfAngleTangent
                                          * (complex_pulse(0, -4) * speedCode * y * y * z
                                             + om0 * wy * wy * (y * y - float_pulse(4.0) * (speedCode * t - z) * z)))
                           );
                }
            }

            HOST_INLINE
            TiltWaveElectricField::TiltWaveElectricField(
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
                , initialTimeShift(0.0)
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
            HOST_DEVICE_INLINE vec3_X TiltWaveElectricField::getTILTWAVEEfield_Normalized(
                SamplePositions const& elecSamplePos_SI,
                scalar_64 const time) const
            {
                //! the pulse is polarized along x in 3D and along z, normal to the 2D plane, otherwise
                constexpr uint32_t polAxis = (T_spaceDim == AXES3) ? 0u : 2u;

                auto const volumePos = detail::toVolumePositions<T_spaceDim>(elecSamplePos_SI);

                vec3_X field = vec3_X::create(scalar_X(0.));
                field[polAxis] = scalar_X(calcTILTWAVEEx(volumePos[polAxis], time));
                return field;
            }

            template<unsigned T_spaceDim>
            HOST_DEVICE_INLINE vec3_X TiltWaveElectricField::getTILTWAVEEfield_Normalized_Ey(
                SamplePositions const& elecSamplePos_SI,
                scalar_64 const time) const
            {
                //! in-plane axis normal to y: z in 3D, x in 2D
                constexpr uint32_t acrossAxis = (T_spaceDim == AXES3) ? 2u : 0u;

                auto const volumePos = detail::toVolumePositions<T_spaceDim>(elecSamplePos_SI);

                scalar_64 const EyAtY = calcTILTWAVEEy(volumePos[1], time);
                scalar_64 const EyAcross = calcTILTWAVEEy(volumePos[acrossAxis], time);

                vec3_X field = vec3_X::create(scalar_X(0.0));
                field[1] = scalar_X(-math::sin(+phi) * EyAtY);
                field[acrossAxis] = scalar_X(-math::cos(+phi) * EyAcross);
                return field;
            }

            HOST_DEVICE_INLINE vec3_X TiltWaveElectricField::polarizedField(
                SamplePositions const& elecSamplePos_SI,
                scalar_64 const time) const
            {
                if(pol == POLARIZED_YZ)
                    return getTILTWAVEEfield_Normalized_Ey<spatialDims>(elecSamplePos_SI, time);
                return getTILTWAVEEfield_Normalized<spatialDims>(elecSamplePos_SI, time);
            }

            HOST_DEVICE_INLINE vec3_X TiltWaveElectricField::operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
            {
                traits::FieldStagger<fields::StaggeredCell, ElectricField> const eStagger;
                SamplePositions const elecSamplePos_SI = detail::computeSamplePos_SI(
                    tileCellCoord,
                    eStagger(),
                    detail::PulseGeometry{halfGlobalSize, meters_per_code_length, focal_pos_SI, phi});

                return polarizedField(elecSamplePos_SI, scalar_64(currentStep) * dt - initialTimeShift);
            }

            HOST_DEVICE_INLINE TiltWaveElectricField::float_pulse TiltWaveElectricField::calcTILTWAVEEx(vec3_64 const& pos, scalar_64 const time) const
            {
                using complex_pulse = alpaka::Complex<float_pulse>;
                using complex_double = alpaka::Complex<scalar_64>;
                scalar_64 const VELOCITY_SCALE = sim.si.getLightVelocity();
                scalar_64 const STEP_TIME_SI = sim.si.getStepSize();
                scalar_64 const STEP_LENGTH_SI = STEP_TIME_SI * VELOCITY_SCALE;

                detail::TiltedPulseShape const shape
                    = detail::makeTiltedPulseShape(*this, VELOCITY_SCALE, STEP_TIME_SI, STEP_LENGTH_SI);

                auto const x = float_pulse(phiSign * pos.x() / STEP_LENGTH_SI);
                auto const y = float_pulse(phiSign * pos.y() / STEP_LENGTH_SI);
                auto const z = float_pulse(pos.z() / STEP_LENGTH_SI);
                auto const t = float_pulse(time / STEP_TIME_SI);

                complex_pulse const subExpr1 = complex_pulse(0, 1) * shape.rayleighRange - y * shape.cosDouble - z * shape.sinDouble;
                complex_pulse const subExpr2 = complex_pulse(0, -1) * shape.speedCode * shape.om0 * shape.temporalWidth * shape.temporalWidth
                                           - y * shape.cosDouble / shape.cosTilt / shape.cosTilt * shape.halfAngleTangent
                                           - float_pulse(2.0) * z * shape.halfAngleTangent * shape.halfAngleTangent;

                complex_pulse const subExpr4 = detail::tiltedPulseExponent(shape, x, y, z, t)
                                           * complex_pulse(scalar_64(1.0) / complex_double(float_pulse(2.0) * shape.speedCode * shape.wy * shape.wy * subExpr1 * subExpr2));

                complex_pulse const subExpr5 = shape.speedCode * shape.om0 * shape.temporalWidth * shape.temporalWidth
                                           - complex_pulse(0, 8) * y * shape.cotDouble / shape.sinDouble / shape.sinDouble
                                                 * shape.sinTilt * shape.sinTilt * shape.sinTilt * shape.sinTilt
                                           - complex_pulse(0, 2) * z * shape.halfAngleTangent * shape.halfAngleTangent;
                complex_pulse const result
                    = (math::exp(subExpr4) * shape.temporalWidth * math::sqrt((shape.speedCode * shape.om0 * shape.rayleighRange) / subExpr1))
                      / math::sqrt(subExpr5);
                return result.real();
            }

            HOST_DEVICE_INLINE TiltWaveElectricField::float_pulse TiltWaveElectricField::calcTILTWAVEEy(vec3_64 const& pos, scalar_64 const time) const
            {
                return calcTILTWAVEEx(pos, time);
            }

        }
    }
}
