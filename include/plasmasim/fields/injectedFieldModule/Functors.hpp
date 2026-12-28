
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/param.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPhaseSpeed.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            struct FunctorInjectedFieldConcept
            {
                HOST_INLINE FunctorInjectedFieldConcept(scalar_X currentStep, vec3_64 siFieldUnits);


                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const;

                template<uint32_t T_componentIdx>
                HOST_DEVICE_INLINE scalar_X fieldComponentAt(vecD_X const& gridPositionCells) const;
            };

            namespace detail
            {
                template<typename T, typename = void>
                struct OriginAlignZ
                {
                    static constexpr Origin value = Origin::Zero;
                };

                template<typename T>
                struct OriginAlignZ<T, decltype((void) T::FOCAL_ORIGIN_Z, void())>
                {
                    static constexpr Origin value = T::FOCAL_ORIGIN_Z;
                };

                template<typename T, typename = void>
                struct OriginAlignX
                {
                    static constexpr Origin value = Origin::Zero;
                };

                template<typename T>
                struct OriginAlignX<T, decltype((void) T::FOCAL_ORIGIN_X, void())>
                {
                    static constexpr Origin value = T::FOCAL_ORIGIN_X;
                };

                template<typename T, typename = void>
                struct OriginAlignY
                {
                    static constexpr Origin value = Origin::Zero;
                };

                template<typename T>
                struct OriginAlignY<T, decltype((void) T::FOCAL_ORIGIN_Y, void())>
                {
                    static constexpr Origin value = T::FOCAL_ORIGIN_Y;
                };


                template<typename T_ProfileSettings>
                class BaseFunctorElectric
                {
                public:
                    using Dimless = profiles::detail::ScaledProfileSettings<T_ProfileSettings>;

                    HOST_INLINE BaseFunctorElectric(scalar_X const currentStep, vec3_64 const siFieldUnits)
                        : origin(getProfileOrigin())
                        , focus(getFocusPoint())
                        , currentSimTime(currentStep * sim.scaledUnits.getStepSize())
                        , phaseSpeed(getPhaseSpeed())
                    {
                        verifyFieldUnits(siFieldUnits);
                    }

                    HOST_DEVICE_INLINE static vec3_X getPropagationDir()
                    {
                        return getPropagationAxis();
                    }


                    template<uint32_t T_spaceDim>
                    HOST_DEVICE_INLINE scalar_X getWavefrontTime(vecN_X<T_spaceDim> const& gridPositionCells) const
                    {
                        if constexpr(T_spaceDim == 2u)
                            return getWavefrontTime(toVolumePosition(gridPositionCells));
                        else
                        {
                            auto const offsetFromOrigin = getOffsetFrom(gridPositionCells, origin);
                            auto const distance = acclib::math::dot(offsetFromOrigin, getPropagationDir());
                            auto const arrivalDelay = distance / phaseSpeed + Dimless::ONSET_TIME_OFFSET;
                            return currentSimTime - arrivalDelay;
                        }
                    }


                    HOST_DEVICE_INLINE vec3_X getLinearBasisVec() const
                    {
                        return vec3_X(Dimless::POLARISATION_CODE_X, Dimless::POLARISATION_CODE_Y, Dimless::POLARISATION_CODE_Z);
                    }

                    HOST_DEVICE_INLINE vec3_X getCircularBasisVec1() const
                    {
                        return getLinearBasisVec() / math::sqrt(2.0_X);
                    }

                    HOST_DEVICE_INLINE vec3_X getCircularBasisVec2() const
                    {
                        auto const inPlaneBasis = getLinearBasisVec() / math::sqrt(2.0_X);
                        return acclib::math::cross(getPropagationAxis(), inPlaneBasis);
                    }

                    //! field of a circularly polarised pulse from its quadrature and in-phase amplitudes
                    HOST_DEVICE_INLINE vec3_X superposeCircularBasis(
                        scalar_X const quadratureAmplitude,
                        scalar_X const inPhaseAmplitude) const
                    {
                        return getCircularBasisVec1() * quadratureAmplitude + getCircularBasisVec2() * inPhaseAmplitude;
                    }


                    template<uint32_t T_spaceDim>
                    HOST_DEVICE_INLINE vec3_X getLocalCoords(vecN_X<T_spaceDim> const& gridPositionCells) const
                    {
                        if constexpr(T_spaceDim == 2u)
                            return getLocalCoords(toVolumePosition(gridPositionCells));
                        else
                        {
                            vec3_X const frame[3] = {getPropagationAxis(), getLinearBasisVec(), getCrossAxis()};
                            auto const offsetFromFocus = getOffsetFrom(gridPositionCells, focus);
                            vec3_X result;
                            for(uint32_t d = 0u; d < 3u; ++d)
                                result[d] = acclib::math::dot(offsetFromFocus, frame[d]);
                            return result;
                        }
                    }


                protected:
                    vec3_X const origin;

                    vec3_X const focus;

                    scalar_X const currentSimTime;

                    scalar_X const phaseSpeed;

                    HOST_INLINE static vec3_X getFocusPoint()
                    {
                        auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        auto const globalCellCount = gridPartition.getGlobalRegion().size;
                        constexpr bool centredAxis[3]
                            = {OriginAlignX<Dimless>::value == Origin::Center,
                               OriginAlignY<Dimless>::value == Origin::Center,
                               OriginAlignZ<Dimless>::value == Origin::Center && spatialDims == AXES3};
                        auto result = vec3_X(
                            Dimless::FOCAL_POINT_X,
                            Dimless::FOCAL_POINT_Y,
                            Dimless::FOCAL_POINT_Z);
                        auto const cellExtent = sim.scaledUnits.getCellExtent();
                        for(uint32_t axis = 0u; axis < spatialDims; ++axis)
                        {
                            if(centredAxis[axis])
                                result[axis] += static_cast<scalar_X>(globalCellCount[axis] / 2u) * cellExtent[axis];
                        }
                        return result;
                    }

                    HOST_INLINE static vec3_X getProfileOrigin()
                    {
                        auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        auto const globalCellCount = gridPartition.getGlobalRegion().size;
                        auto const direction = getPropagationDir();
                        auto const focus = getFocusPoint();
                        // axes the pulse does not cross leave no bound
                        scalar_X axisBounds[3];
                        for(uint32_t axis = 0u; axis < spatialDims; ++axis)
                        {
                            axisBounds[axis] = -std::numeric_limits<scalar_X>::infinity();
                            if(std::abs(direction[axis]) > std::numeric_limits<scalar_X>::epsilon())
                            {
                                auto const edges = getInjectionEdges(axis, globalCellCount);
                                axisBounds[axis] = std::min(
                                    (edges[0] - focus[axis]) / direction[axis],
                                    (edges[1] - focus[axis]) / direction[axis]);
                            }
                        }
                        auto originAlongDir = -std::numeric_limits<scalar_X>::infinity();
                        for(uint32_t axis = 0u; axis < spatialDims; ++axis)
                            originAlongDir = std::max(originAlongDir, axisBounds[axis]);
                        return focus + originAlongDir * direction;
                    }

                    //! lower and upper position, in units of length, of the injection surface along an axis
                    template<typename T_CellCount>
                    HOST_INLINE static vec2_X getInjectionEdges(uint32_t const axis, T_CellCount const& globalCellCount)
                    {
                        auto const lowerEdgePos
                            = (static_cast<scalar_X>(SURFACE_OFFSETS[axis][0]) + 0.75_X) * sim.scaledUnits.getCellExtent()[axis];
                        auto const upperEdgeCell = (SURFACE_OFFSETS[axis][1] > 0)
                                                        ? SURFACE_OFFSETS[axis][1]
                                                        : globalCellCount[axis] + SURFACE_OFFSETS[axis][1];
                        auto const upperEdgePos
                            = (static_cast<scalar_X>(upperEdgeCell) - 0.75_X) * sim.scaledUnits.getCellExtent()[axis];
                        return vec2_X{lowerEdgePos, upperEdgePos};
                    }

                    //! displacement, in units of length, of a cell position from a reference point
                    HOST_DEVICE_INLINE static auto getOffsetFrom(vec3_X const& gridPositionCells, vec3_X const& reference)
                    {
                        return gridPositionCells * sim.scaledUnits.getCellExtent() - reference;
                    }

                    //! position in the plane z = 0 of a 2D simulation
                    HOST_DEVICE_INLINE static vec3_X toVolumePosition(vec2_X const& gridPositionCells)
                    {
                        return vec3_X{gridPositionCells.x(), gridPositionCells.y(), 0.0_X};
                    }

                    HOST_DEVICE_INLINE static constexpr vec3_X getPropagationAxis()
                    {
                        return vec3_X(Dimless::HEADING_CODE_X, Dimless::HEADING_CODE_Y, Dimless::HEADING_CODE_Z);
                    }

                    HOST_DEVICE_INLINE static constexpr vec3_X getCrossAxis()
                    {
                        vec3_X const heading = getPropagationAxis();
                        vec3_X const polarisation(
                            Dimless::POLARISATION_CODE_X,
                            Dimless::POLARISATION_CODE_Y,
                            Dimless::POLARISATION_CODE_Z);
                        vec3_X result;
                        for(uint32_t d = 0u; d < 3u; ++d)
                        {
                            uint32_t const next = (d + 1u) % 3u;
                            uint32_t const prev = (d + 2u) % 3u;
                            result[d] = heading[next] * polarisation[prev] - heading[prev] * polarisation[next];
                        }
                        return result;
                    }


                    HOST_INLINE static scalar_X getPhaseSpeed()
                    {
                        static scalar_X cachedPhaseSpeed = traits::detail::wavePhaseSpeed<Dimless>();
                        return cachedPhaseSpeed;
                    }

                    HOST_INLINE static void verifyFieldUnits(vec3_64 const siFieldUnits)
                    {
                        for(uint32_t axis = 0; axis < 3; axis++)
                        {
                            constexpr double ulp = 4.0;
                            constexpr double eps = std::numeric_limits<double>::epsilon();
                            bool const unitMatchesSI
                                = (math::abs(siFieldUnits[axis] - sim.unit.eFieldScale()) <= eps * sim.unit.eFieldScale() * ulp);
                            if(!unitMatchesSI)
                            {
                                throw std::runtime_error(
                                    "Incident field BaseFunctorElectric created with wrong unit: expected "
                                    + std::to_string(sim.unit.eFieldScale()) + ", got " + std::to_string(siFieldUnits[axis]));
                            }
                        }
                    }
                };

                template<typename T_ProfileSettings>
                struct BaseFactorizedFunctorElectric : public BaseFunctorElectric<T_ProfileSettings>
                {
                    using Base = BaseFunctorElectric<T_ProfileSettings>;

                    HOST_INLINE BaseFactorizedFunctorElectric(scalar_X const currentStep, vec3_64 const siFieldUnits)
                        : Base(currentStep, siFieldUnits)
                    {
                    }

                    template<typename T_FactorizedFunctor>
                    HOST_DEVICE_INLINE vec3_X operator()(T_FactorizedFunctor const& functor, vecD_X const& gridPositionCells) const
                    {
                        auto const time = functor.getWavefrontTime(gridPositionCells);
                        auto const transverseProfile = functor.getTransverseProfile(gridPositionCells);
                        auto const amplitudeAt = [&](scalar_X const phaseLag)
                        { return functor.getTemporalProfile(time, phaseLag) * transverseProfile; };
                        auto const inPhaseAmplitude = amplitudeAt(0.0_X);
                        if(T_FactorizedFunctor::Dimless::PolarisationMode == PolarisationKind::Linear)
                            return functor.getLinearBasisVec() * inPhaseAmplitude;
                        else
                        {
                            auto const phaseAngle = acclib::math::Pi<scalar_X>::halfPi;
                            return functor.superposeCircularBasis(amplitudeAt(phaseAngle), inPhaseAmplitude);
                        }
                    }
                };

                template<typename T_TransversalGaussParam>
                struct BaseFactorizedTransversalGaussianFunctorElectric
                    : public BaseFactorizedFunctorElectric<T_TransversalGaussParam>
                {
                    using Base = BaseFactorizedFunctorElectric<T_TransversalGaussParam>;

                    using Dimless
                        = profiles::detail::ScaledTransversalGaussianSettings<T_TransversalGaussParam>;

                    HOST_INLINE BaseFactorizedTransversalGaussianFunctorElectric(
                        scalar_X const currentStep,
                        vec3_64 const siFieldUnits)
                        : Base(currentStep, siFieldUnits)
                    {
                    }

                    template<typename T_Callable>
                    HOST_DEVICE_INLINE vec3_X operator()(T_Callable const& functor, vecD_X const& gridPositionCells) const
                    {
                        return Base::operator()(functor, gridPositionCells);
                    }

                    HOST_DEVICE_INLINE scalar_X getTransverseProfile(vecD_X const& gridPositionCells) const
                    {
                        auto const r2 = acclib::math::euclideanNormSq(getWaistScaledOffset(this->getLocalCoords(gridPositionCells)));
                        return math::exp(-r2);
                    }

                private:
                    //! transverse offset in the focal plane, in units of the beam width along each axis
                    HOST_DEVICE_INLINE static vec3_X getWaistScaledOffset(vec3_X const& localPosition)
                    {
                        auto const w0 = vec3_X(1.0_X, Dimless::WAIST_AXIS_1, Dimless::WAIST_AXIS_2);
                        auto scaledOffset = vec3_X::create(0.0_X);
                        for(uint32_t axis = 1u; axis < 3u; ++axis)
                            scaledOffset[axis] = localPosition[axis] / w0[axis];
                        return scaledOffset;
                    }
                };

                template<typename T_FunctorInjectedElectric>
                class ApproximateInjectedMagnetic : public T_FunctorInjectedElectric
                {
                public:
                    using Base = T_FunctorInjectedElectric;

                    static constexpr scalar_64 unitConversionMagToElec = sim.unit.eFieldScale() / sim.unit.bFieldScale();

                    HOST_INLINE ApproximateInjectedMagnetic(scalar_X const currentStep, vec3_64 const siFieldUnits)
                        : Base(currentStep, siFieldUnits * unitConversionMagToElec)
                    {
                    }

                    HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                    {
                        auto const electricSample = Base::operator()(gridPositionCells);
                        return acclib::math::cross(Base::getPropagationDir(), electricSample) / sim.scaledUnits.getLightVelocity();
                    }
                };
            }
        }
    }
}
