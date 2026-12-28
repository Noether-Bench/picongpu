
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/interpolationAccessPolicy/FloorShiftPolicy.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/math/OdeStepper.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace radiationReactionPusher
    {
        template<class MomentumVelocity, class LorentzFactor>
        struct ParticleMover
        {
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 1>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 1>::type;

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const bFieldSampler,
                T_EFieldSampler const eFieldSampler,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const)
            {
                scalar_X const weighting = particle[weighting_];
                scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);
                scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);

                momentum::type mom = particle[momentum_];

                auto const bFieldScale = bFieldSampler(pos);
                auto const eFieldScale = eFieldSampler(pos);

                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type::value)
                    particle[fieldSampleB_] = bFieldScale;
                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type::value)
                    particle[fieldSampleE_] = eFieldScale;

                scalar_X const stepTime = sim.scaledUnits.getStepSize();
                StateVector const var = packState(pos, mom);

                RightHandSide<T_EFieldSampler, T_BFieldSampler> const derivativeFunctor(
                    ParticleCoefficients{mass, charge, weighting},
                    eFieldSampler,
                    bFieldSampler);

                StateVector stateNext = acclib::math::FourStageStepper()(derivativeFunctor, var, scalar_X(0.0), stepTime);

                unpackState(stateNext, pos, mom);
                particle[momentum_] = mom;
            }

        private:
            static constexpr uint32_t impulseDim = ComponentCountTrait<momentum::type>::value;
            using StateVector = acclib::math::Vector<plasmasim::scalar_X, spatialDims + impulseDim>;

            template<typename T_Location>
            HOST_DEVICE_INLINE static StateVector packState(T_Location const& pos, momentum::type const& mom)
            {
                StateVector var;
                for(uint32_t i = 0; i < plasmasim::spatialDims; ++i)
                    var[i] = pos[i];

                for(uint32_t i = 0; i < impulseDim; ++i)
                    var[spatialDims + i] = mom[i];
                return var;
            }

            template<typename T_Location>
            HOST_DEVICE_INLINE static void unpackState(StateVector const& state, T_Location& pos, momentum::type& mom)
            {
                for(uint32_t i = 0; i < plasmasim::spatialDims; ++i)
                    pos[i] = state[i];

                for(uint32_t i = 0; i < impulseDim; ++i)
                    mom[i] = state[spatialDims + i];
            }

            struct ParticleCoefficients
            {
                scalar_X mass;
                scalar_X charge;
                weighting::type macroWeight;
            };

        public:
            template<typename T_ElectricFunc, typename T_MagneticFunc>
            struct RightHandSide
            {
                using VariableType = StateVector;
                using ClockType = scalar_X;
                using ElectricFuncType = T_ElectricFunc;
                using MagneticFuncType = T_MagneticFunc;
                using LocationType = position_code::type;
                using ImpulseType = momentum::type;
                using KinematicMapType = MomentumVelocity;
                using LorentzFactorType = LorentzFactor;

                HOST_DEVICE_INLINE RightHandSide(
                    ParticleCoefficients const& coefficients,
                    ElectricFuncType electricSrc,
                    MagneticFuncType magneticSrc)
                    : electricFunc(electricSrc)
                    , magneticFunc(magneticSrc)
                    , mass(coefficients.mass)
                    , charge(coefficients.charge)
                    , weighting(coefficients.macroWeight)
                    , radiationPrefactor(reactionPrefactor(coefficients.mass, coefficients.charge))
                {
                }

                HOST_DEVICE_INLINE VariableType operator()(ClockType time, VariableType var) const
                {
                    LocationType interpolationLocation;
                    ImpulseType mom;
                    for(uint32_t i = 0; i < plasmasim::spatialDims; ++i)
                        interpolationLocation[i] = var[i];
                    for(uint32_t i = 0; i < impulseDim; ++i)
                        mom[i] = var[spatialDims + i];

                    auto electricField = electricFunc(
                        interpolationLocation,
                        plasmasim::particles::interpolationAccessPolicy::FloorShiftPolicy());
                    auto magneticField = magneticFunc(
                        interpolationLocation,
                        plasmasim::particles::interpolationAccessPolicy::FloorShiftPolicy());

                    KinematicMapType kinematicMap;
                    vec3_X const locationRate = kinematicMap(mom, mass);
                    vec3_X const impulseRate = momentumRate(electricField, magneticField, mom);

                    VariableType derivativeOut;
                    for(uint32_t i = 0; i < plasmasim::spatialDims; ++i)
                        derivativeOut[i] = locationRate[i] / sim.scaledUnits.getCellExtent()[i];

                    for(uint32_t i = 0; i < impulseDim; ++i)
                        derivativeOut[spatialDims + i] = impulseRate[i];

                    return derivativeOut;
                }

            private:
                HOST_DEVICE_INLINE static scalar_X reactionPrefactor(scalar_X const mass, scalar_X const charge)
                {
                    scalar_X const c = sim.scaledUnits.getLightVelocity();
                    scalar_X const c2 = c * c;
                    scalar_X const couplingSquared = charge * charge;
                    return 2. / 3. * couplingSquared * couplingSquared
                           / (4. * PI * sim.scaledUnits.getPermittivity() * mass * mass * c2 * c2);
                }

                template<typename T_EField, typename T_BField>
                HOST_DEVICE_INLINE vec3_X momentumRate(
                    T_EField const& electricField,
                    T_BField const& magneticField,
                    ImpulseType const& mom) const
                {
                    LorentzFactorType lorentzFactorMap;
                    scalar_X const c = sim.scaledUnits.getLightVelocity();
                    scalar_X const gamma = lorentzFactorMap(mom, mass);
                    scalar_X const impulseToBeta = 1.0 / (gamma * mass * c);

                    vec3_X const lorentzForce = electricField + impulseToBeta * c * acclib::math::cross(mom, magneticField);
                    scalar_X const electricDotBeta = acclib::math::dot(electricField, mom) * impulseToBeta;
                    vec3_X const radiationForce
                        = c
                              * (acclib::math::cross(electricField, magneticField)
                                 + c * impulseToBeta
                                       * acclib::math::cross(magneticField, acclib::math::cross(magneticField, mom)))
                          + impulseToBeta * electricField * acclib::math::dot(mom, electricField)
                          - gamma * gamma * impulseToBeta
                                * (mom * (acclib::math::dot(lorentzForce, lorentzForce) - electricDotBeta * electricDotBeta));

                    vec3_X const impulseRate = charge * lorentzForce + (radiationPrefactor / weighting) * radiationForce;
                    return impulseRate;
                }

                ElectricFuncType electricFunc;
                MagneticFuncType magneticFunc;
                scalar_X mass;
                scalar_X charge;
                scalar_X weighting;
                scalar_X radiationPrefactor;
            };

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "other");
                propertyList["param"] = "reduced Landau-Lifshitz mover via RK4 and "
                                    "classical farFieldEmission reaction, Marija Vranic (2015)";
                return propertyList;
            }
        };
    }
}
