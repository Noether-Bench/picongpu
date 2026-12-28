

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/ionizerModels/param.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"
#include "plasmasim/traits/attribute/IonLevelTrait.hpp"

#include <acclib/algorithms/math/precision/FloatingPointQueries.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            struct AlgorithmAverageCharge
            {
                template<typename ParticleRef>
                HOST_DEVICE_INLINE static constexpr scalar_64 protonCountOf()
                {
                    return plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                }

                template<typename ParticleRef>
                HOST_DEVICE_INLINE static constexpr scalar_64 nucleonCountOf()
                {
                    constexpr scalar_64 neutronsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::neutronCount;
                    return neutronsPerAtom + protonCountOf<ParticleRef>();
                }

                struct ScreeningFit
                {
                    scalar_64 A;
                    scalar_64 B;
                    scalar_64 C;
                };

                HOST_DEVICE_INLINE static ScreeningFit screeningFitAt(scalar_64 const T_0)
                {
                    scalar_64 const T_F = T_0 / (scalar_64(1.) + T_0);

                    constexpr scalar_64 FITA2_temp = screeningFitConstants::FITA2;
                    constexpr scalar_64 FITA4_temp = screeningFitConstants::FITA4;

                    ScreeningFit fit;
                    fit.A = screeningFitConstants::FITA1 * math::pow(T_0, FITA2_temp)
                            + screeningFitConstants::FITA3 * math::pow(T_0, FITA4_temp);
                    fit.B = -math::exp(
                        screeningFitConstants::FITB0 + screeningFitConstants::FITB1 * T_F
                        + screeningFitConstants::FITB2 * acclib::math::constPow(T_F, static_cast<uint8_t>(7u)));
                    fit.C = screeningFitConstants::FITC1 * T_F + screeningFitConstants::FITC2;
                    return fit;
                }

                HOST_DEVICE_INLINE static scalar_64 reducedChargeParameter(scalar_64 const R, ScreeningFit const& fit)
                {
                    constexpr scalar_64 FITBeta_temp = screeningFitConstants::FitBeta;

                    scalar_64 const Q_1 = fit.A * math::pow(R, fit.B);
                    scalar_64 const Q = math::pow(math::pow(R, fit.C) + math::pow(Q_1, fit.C), scalar_64(1.) / fit.C);
                    return screeningFitConstants::FitAlpha * math::pow(Q, FITBeta_temp);
                }

                template<typename ParticleRef>
                HOST_DEVICE_INLINE scalar_X detailedBalanceAverageCharge(
                    ParticleRef& hostIon,
                    scalar_X const temperature,
                    scalar_X const matterDensity)
                {
                    constexpr scalar_64 protonsPerAtom = protonCountOf<ParticleRef>();
                    constexpr scalar_64 nucleonCount = nucleonCountOf<ParticleRef>();
                    constexpr scalar_64 invProtonTimesNucleons = scalar_64(1.) / (protonsPerAtom * nucleonCount);

                    scalar_64 const T_0 = temperature / math::pow(protonsPerAtom, scalar_64(4. / 3.));
                    scalar_64 const R = matterDensity * invProtonTimesNucleons;
                    scalar_64 const x = reducedChargeParameter(R, screeningFitAt(T_0));

                    return static_cast<scalar_X>(
                        protonsPerAtom * x / (scalar_64(1.) + x + math::sqrt(scalar_64(1.) + scalar_64(2.) * x)));
                }

                struct CellPlasmaState
                {
                    scalar_64 densitySi;
                    scalar_64 temperature;
                    scalar_64 matterDensity;
                };

                template<typename ParticleRef>
                HOST_DEVICE_INLINE static CellPlasmaState cellPlasmaState(
                    scalar_X const speciesDensity,
                    scalar_X const energyDensitySample)
                {
                    scalar_64 const codeToSiDensity
                        = static_cast<scalar_64>(particleFieldDerivation::projectedAttributes::CountPerVolume().getSiUnit()[0]);
                    scalar_64 const codeToSiEnergyDensity
                        = static_cast<scalar_64>(particleFieldDerivation::projectedAttributes::EnergyPerVolume().getSiUnit()[0]);
                    scalar_64 const codeToSiEnergy = codeToSiEnergyDensity / codeToSiDensity;
                    scalar_64 const meanKinEnergy = energyDensitySample / speciesDensity * codeToSiEnergy;
                    constexpr scalar_64 energyToTempScale = sim.si.conv().jouleToElectronVolt(1.0) * scalar_64(2. / 3.);

                    constexpr scalar_64 avogadroConstant = sim.si.getAvogadroNumber();
                    constexpr scalar_64 volumeUnitScale = 1.e6;
                    constexpr scalar_64 nucleonCount = nucleonCountOf<ParticleRef>();
                    scalar_64 const toMassDensityScale = codeToSiDensity * nucleonCount / avogadroConstant / volumeUnitScale;

                    CellPlasmaState state;
                    state.densitySi = speciesDensity * codeToSiDensity;
                    state.temperature = meanKinEnergy * energyToTempScale;
                    state.matterDensity = speciesDensity * toMassDensityScale;
                    return state;
                }

                HOST_DEVICE_INLINE static scalar_X sampledIonCharge(scalar_X const averageCharge, scalar_X const zeroOneSample)
                {
                    scalar_X intAverageCharge;
                    scalar_X const fracAverageCharge = acclib::math::modf(averageCharge, &intAverageCharge);
                    return intAverageCharge + scalar_X(1.0) * (zeroOneSample < fracAverageCharge);
                }

                template<typename ParticleRef>
                HOST_DEVICE_INLINE uint32_t operator()(
                    ParticleRef& hostIon,
                    scalar_X const speciesDensity,
                    scalar_X const energyDensitySample,
                    scalar_X zeroOneSample)
                {
                    constexpr scalar_X minDensityLimit = particles::ionizerModels::screeningFitConstants::LIMIT_LOW_DENSITY;
                    constexpr scalar_X minTemperatureLimit
                        = particles::ionizerModels::screeningFitConstants::LIMIT_LOW_TEMPERATURE_EV;
                    constexpr scalar_64 protonsPerAtom = protonCountOf<ParticleRef>();

                    CellPlasmaState const state = cellPlasmaState<ParticleRef>(speciesDensity, energyDensitySample);
                    if(!(state.densitySi >= minDensityLimit && state.temperature >= minTemperatureLimit))
                        return 0u;

                    scalar_64 const ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);
                    if(ionCharge >= protonsPerAtom)
                        return 0u;

                    scalar_X const averageCharge
                        = detailedBalanceAverageCharge(hostIon, state.temperature, state.matterDensity);
                    scalar_X const newOrbitalElectrons = protonsPerAtom - sampledIonCharge(averageCharge, zeroOneSample);
                    scalar_X const prevOrbitalElectrons = hostIon[heldElectrons_];

                    if(prevOrbitalElectrons > newOrbitalElectrons)
                        return static_cast<uint32_t>(prevOrbitalElectrons - newOrbitalElectrons);
                    return 0u;
                }
            };

        }
    }
}
