
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlUpdateSolver.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/EmFieldSolver/StaticFields_iface.hpp"
#include "plasmasim/fields/background/param.hpp"
#include "plasmasim/fields/smoothing/CurrentSmoother.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/GetPropertyTree.hpp>
#include <acclib/types.hpp>

#include <boost/mpl/size.hpp>

#include <cstdint>
#include <functional>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace subCycle
            {
                template<typename T_WrappedSolver, uint32_t T_numCycles>
                class SubCycleBase : public T_WrappedSolver
                {
                public:
                    static constexpr uint32_t numCycles = T_numCycles;

                    using Base = T_WrappedSolver;

                    SubCycleBase(TilingDesc const cellSetup) : Base(cellSetup)
                    {
                        ACCLIB_CASSERT_MSG(
                            SubCycle_field_solver_wrong_number_of_cycles____must_be_at_least_1,
                            numCycles >= 1);
                    }
                };
            }

            template<uint32_t T_numCycles>
            class SubCycleSolver<None, T_numCycles> : public subCycle::SubCycleBase<None, T_numCycles>
            {
            public:
                using Base = subCycle::SubCycleBase<None, T_numCycles>;

                SubCycleSolver(TilingDesc const cellSetup) : Base(cellSetup)
                {
                }
            };

            template<typename... TArgs, uint32_t T_numCycles>
            class SubCycleSolver<CURLSTEP<TArgs...>, T_numCycles>
                : public subCycle::SubCycleBase<CURLSTEP<TArgs...>, T_numCycles>
            {
            public:
                using Base = subCycle::SubCycleBase<CURLSTEP<TArgs...>, T_numCycles>;

                SubCycleSolver(TilingDesc const cellSetup) : Base(cellSetup)
                {
                    prevCurrentReady = false;
                    if(hasCurrent)
                    {
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                        auto const& jGridHandle = currentDensityField.getGridStorage();
                        prevCurrentStore = acclib::cloneOnDevice(jGridHandle.getDeviceStore());
                    }
                }

                void update_preCurrent(uint32_t const currentStep)
                {
                    this->preCurrentUpdate(static_cast<scalar_X>(currentStep));
                }

                template<uint32_t T_region>
                void accumulateCurrent(uint32_t const cycleIdx = 0u)
                {
                    if(!hasCurrent)
                        return;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());

                    if(!prevCurrentReady)
                        saveCurrentSnapshot(currentDensityField);


                    constexpr scalar_X fieldScale = -(1.0_X / sim.scaledUnits.getPermittivity()) * getTimeIncrement();
                    auto const alpha = static_cast<scalar_X>((cycleIdx + 0.5) / this->numCycles);
                    auto const prevWeight = (0.5_X - alpha) * fieldScale;
                    auto const currentWeight = (0.5_X + alpha) * fieldScale;
                    this->template accumulateCurrentImpl<T_region>(prevCurrentStore->getAccessor(), prevWeight);
                    this->template accumulateCurrentImpl<T_region>(currentDensityField.getDeviceView(), currentWeight);

                    if(cycleIdx == this->numCycles - 1)
                        saveCurrentSnapshot(currentDensityField);
                }

                void update_postCurrent(uint32_t const currentStep)
                {
                    this->postCurrentUpdate(static_cast<scalar_X>(currentStep));
                    for(uint32_t cycleIdx = 1; cycleIdx < this->numCycles; cycleIdx++)
                    {
                        auto const cycleTime
                            = static_cast<scalar_X>(currentStep) + static_cast<scalar_X>(cycleIdx) * getTimeIncrement();
                        this->preCurrentUpdate(cycleTime);
                        accumulateCurrent<type::INNER + type::OUTER>(cycleIdx);
                        this->postCurrentUpdate(cycleTime);
                    }
                }

            private:
                void saveCurrentSnapshot(CurrentField& currentDensityField)
                {
                    auto& jGridStore = currentDensityField.getGridStorage();
                    prevCurrentStore->uploadFrom(jGridStore.getDeviceStore());
                    prevCurrentReady = true;
                }

                using DeviceCurrentStore = CurrentField::Buffer::DeviceSideStore;

                std::unique_ptr<DeviceCurrentStore> prevCurrentStore;

                using CurrentFlaggedSpecies =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, current<>>::type;
                static constexpr auto hasCurrent
                    = (acclib::mp_size<CurrentFlaggedSpecies>::value > 0) || ExternalCurrentJ::activated;

                bool prevCurrentReady;
            };

            template<typename T_WrappedSolver, uint32_t T_numCycles, typename T_DeferTag>
            struct StepLimitChecker<SubCycleSolver<T_WrappedSolver, T_numCycles>, T_DeferTag> : StepLimitChecker<T_WrappedSolver, T_DeferTag>
            {
            };

            template<typename T_WrappedSolver, uint32_t T_numCycles>
            class FreqWavenumberRelation<SubCycleSolver<T_WrappedSolver, T_numCycles>>
                : public FreqWavenumberRelation<T_WrappedSolver>
            {
            public:
                FreqWavenumberRelation(scalar_64 const angFreq, vec3_64 const direction)
                    : FreqWavenumberRelation<T_WrappedSolver>(angFreq, direction)
                {
                }
            };

        }
    }

    namespace traits
    {
        template<typename T_WrappedSolver, uint32_t T_numCycles, typename T_GridQuantity>
        struct HaloOf<plasmasim::fields::emSchemes::SubCycleSolver<T_WrappedSolver, T_numCycles>, T_GridQuantity>
            : HaloOf<T_WrappedSolver, T_GridQuantity>
        {
        };
    }
}

namespace acclib
{
    namespace traits
    {
        template<typename T_WrappedSolver, uint32_t T_numCycles>
        struct SolverLabelTraits<plasmasim::fields::emSchemes::SubCycleSolver<T_WrappedSolver, T_numCycles>>
        {
            static PropertyTree get()
            {
                acclib::traits::PropertyTree propertyList = SolverLabelTraits<T_WrappedSolver>::get();
                propertyList["param"]
                    = std::string("SubCycleSolver with ") + std::to_string(T_numCycles) + " substeps per SIM time step";
                return propertyList;
            }
        };
    }
}
