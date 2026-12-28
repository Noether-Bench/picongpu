

#include "plasmasim/simulation/stage/ParticleDepositStage.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/CurrentDeposit_kernel.hpp"
#include "plasmasim/fields/depositionScheme/Depositor.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/type/Region.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            namespace detail
            {
                template<typename T_SpeciesArg, typename T_Region>
                struct ParticleDepositStage
                {
                    using ResolvedSpecies = T_SpeciesArg;
                    using PageType = typename ResolvedSpecies::PageType;

                    HOST_INLINE void operator()(uint32_t const currentStep, CurrentField& currentDensityField, acclib::DatasetRegistry& dc) const
                    {
                        auto species = dc.get<ResolvedSpecies>(PageType::getName());

                        constexpr auto dz
                            = (spatialDims == 3) ? sim.scaledUnits.getCellExtent().z() : std::numeric_limits<scalar_X>::infinity();
                        constexpr auto minCellExtent
                            = std::min({sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), dz});
                        ACCLIB_CASSERT_MSG(
                            Deposit_courant_limit_exceeded_check_timestep_param,
                            (sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getStepSize() / minCellExtent <= 1.0)
                                && sizeof(ResolvedSpecies*) != 0);

                        using PageType = typename ResolvedSpecies::PageType;
                        using ParticleFluxMethod = typename acclib::traits::AliasUnwrap<
                            typename acclib::traits::FlagTypeLookup<PageType, current<>>::type>::type;

                        using PageSolver = currentDeposit::
                            PageCurrentSolver<ParticleFluxMethod, MomentumVelocity, TilingDesc::TileCellSize>;

                        using BlockRegion = TileDescription<
                            typename TilingDesc::TileCellSize,
                            typename plasmasim::traits::HaloOf<ParticleFluxMethod>::LowerHalo,
                            typename plasmasim::traits::HaloOf<ParticleFluxMethod>::UpperHalo>;

                        using Strategy = currentDeposit::traits::SelectStrategy_t<PageSolver>;

                        auto const currentKernel = currentDeposit::KernelDepositCurrent<BlockRegion>{};

                        typename ResolvedSpecies::ParticleSpeciesBoxType speciesDeviceBox = species->getDevicePtclBox();
                        CurrentField::FieldViewType currentBox = currentDensityField.getGridStorage().getDeviceStore().getAccessor();
                        PageSolver solver(sim.scaledUnits.getStepSize());

                        auto const lineDeposit = currentDeposit::Depositor<Strategy>{};
                        lineDeposit.template execute<T_Region::value>(
                            species->cellDescriptor(),
                            currentKernel,
                            solver,
                            currentBox,
                            speciesDeviceBox);
                    }
                };
            }

            void ParticleDepositStage::operator()(uint32_t const step) const
            {
                using namespace acclib;
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                using CurrentFlaggedSpecies =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, current<>>::type;
                meta::IndexSweep<
                    CurrentFlaggedSpecies,
                    detail::ParticleDepositStage<boost::mpl::_1, acclib::mp_int<type::INNER + type::OUTER>>>
                    forEachDepositSpecies;
                forEachDepositSpecies(step, currentDensityField, dc);
            }
        }
    }
}
