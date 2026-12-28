
#include "plasmasim/particles/debyeScreening/Check.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/debyeScreening/Estimate.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/plugins/output/SpeciesChargeMassGetters.hpp"

#include <acclib/Environment.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/StaticNameOf.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>

namespace plasmasim::particles::debyeScreening
{
    namespace detail
    {
        template<typename T_ParticleGroup>
        HOST_INLINE bool matchesElectron()
        {
            using PageType = typename T_ParticleGroup::PageType;
            auto const charge = plugins::output::ChargeRatioOrZero<PageType>{}();
            auto const relativeCharge = charge / sim.scaledUnits.getElementaryCharge();
            auto const mass = plugins::output::MassRatioOrZero<PageType>{}();
            auto const relativeMass = mass / sim.scaledUnits.getLeptonMass();
            auto const tolerance = 0.001_X;
            return (std::abs(relativeCharge - 1.0_X) < tolerance) && (std::abs(relativeMass - 1.0_X) < tolerance);
        }

        struct Counter
        {
            static std::uint32_t& value()
            {
                static uint32_t counter = 0u;
                return counter;
            }
        };

        template<typename T_ParticleGroup>
        struct ElectronLikeTally : public Counter
        {
            void operator()() const
            {
                if(matchesElectron<T_ParticleGroup>())
                    Counter::value()++;
            }
        };

        template<typename T_SpeciesTypes>
        HOST_INLINE std::uint32_t tallyElectronLike()
        {
            Counter::value() = 0u;
            meta::IndexSweep<T_SpeciesTypes, ElectronLikeTally<boost::mpl::_1>> count;
            count();
            return Counter::value();
        }

        template<typename T_ParticleGroup>
        struct ValidateDebyeLength
        {
            HOST_INLINE void operator()(TilingDesc const cellSetup, bool isLogRank) const
            {
                if(!matchesElectron<T_ParticleGroup>())
                    return;
                uint32_t const minMacroparticlesPerTileCell = 10u;
                auto estimate = reduceGlobalDebyeLength<T_ParticleGroup>(cellSetup, minMacroparticlesPerTileCell);
                if(!isLogRank)
                    return;

                auto const name = acclib::traits::NameStringOf_t<T_ParticleGroup>::str();
                log<codeLog::MODEL_EVENTS>("Resolving Debye length for species \"%1%\"?") % name;

                if(estimate.numUsedTileCells)
                {
                    auto const tempInKeV = estimate.accumTempKeV / estimate.accumWeighting;
                    auto const debyeScreening = estimate.accumDebyeLength / estimate.accumWeighting;
                    auto largestCellEdge = sim.scaledUnits.getCellExtent()[0];
                    for(uint32_t d = 1; d < spatialDims; d++)
                        largestCellEdge = std::max(largestCellEdge, sim.scaledUnits.getCellExtent()[d]);
                    auto const debyeLengthInCells = debyeScreening / largestCellEdge;
                    auto const debyeLengthPhysical = debyeScreening * sim.unit.length();
                    log<codeLog::MODEL_EVENTS>("Estimate used momentum variance in %1% supercells with at least %2% "
                                         "macroparticles each")
                        % estimate.numUsedTileCells % minMacroparticlesPerTileCell;
                    auto const percentFailingTileCells = 100.0f * static_cast<float>(estimate.numFailingTileCells)
                                                        / static_cast<float>(estimate.numUsedTileCells);
                    log<codeLog::MODEL_EVENTS>("%1% (%2% %3%) supercells had local Debye length estimate not resolved"
                                         " by a single cell")
                        % estimate.numFailingTileCells % percentFailingTileCells % "%";
                    log<codeLog::MODEL_EVENTS>("Estimated weighted average temperature %1% keV and corresponding "
                                         "Debye length %2% m.\n"
                                         "   The grid has %3% cells per average Debye length")
                        % tempInKeV % debyeLengthPhysical % debyeLengthInCells;
                }
                else
                    log<codeLog::MODEL_EVENTS>("Check skipped due to no supercells with at least %1% macroparticles")
                        % minMacroparticlesPerTileCell;
            }
        };

    }

    void check(TilingDesc const cellSetup)
    {
        bool isLogRank = (Environment<spatialDims>::get().DomainDecomposer().getRankInWorld() == 0);

        using AllCurrentSpecies =
            typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, current<>>::type;
        auto const electronLikeCount = detail::tallyElectronLike<AllCurrentSpecies>();

        if(electronLikeCount == 0)
        {
            if(isLogRank)
                log<codeLog::MODEL_EVENTS>("Debye length resolution check skipped due to no electron species found\n");
        }
        else if (!(electronLikeCount > 1)) {
            meta::IndexSweep<AllCurrentSpecies, detail::ValidateDebyeLength<boost::mpl::_1>> validateDebyeLength;
            validateDebyeLength(cellSetup, isLogRank);
        } else {
            if(isLogRank)
                log<codeLog::MODEL_EVENTS>(
                    "Debye length resolution check skipped due to multiple electron-like species found\n");
        }
    }
}
