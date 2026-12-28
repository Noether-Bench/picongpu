
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/ParticleFill_kernel.hpp"
#include "plasmasim/particles/densityModels/IDensityProfile_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"

#include <acclib/Environment.hpp>
#include <acclib/meta/conversion/PointerEntry.hpp>
#include <acclib/particles/IdAllocator.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>
#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <boost/mpl/apply.hpp>

namespace plasmasim
{
    namespace particles
    {
        template<typename T_DensityModel, typename T_PositionProvider, typename T_SpeciesArg = boost::mpl::_1>
        struct SpeciesDensityInit
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;


            using UserDensityProfile = typename boost::mpl::apply1<T_DensityModel, ResolvedSpecies>::type;
            using DensityProfileEvaluator = speciesProfiles::IDensityProfile<UserDensityProfile>;

            using UserPositionProvider = typename boost::mpl::apply1<T_PositionProvider, ResolvedSpecies>::type;
            using PositionProvider = manipulators::OneInputInterface<UserPositionProvider>;

            HOST_INLINE void operator()(uint32_t const currentStep)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto speciesHandle = dc.get<ResolvedSpecies>(PageType::getName());
                auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                DensityProfileEvaluator densityGenerator(currentStep, globalIdSource->getDeviceCounter());
                PositionProvider placementFunctor(currentStep, globalIdSource->getDeviceCounter());

                log<codeLog::RUN_STATE>("initialize speciesDensity profile for species %1%") % PageType::getName();

                uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                NdVector<spatialDims> localVoxelExtent = gridPartition.getLocalRegion().size;
                NdVector<spatialDims> globalVoxelOffset = gridPartition.getLocalRegion().offset;
                globalVoxelOffset.y() += slideCount * localVoxelExtent.y();

                auto const tiler = makeAreaTiler<INNER + OUTER>(speciesHandle->cellDescriptor());
                ACCLIB_LOCKSTEP_KERNEL(ParticleFillKernel<std::decay_t<decltype(*speciesHandle)>>{})
                    .config(tiler.launchGridExtent(), TileCellSize{})(
                        densityGenerator,
                        placementFunctor,
                        globalVoxelOffset,
                        speciesHandle->getPtclBuffer().getDeviceStoreView(),
                        globalIdSource->getDeviceCounter(),
                        tiler);

                speciesHandle->compactAllHoles();
            }
        };

        template<
            typename T_Modifier,
            typename T_SourceSpeciesType,
            typename T_TargetSpeciesType = boost::mpl::_1,
            typename T_SourceFilter = filter::All>
        struct ModifyDerive
        {
            using TargetSpeciesType = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_TargetSpeciesType>;
            using TargetPageType = typename TargetSpeciesType::PageType;
            using SourceSpeciesType = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SourceSpeciesType>;
            using SourcePageType = typename SourceSpeciesType::PageType;

            using TargetModifier = typename boost::mpl::apply1<T_Modifier, TargetSpeciesType>::type;

            using SourceFilter = typename boost::mpl::apply1<T_SourceFilter, SourceSpeciesType>::type;

            using FilteredModifier = manipulators::IPairwiseOp<TargetModifier>;
            using SourceFilterInterface = filter::OneInputInterface<SourceFilter>;

            HOST_INLINE void operator()(uint32_t const currentStep)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto speciesHandle = dc.get<TargetSpeciesType>(TargetPageType::getName());
                auto sourceSpeciesHandle = dc.get<SourceSpeciesType>(SourcePageType::getName());
                auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                FilteredModifier filteredModifier(currentStep, globalIdSource->getDeviceCounter());
                SourceFilterInterface sourceFilter(currentStep, globalIdSource->getDeviceCounter());

                speciesHandle->deviceCloneFrom(*sourceSpeciesHandle, filteredModifier, sourceFilter);
            }
        };

        template<
            typename T_SourceSpeciesType,
            typename T_TargetSpeciesType = boost::mpl::_1,
            typename T_Predicate = filter::All>
        struct Derive : ModifyDerive<manipulators::generic::None, T_SourceSpeciesType, T_TargetSpeciesType, T_Predicate>
        {
        };

        template<typename T_SpeciesArg = boost::mpl::_1>
        struct CompactAllGaps
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            HOST_INLINE void operator()(uint32_t const currentStep)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto speciesHandle = dc.get<ResolvedSpecies>(PageType::getName());
                speciesHandle->compactAllHoles();
            }
        };

        namespace detail
        {
            template<uint32_t T_stepNumber, typename T_Callable, typename T_Relation>
            struct RunIfStep
            {
                HOST_INLINE void operator()(uint32_t const currentStep)
                {
                    if(T_Relation{}(currentStep, T_stepNumber))
                        T_Callable{}(currentStep);
                }
            };
        }


        template<uint32_t T_stepNumber, typename T_Callable>
        using RunIfStepEq = detail::RunIfStep<T_stepNumber, T_Callable, std::equal_to<uint32_t>>;

        template<uint32_t T_stepNumber, typename T_Callable>
        using RunIfStepGt = detail::RunIfStep<T_stepNumber, T_Callable, std::greater<uint32_t>>;

        template<uint32_t T_stepNumber, typename T_Callable>
        using RunIfStepGe = detail::RunIfStep<T_stepNumber, T_Callable, std::greater_equal<uint32_t>>;

        template<uint32_t T_stepNumber, typename T_Callable>
        using RunIfStepLt = detail::RunIfStep<T_stepNumber, T_Callable, std::less<uint32_t>>;

        template<uint32_t T_stepNumber, typename T_Callable>
        using RunIfStepLe = detail::RunIfStep<T_stepNumber, T_Callable, std::less_equal<uint32_t>>;

    }
}
