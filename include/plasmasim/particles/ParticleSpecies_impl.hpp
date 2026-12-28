
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"
#include "plasmasim/particles/ParticleLoop_kernel.hpp"
#include "plasmasim/particles/boundary/Apply_iface.hpp"
#include "plasmasim/particles/mover/Traits.hpp"
#include "plasmasim/particles/traits/ExchangeBufferSpecTrait.hpp"
#include "plasmasim/particles/traits/MoverMarginTrait.hpp"
#include "plasmasim/particles/traits/GetShape.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/particles/memory/buffers/ParticleStore.hpp>
#include <acclib/traits/GetTypeSerial.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <algorithm>
#include <iostream>
#include <limits>
#include <memory>
#include <type_traits>
#include <utility>

namespace plasmasim
{
    using namespace acclib;

    namespace detail
    {
        template<typename T_RegisteredField>
        auto registeredField()
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            return dc.get<T_RegisteredField>(T_RegisteredField::getName());
        }

        template<typename T_ExchangeBufferConfig, typename T_EnableCheck = void>
        struct DirectionalScale
        {
            static vecD_64 getPerpScale()
            {
                return vecD_64::create(1.0);
            }

            static vecD_64 getParallelScale()
            {
                return vecD_64::create(1.0);
            }
        };

        template<typename T_ExchangeBufferConfig>
        struct DirectionalScale<
            T_ExchangeBufferConfig,
            std::void_t<
                decltype(std::declval<T_ExchangeBufferConfig>().AXIS_SCALE_FACTORS),
                typename T_ExchangeBufferConfig::REF_LOCAL_DOMAIN_SIZE>>
        {
            static vecD_64 getPerpScale()
            {
                auto referenceCells = T_ExchangeBufferConfig::REF_LOCAL_DOMAIN_SIZE::toRuntimeVector();
                auto localDomainDims = Environment<spatialDims>::get().GridPartition().getLocalRegion().size;

                auto scale = vecD_64::create(1.0);
                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    if(referenceCells[d] <= 0)
                        referenceCells[d] = localDomainDims[d];

                    scale[d] = std::max(scalar_64(localDomainDims[d]) / scalar_64(referenceCells[d]), 1.0);
                }

                return scale;
            }

            static vecD_64 getParallelScale()
            {
                auto userScale = T_ExchangeBufferConfig{}.AXIS_SCALE_FACTORS;
                vecD_64 scale;
                for(uint32_t d = 0; d < spatialDims; ++d)
                    scale[d] = userScale[d];

                return scale;
            }
        };

    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    size_t SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::exchangeBufferBytes(uint32_t ex) const
    {
        if(ex == 0u)
            return 0u;

        using ExchangeBufferConfig = traits::ExchangeBufferSpec_t<SpeciesBuffer>;
        auto perpScale = ::plasmasim::detail::DirectionalScale<ExchangeBufferConfig>::getPerpScale();
        auto parallelScale = ::plasmasim::detail::DirectionalScale<ExchangeBufferConfig>::getParallelScale();

        uint32_t relDirClass = 0u;

        scalar_64 exchangeScale = 1.0;

        auto neighbourOffsets = Mask::getNeighbourOffsets<spatialDims>(ex);
        for(uint32_t d = 0; d < spatialDims; ++d)
        {
            relDirClass += std::abs(neighbourOffsets[d]);
            if(neighbourOffsets[d] == 0)
                exchangeScale *= perpScale[d];
            else
                exchangeScale *= parallelScale[d];
        }
        exchangeScale = std::max(exchangeScale, 1.0);

        size_t transferBytes = 0;

        using ExchangeBufferConfig = traits::ExchangeBufferSpec_t<SpeciesBuffer>;

        if(relDirClass == 1u)
        {
            acclib::math::Vector<uint32_t, 3u> faceBytesPerAxis(
                ExchangeBufferConfig::EXCHANGE_X_BUFFER_BYTES,
                ExchangeBufferConfig::EXCHANGE_Y_BUFFER_BYTES,
                ExchangeBufferConfig::EXCHANGE_Z_BUFFER_BYTES);

            for(uint32_t d = 0; d < spatialDims; ++d)
                if(std::abs(neighbourOffsets[d]) == 1)
                {
                    transferBytes = faceBytesPerAxis[d];
                    break;
                }
        }
        else if(relDirClass == 2u)
            transferBytes = ExchangeBufferConfig::EDGE_BUFFER_BYTES;
        else
            transferBytes = ExchangeBufferConfig::CORNER_BUFFER_BYTES;

        double precisionRatio = static_cast<double>(sizeof(scalar_X)) / static_cast<double>(sizeof(float));
        return transferBytes * exchangeScale * precisionRatio;
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::SpeciesBuffer(
        std::shared_ptr<DeviceMemoryPool> const& heap,
        plasmasim::TilingDesc cellSetup,
        DatasetKey dataSlotId)
        : PtclStoreBase<SpeciesLayout, plasmasim::TilingDesc, DeviceMemoryPool>(heap, cellSetup)
        , m_dataSlotId(dataSlotId)
    {
        constexpr bool speciesHasShape = acclib::traits::TagPresence<PageType, shape<>>::type::value;
        if constexpr(speciesHasShape)
        {
            constexpr auto chargeShapeSupport
                = plasmasim::traits::GetShape<SpeciesBuffer>::type::ChargeDepositShape::support;
            static_assert(
                chargeShapeSupport > 0,
                "A particle shape must have a support larger than zero. Please use a higher order shape. If you "
                "need a pointwise particle use NGP shape.");
        }

        size_t totalExchangeBytes = 0u;

        uint32_t const exchangeTag = acclib::traits::getSimDataId();
        log<codeLog::ALLOCATION>("communication tag for species %1%: %2%") % PageType::getName() % exchangeTag;

        auto const exchangeCount = ExchangeCount<spatialDims>::value;
        for(uint32_t exchange = 1u; exchange < exchangeCount; ++exchange)
        {
            auto mask = Mask(exchange);
            auto mem = exchangeBufferBytes(exchange);

            this->speciesStore->addNeighborLink(mask, mem, exchangeTag);
            totalExchangeBytes += mem * 2u;
        };

        constexpr size_t bytesPerMiB = 1024u * 1024u;

        log<codeLog::ALLOCATION>("size for all exchange of species %1% = %2% MiB") % PageType::getName()
            % (static_cast<scalar_64>(totalExchangeBytes) / static_cast<scalar_64>(bytesPerMiB));
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::allocateBuffer()
    {
        this->speciesStore->allocateBuffer();
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    DatasetKey SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::getSimDataId()
    {
        return m_dataSlotId;
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::synchronize()
    {
        this->speciesStore->downloadToHost();
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::pushToDevice()
    {
    }

    template<typename T_Integrator>
    struct IntegratorLauncher
    {
        template<typename T_SpeciesContainer>
        void operator()(T_SpeciesContainer&& particles, uint32_t const currentStep) const
        {
            constexpr bool isCompositeIntegrator = particles::mover::IsPusherComposition<T_Integrator>::value;
            if constexpr(isCompositeIntegrator)
            {
                auto selectPusherIndex = T_Integrator::selectPusherIndex(currentStep);
                if(selectPusherIndex == 1)
                    IntegratorLauncher<typename T_Integrator::PrimaryPusher>{}(particles, currentStep);
                else if(selectPusherIndex == 2)
                    IntegratorLauncher<typename T_Integrator::SecondaryPusher>{}(particles, currentStep);
            }
            else
                particles.template push<T_Integrator>(currentStep);
        }
    };

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::update(uint32_t const currentStep)
    {
        using IntegratorAlias = typename acclib::traits::FlagTypeLookup<PageType, particleMover<>>::type;
        using ParticleAdvance = typename acclib::traits::AliasUnwrap<IntegratorAlias>::type;
        IntegratorLauncher<ParticleAdvance>{}(*this, currentStep);
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::applyBoundary(uint32_t const currentStep)
    {
        using MomentumPresent = typename acclib::traits::TagPresence<PageType, momentum>::type;
        if constexpr(MomentumPresent::value)
            particles::boundary::apply(*this, currentStep);
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    template<typename T_Integrator>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::push(uint32_t const currentStep)
    {
        constexpr auto cellExtent = sim.scaledUnits.getCellExtent();
        constexpr auto dz = (spatialDims == 3) ? cellExtent.z() : std::numeric_limits<scalar_X>::infinity();
        constexpr auto minCellExtent = std::min({cellExtent.x(), cellExtent.y(), dz});
        ACCLIB_CASSERT_MSG(
            Particle_in_integrator_must_not_pass_more_than_1_cell_per_time_step____check_your_simulation_param_file,
            (sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getStepSize() / minCellExtent <= 1.0) && sizeof(T_Integrator*) != 0);

        ACCLIB_CASSERT_MSG(
            _internal_error_particle_integrate_instantiated_for_composite_integrator,
            particles::mover::IsPusherComposition<T_Integrator>::type::value == false);

        using GatherScheme = typename acclib::traits::AliasUnwrap<
            typename acclib::traits::FlagTypeLookup<PageType, interpolation<>>::type>::type;

        using PageSolver = AdvanceParticlesPerPage<T_Integrator, TilingDesc::TileCellSize, GatherScheme>;

        auto electricField = ::plasmasim::detail::registeredField<ElectricField>();
        auto magneticField = ::plasmasim::detail::registeredField<MagneticField>();

        using LowerHalo = typename traits::LowerMarginForMover<SpeciesBuffer, T_Integrator>::type;
        using UpperHalo = typename traits::UpperMarginForMover<SpeciesBuffer, T_Integrator>::type;

        using BlockRegion = TileDescription<typename TilingDesc::TileCellSize, LowerHalo, UpperHalo>;

        auto const tiler = makeAreaTiler<INNER + OUTER>(this->cellSetup);

        ACCLIB_LOCKSTEP_KERNEL(ParticleAdvanceFlagKernel<BlockRegion>{})
            .config(tiler.launchGridExtent(), *this)(
                this->getDevicePtclBox(),
                electricField->getDeviceView(),
                magneticField->getDeviceView(),
                currentStep,
                PageSolver(),
                tiler);

        shiftBetweenTileCells(acclib::AreaTilerFactory<INNER + OUTER>{}, acclib::TileCellSweep::Flagged);
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    template<typename T_TilerFactory>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::shiftBetweenTileCells(
        T_TilerFactory const& tilerFactory,
        acclib::TileCellSweep const sweep)
    {
        ParticleSpeciesBaseType::shiftPtcls(tilerFactory, sweep);
    }

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    template<
        typename T_SrcSpeciesName,
        typename T_SrcAttrSet,
        typename T_SrcFlagSet,
        typename T_TransformFunctor,
        typename T_SrcPredicate>
    void SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::deviceCloneFrom(
        SpeciesBuffer<T_SrcSpeciesName, T_SrcAttrSet, T_SrcFlagSet>& src,
        T_TransformFunctor& particleTransform,
        T_SrcPredicate& srcSelectFunctor)
    {
        log<codeLog::RUN_STATE>("clone species %1%") % PageType::getName();

        auto const tiler = makeAreaTiler<INNER + OUTER>(this->cellSetup);

        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
        auto globalIdSource = dc.get<IdAllocator>("nextJobId");
        ACCLIB_LOCKSTEP_KERNEL(ParticleTransferKernel{})
            .config(tiler.launchGridExtent(), *this)(
                this->getDevicePtclBox(),
                src.getDevicePtclBox(),
                particleTransform,
                srcSelectFunctor,
                globalIdSource->getDeviceCounter(),
                tiler);
        this->compactAllHoles();
    }

}
