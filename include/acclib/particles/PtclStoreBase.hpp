
#pragma once

#include "acclib/assert.hpp"
#include "acclib/fields/FieldMappingHelper.hpp"
#include "acclib/mappings/kernel/AreaTiling.hpp"
#include "acclib/mappings/kernel/StepTilerFactory.hpp"
#include "acclib/particles/PtclStoreBase_kernel.hpp"
#include "acclib/particles/views/StoreView.hpp"
#include "acclib/particles/memory/buffers/ParticleStore.hpp"
#include "acclib/static_assert.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/traits/ExchangeCount.hpp"

#include <memory>

namespace acclib
{
    struct PtclStoreTag;

    template<typename T_ParticleLayout, class T_TilingDesc, typename T_MemPool>
    class PtclStoreBase : public FieldMappingHelper<T_TilingDesc>
    {
        using SpeciesDescription = T_ParticleLayout;

    public:
        using TilingDesc = T_TilingDesc;

        using BufferType = ParticleStore<
            SpeciesDescription,
            typename TilingDesc::TileCellSize,
            T_MemPool,
            TilingDesc::Dim>;

        using PageType = typename BufferType::PageType;
        using PageTypeBorder = typename BufferType::PageTypeBorder;

        using ParticleSpeciesBoxType = typename BufferType::ParticleSpeciesBoxType;

        using GuardPolicySet = typename SpeciesDescription::GuardPolicySet;

        static constexpr uint32_t dim = TilingDesc::Dim;

        using DataKindTag = PtclStoreTag;

    protected:
        BufferType* speciesStore;

        PtclStoreBase(std::shared_ptr<T_MemPool> const& memPool, TilingDesc description)
            : FieldMappingHelper<TilingDesc>(description)
            , speciesStore(nullptr)
        {
            speciesStore
                = new BufferType(memPool, description.getCellLayout().totalExtentND(), TilingDesc::TileCellSize::toRuntimeVector());
        }

        ~PtclStoreBase() override
        {
            delete this->speciesStore;
        }

        template<uint32_t T_region>
        void shiftPtcls(TileCellSweep const sweep)
        {
            this->shiftPtcls(StepAreaTilerFactory<T_region, 3>{}, sweep);
        }

        template<typename T_TilerFactory>
        void shiftPtcls(T_TilerFactory const& tilerFactory, TileCellSweep const sweep)
        {
            this->shiftPtclsImpl(StepTilerFactory<T_TilerFactory, 3>{tilerFactory}, sweep);
        }

    public:
        template<typename T_TilerFactory>
        void compactHoles(T_TilerFactory const& tilerFactory)
        {
            auto const tiler = tilerFactory(this->cellSetup);

            ACCLIB_LOCKSTEP_KERNEL(KernelCompactHoles{})
                .config(tiler.launchGridExtent(), *speciesStore)(speciesStore->getDeviceStoreView(), tiler);
        }

        void compactAllHoles()
        {
            this->compactHoles(AreaTilerFactory<INNER + OUTER + GHOST_REGION>{});
        }

        void compactBorderHoles()
        {
            this->compactHoles(AreaTilerFactory<OUTER>{});
        }

        void purgeGuardPtcls(uint32_t exchangeMode);

        template<uint32_t T_region>
        void purgePtclsInArea();

        void stageGuardOutgoing(uint32_t exchangeMode);

        void insertIncomingPtcls(uint32_t exchangeMode);

        ParticleSpeciesBoxType getDevicePtclBox()
        {
            return speciesStore->getDeviceStoreView();
        }

        ParticleSpeciesBoxType getHostPtclBox(int64_t const heapOffset)
        {
            return speciesStore->getHostStoreView(heapOffset);
        }

        BufferType& getPtclBuffer()
        {
            ACCLIB_ASSERT(speciesStore != nullptr);
            return *speciesStore;
        }

        void reset(uint32_t currentStep) override;

    private:
        template<typename T_strideTilerFactory>
        void shiftPtclsImpl(T_strideTilerFactory const& strideTilerFactory, TileCellSweep const sweep)
        {
            auto tiler = strideTilerFactory(this->cellSetup);
            ACCLIB_CASSERT_MSG(
                shiftPtcls_stride_tiler_condition_failure____stride_must_be_at_least_3,
                decltype(tiler)::stride >= 3);
            ParticleSpeciesBoxType speciesDeviceBox = speciesStore->getDeviceStoreView();
            auto const numTileCellsWithGuards = speciesStore->getTileCellsCount();

            eventHub::openTransaction(eventHub::currentTransactionEvent());
            do
            {
                ACCLIB_LOCKSTEP_KERNEL(KernelShiftPtcls{})
                    .config(
                        tiler.launchGridExtent(),
                        speciesDeviceBox)(speciesDeviceBox, tiler, numTileCellsWithGuards, sweep);
            } while(tiler.next());

            eventHub::assignTransactionEvent(eventHub::closeTransaction());
        }
    };

}

#include "acclib/particles/PtclStoreBase_impl.hpp"
