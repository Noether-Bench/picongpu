
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/fields/FieldMappingHelper.hpp"
#include "acclib/mappings/kernel/AreaTiling.hpp"
#include "acclib/mappings/kernel/ExchangeTiling.hpp"
#include "acclib/particles/views/StoreView.hpp"
#include "acclib/particles/memory/buffers/ParticleStore.hpp"
#include "acclib/traits/WorkerCountOf.hpp"

namespace acclib
{
    template<typename T_ParticleLayout, class TilingDesc, typename T_MemPool>
    void PtclStoreBase<T_ParticleLayout, TilingDesc, T_MemPool>::purgeGuardPtcls(uint32_t exchangeMode)
    {
        ExchangeTiling<GHOST_REGION, TilingDesc> tiler(this->cellSetup, exchangeMode);

        ACCLIB_LOCKSTEP_KERNEL(KernelPurgePtcls{})
            .config(tiler.launchGridExtent(), *speciesStore)(speciesStore->getDeviceStoreView(), tiler);
    }

    template<typename T_ParticleLayout, class TilingDesc, typename T_MemPool>
    template<uint32_t T_region>
    void PtclStoreBase<T_ParticleLayout, TilingDesc, T_MemPool>::purgePtclsInArea()
    {
        auto const tiler = makeAreaTiler<T_region>(this->cellSetup);

        ACCLIB_LOCKSTEP_KERNEL(KernelPurgePtcls{})
            .config(tiler.launchGridExtent(), *speciesStore)(speciesStore->getDeviceStoreView(), tiler);
    }

    template<typename T_ParticleLayout, class TilingDesc, typename T_MemPool>
    void PtclStoreBase<T_ParticleLayout, TilingDesc, T_MemPool>::reset(uint32_t)
    {
        purgePtclsInArea<INNER + OUTER + GHOST_REGION>();
        speciesStore->reset();
    }

    template<typename T_ParticleLayout, class TilingDesc, typename T_MemPool>
    void PtclStoreBase<T_ParticleLayout, TilingDesc, T_MemPool>::stageGuardOutgoing(uint32_t exchangeMode)
    {
        if(speciesStore->hasOutLink(exchangeMode))
        {
            ExchangeTiling<GHOST_REGION, TilingDesc> tiler(this->cellSetup, exchangeMode);

            speciesStore->getOutgoingStack(exchangeMode).applySize(0);

            ACCLIB_LOCKSTEP_KERNEL(GuardToBufferCopyKernel{})
                .config(tiler.launchGridExtent(), *speciesStore)(
                    speciesStore->getDeviceStoreView(),
                    speciesStore->getOutgoingStack(exchangeMode).getDeviceExchangePushView(),
                    tiler);
        }
    }

    template<typename T_ParticleLayout, class TilingDesc, typename T_MemPool>
    void PtclStoreBase<T_ParticleLayout, TilingDesc, T_MemPool>::insertIncomingPtcls(uint32_t exchangeMode)
    {
        if(!speciesStore->hasInLink(exchangeMode))
            return;

        size_t numPtcls = 0u;
        if(Environment<>::get().isDeviceDirectComm())
            numPtcls = speciesStore->getIncomingStack(exchangeMode).getDeviceEntryCount();
        else
            numPtcls = speciesStore->getIncomingStack(exchangeMode).getHostItemCount();

        if(numPtcls == 0u)
            return;

        ExchangeTiling<GHOST_REGION, TilingDesc> tiler(this->cellSetup, exchangeMode);

        ACCLIB_LOCKSTEP_KERNEL(KernelInsertPtcls{})
            .config(numPtcls, *speciesStore)(
                speciesStore->getDeviceStoreView(),
                speciesStore->getIncomingStack(exchangeMode).getDeviceExchangePopView(),
                tiler);
    }

}

#include "acclib/particles/AsyncSpeciesExchange.hpp"
