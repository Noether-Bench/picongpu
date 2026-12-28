
#include "plasmasim/fields/FieldScratch.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratch_kernel.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/FieldGatherSchemeTrait.hpp"
#include "plasmasim/plugins/output/param.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/fields/operations/BorderAccumulate.hpp>
#include <acclib/fields/operations/GuardToBufferCopy.hpp>
#include <acclib/fields/tasks/FieldTaskBuilder.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/buffers/GridStore.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/GetTypeSerial.hpp>

#include <memory>
#include <string>

namespace plasmasim
{
    using namespace acclib;

    template<typename A, typename B>
    using SpeciesLowerReachOp = typename acclib::math::CT::
        max<A, typename traits::LowerExtentOf<typename traits::FieldGatherSchemeTrait<B>::type>::type>::type;
    template<typename A, typename B>
    using SpeciesUpperReachOp = typename acclib::math::CT::
        max<A, typename traits::UpperExtentOf<typename traits::FieldGatherSchemeTrait<B>::type>::type>::type;

    template<typename A, typename B>
    using FieldScratchLowerReachOp = typename acclib::math::CT::max<A, typename traits::LowerExtentOf<B>::type>::type;
    template<typename A, typename B>
    using FieldScratchUpperReachOp = typename acclib::math::CT::max<A, typename traits::UpperExtentOf<B>::type>::type;

    FieldScratch::FieldScratch(TilingDesc const& cellSetup, uint32_t slotIndex)
        : FieldMappingHelper<TilingDesc>(cellSetup)
        , m_slotIndex(slotIndex)
    {
        m_scatterMsgTag = acclib::traits::getSimDataId();
        m_gatherMsgTag = acclib::traits::getSimDataId();

        fieldScratch = std::make_unique<ScratchStore>(cellSetup.getCellLayout());

        if(fieldScratchSupportGatherCommunication)
            fieldScratchRecv = std::make_unique<ScratchStore>(fieldScratch->getDeviceStore(), cellSetup.getCellLayout());

        NdVector<spatialDims> const innerExtent = cellSetup.getCellLayout().coreExtentND();

        using GatherSpeciesList =
            typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, interpolation<>>::type;
        using NoReach = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

        using SpeciesLowerReach = acclib::mp_fold<
            GatherSpeciesList,
            NoReach,
            SpeciesLowerReachOp>;

        using FieldScratchLowerReach = acclib::mp_fold<FieldScratchSolvers, NoReach, FieldScratchLowerReachOp>;

        using SpeciesFieldScratchLowerReach = acclib::math::CT::max<SpeciesLowerReach, FieldScratchLowerReach>::type;

        using FieldSchemeLowerReach = plasmasim::traits::LowerExtentOf<fields::FieldUpdater>::type;

        using LowerHalo = acclib::math::CT::max<SpeciesFieldScratchLowerReach, FieldSchemeLowerReach>::type;



        using SpeciesUpperReach = acclib::mp_fold<
            GatherSpeciesList,
            NoReach,
            SpeciesUpperReachOp>;

        using FieldScratchUpperReach = acclib::mp_fold<FieldScratchSolvers, NoReach, FieldScratchUpperReachOp>;

        using SpeciesFieldScratchUpperReach = acclib::math::CT::max<SpeciesUpperReach, FieldScratchUpperReach>::type;

        using FieldSchemeUpperReach = plasmasim::traits::UpperExtentOf<fields::FieldUpdater>::type;

        using UpperHalo = acclib::math::CT::max<SpeciesFieldScratchUpperReach, FieldSchemeUpperReach>::type;

        NdVector<spatialDims> const originGhost(LowerHalo().toRuntimeVector());
        NdVector<spatialDims> const endGhost(UpperHalo().toRuntimeVector());

        for(uint32_t i = 1; i < ExchangeCount<spatialDims>::value; ++i)
        {
            NdVector<spatialDims> neighborDirection = Mask::getNeighbourOffsets<spatialDims>(i);
            NdVector<spatialDims> ghostCells;
            for(uint32_t d = 0; d < spatialDims; ++d)
            {
                switch(neighborDirection[d])
                {
                case -1:
                    ghostCells[d] = endGhost[d];
                    break;
                case 1:
                    ghostCells[d] = originGhost[d];
                    break;
                case 0:
                    ghostCells[d] = innerExtent[d];
                    break;
                };
            }

            fieldScratch->addNeighborBuffer(i, ghostCells, m_scatterMsgTag);

            if(fieldScratchRecv)
            {
                for(uint32_t d = 0; d < spatialDims; ++d)
                    ghostCells[d] = (neighborDirection[d] == -1 ? originGhost[d] : endGhost[d]);
                fieldScratchRecv->addNeighborLink(GHOST_REGION, i, ghostCells, m_gatherMsgTag);
            }
        }
    }

    DatasetKey FieldScratch::getSimDataId(uint32_t slotIndex)
    {
        return getName() + std::to_string(slotIndex);
    }

    DatasetKey FieldScratch::getSimDataId()
    {
        return getSimDataId(m_slotIndex);
    }

    void FieldScratch::synchronize()
    {
        fieldScratch->downloadToHost();
    }

    void FieldScratch::pushToDevice()
    {
        fieldScratch->copyHostToDevice();
    }

    JobTicket FieldScratch::asyncExchange(JobTicket predecessorEvent)
    {
        JobTicket ret;
        eventHub::openTransaction(predecessorEvent + m_gatherEvent + m_scatterEvent);
        FieldTaskBuilder::sharedInstance().scheduleRecvInsert(*this);
        ret = eventHub::closeTransaction();

        eventHub::openTransaction(predecessorEvent + m_gatherEvent + m_scatterEvent);
        FieldTaskBuilder::sharedInstance().scheduleSend(*this);
        ret += eventHub::closeTransaction();
        m_scatterEvent = ret;
        return ret;
    }

    JobTicket FieldScratch::asyncGatherExchange(JobTicket predecessorEvent)
    {
        ACCLIB_VERIFY_MSG(
            fieldScratchSupportGatherCommunication == true,
            "fieldScratchSupportGatherCommunication in memory_param.hpp must be set to true");

        if(fieldScratchRecv != nullptr)
            m_gatherEvent = fieldScratchRecv->asyncExchange(predecessorEvent + m_scatterEvent + m_gatherEvent);
        return m_gatherEvent;
    }

    void FieldScratch::copyGhostToExchange(uint32_t exchangeMode)
    {
        acclib::fields::operations::GuardToBufferCopy{}(*fieldScratch, TileCellSize{}, exchangeMode);
    }

    void FieldScratch::accumulateIntoBorder(uint32_t exchangeMode)
    {
        acclib::fields::operations::BorderAccumulate{}(*fieldScratch, TileCellSize{}, exchangeMode);
    }

    FieldScratch::FieldViewType FieldScratch::getDeviceView()
    {
        return fieldScratch->getDeviceStore().getAccessor();
    }

    FieldScratch::FieldViewType FieldScratch::getHostView()
    {
        return fieldScratch->getHostStore().getAccessor();
    }

    FieldScratch::ScratchStore& FieldScratch::getGridStorage()
    {
        return *fieldScratch;
    }

    ExtentLayout<spatialDims> FieldScratch::getCellLayout()
    {
        return cellSetup.getCellLayout();
    }

    void FieldScratch::reset(uint32_t)
    {
        fieldScratch->getHostStore().reset(true);
        fieldScratch->getDeviceStore().reset(false);
    }

    std::string FieldScratch::getName()
    {
        return "FieldScratch";
    }

}
