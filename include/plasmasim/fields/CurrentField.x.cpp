

#include "plasmasim/fields/CurrentField.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/smoothing/CurrentSmoother.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/traits/CurrentDepositorTrait.hpp"
#include "plasmasim/traits/HaloOf.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <acclib/Environment.hpp>
#include <acclib/fields/operations/BorderAccumulate.hpp>
#include <acclib/fields/operations/GuardToBufferCopy.hpp>
#include <acclib/fields/tasks/FieldTaskBuilder.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/particles/views/StoreView.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/GetTypeSerial.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>

namespace plasmasim
{
    using namespace acclib;

    template<typename A, typename B>
    using LowerHaloShapesOp = typename acclib::math::CT::
        max<A, typename traits::LowerExtentOf<typename traits::CurrentDepositorTrait<B>::type>::type>::type;
    template<typename A, typename B>
    using UpperHaloShapesOp = typename acclib::math::CT::
        max<A, typename traits::UpperExtentOf<typename traits::CurrentDepositorTrait<B>::type>::type>::type;

    CurrentField::CurrentField(TilingDesc const& cellSetup)
        : FieldMappingHelper<TilingDesc>(cellSetup)
        , buffer(cellSetup.getCellLayout())
        , recvBuffer(nullptr)
    {
        NdVector<spatialDims> const innerExtent = cellSetup.getCellLayout().coreExtentND();

        using AllCurrentSpecies =
            typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, current<>>::type;

        using LowerHaloShapes = acclib::
            mp_fold<AllCurrentSpecies, typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type, LowerHaloShapesOp>;
        using UpperHaloShapes = acclib::
            mp_fold<AllCurrentSpecies, typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type, UpperHaloShapesOp>;

        auto const& interpolation = fields::currentFilter::CurrentSmoother::get();
        auto const gatherLowerHalo = interpolation.lowerStencilReach();
        auto const gatherUpperHalo = interpolation.upperStencilReach();
        auto const originGhost = math::max(LowerHaloShapes::toRuntimeVector(), gatherLowerHalo);
        auto const endGhost = math::max(UpperHaloShapes::toRuntimeVector(), gatherUpperHalo);

        auto const sendExchangeTag = acclib::traits::getSimDataId<uint32_t>();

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
            buffer.addNeighborBuffer(i, ghostCells, sendExchangeTag);
        }

        NdVector<spatialDims> const originRecvGhost = gatherLowerHalo;
        NdVector<spatialDims> const endRecvGhost = gatherUpperHalo;
        if(originRecvGhost != NdVector<spatialDims>::create(0) || endRecvGhost != NdVector<spatialDims>::create(0))
        {
            recvBuffer = std::make_unique<Buffer>(buffer.getDeviceStore(), cellSetup.getCellLayout());
            auto const recvExchangeTag = acclib::traits::getSimDataId<uint32_t>();

            for(uint32_t i = 1; i < ExchangeCount<spatialDims>::value; ++i)
            {
                NdVector<spatialDims> neighborDirection = Mask::getNeighbourOffsets<spatialDims>(i);
                NdVector<spatialDims> ghostCells;
                for(uint32_t d = 0; d < spatialDims; ++d)
                    ghostCells[d] = ((!(neighborDirection[d] == -1) ? (endRecvGhost[d]) : (originRecvGhost[d])));
                recvBuffer->addNeighborLink(GHOST_REGION, i, ghostCells, recvExchangeTag);
            }
        }
    }

    CurrentField::Buffer& CurrentField::getGridStorage()
    {
        return buffer;
    }

    ExtentLayout<spatialDims> CurrentField::getCellLayout()
    {
        return cellSetup.getCellLayout();
    }

    JobTicket CurrentField::asyncExchange(JobTicket predecessorEvent)
    {
        JobTicket ret;
        eventHub::openTransaction(predecessorEvent);
        FieldTaskBuilder::sharedInstance().scheduleRecvInsert(*this);
        ret = eventHub::closeTransaction();

        eventHub::openTransaction(predecessorEvent);
        FieldTaskBuilder::sharedInstance().scheduleSend(*this);
        ret += eventHub::closeTransaction();

        if(recvBuffer != nullptr)
        {
            JobTicket eJ = recvBuffer->asyncExchange(ret);
            return eJ;
        }
        else
            return ret;
    }

    void CurrentField::reset(uint32_t)
    {
    }

    void CurrentField::synchronize()
    {
        buffer.downloadToHost();
    }

    DatasetKey CurrentField::getSimDataId()
    {
        return getName();
    }

    CurrentField::SiUnitVector CurrentField::getSiUnit()
    {
        scalar_64 const currentDensityUnit
            = sim.unit.charge() / sim.unit.time() / (sim.unit.length() * sim.unit.length());
        return SiUnitVector(currentDensityUnit, currentDensityUnit, currentDensityUnit);
    }

    std::vector<scalar_64> CurrentField::getSiDimension()
    {
        std::vector<scalar_64> unitDimension(7, 0.0);
        unitDimension.at(BaseUnitIndex::length) = -2.0;
        unitDimension.at(BaseUnitIndex::ampereIndex) = 1.0;

        return unitDimension;
    }

    std::string CurrentField::getName()
    {
        return "J";
    }

    void CurrentField::assign(ValueType value)
    {
        buffer.getDeviceStore().setValue(value);
    }

    void CurrentField::copyGhostToExchange(uint32_t exchangeMode)
    {
        acclib::fields::operations::GuardToBufferCopy{}(buffer, TileCellSize{}, exchangeMode);
    }

    void CurrentField::accumulateIntoBorder(uint32_t exchangeMode)
    {
        acclib::fields::operations::BorderAccumulate{}(buffer, TileCellSize{}, exchangeMode);
    }

}
