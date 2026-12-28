
#include "plasmasim/fields/ElectroMagFieldBase.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/FieldGatherSchemeTrait.hpp"
#include "plasmasim/particles/traits/MoverMarginTrait.hpp"
#include "plasmasim/traits/HaloOf.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/mappings/kernel/ExchangeTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/buffers/GridStore.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/GetTypeSerial.hpp>

#include <cstdint>
#include <memory>
#include <type_traits>

namespace plasmasim
{
    namespace fields
    {
        template<typename A, typename B>
        using LowerHaloGatherOp = typename acclib::math::CT::
            max<A, typename traits::LowerExtentOf<typename traits::FieldGatherSchemeTrait<B>::type>::type>::type;
        template<typename A, typename B>
        using UpperHaloGatherOp = typename acclib::math::CT::
            max<A, typename traits::UpperExtentOf<typename traits::FieldGatherSchemeTrait<B>::type>::type>::type;
        template<typename A, typename B>
        using LowerHaloOp = typename acclib::math::CT::max<A, typename traits::LowerMoverMarginTrait<B>::type>::type;
        template<typename A, typename B>
        using UpperHaloOp = typename acclib::math::CT::max<A, typename traits::UpperMoverMarginTrait<B>::type>::type;

        ElectroMagFieldBase::ElectroMagFieldBase(
            TilingDesc const& cellSetup,
            acclib::DatasetKey const& id,
            math::Vector<int, spatialDims> const& lowerHalo,
            math::Vector<int, spatialDims> const& upperHalo)
            : FieldMappingHelper<TilingDesc>(cellSetup)
            , id(id)
        {
            buffer = std::make_unique<Buffer>(cellSetup.getCellLayout());

            using GatherSpeciesList =
                typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, interpolation<>>::type;

            using LowerHaloGather = acclib::mp_fold<
                GatherSpeciesList,
                typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type,
                LowerHaloGatherOp>;
            using UpperHaloGather = acclib::mp_fold<
                GatherSpeciesList,
                typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type,
                UpperHaloGatherOp>;

            using PushAndGatherSpeciesList = typename acclib::particles::traits::
                SpeciesByFlag<GatherSpeciesList, particleMover<>>::type;

            using LowerHalo
                = acclib::mp_fold<PushAndGatherSpeciesList, LowerHaloGather, LowerHaloOp>;
            using UpperHalo
                = acclib::mp_fold<PushAndGatherSpeciesList, UpperHaloGather, UpperHaloOp>;

            auto const originGhost = acclib::math::max(LowerHalo().toRuntimeVector(), lowerHalo);
            auto const endGhost = acclib::math::max(UpperHalo().toRuntimeVector(), upperHalo);

            auto const exchangeTag = acclib::traits::getSimDataId<uint32_t>();

            for(uint32_t i = 1; i < ExchangeCount<spatialDims>::value; ++i)
            {
                NdVector<spatialDims> neighborDir = Mask::getNeighbourOffsets<spatialDims>(i);
                NdVector<spatialDims> ghostCells;
                for(uint32_t d = 0; d < spatialDims; ++d)
                    ghostCells[d] = (neighborDir[d] == -1 ? originGhost[d] : endGhost[d]);
                buffer->addNeighborLink(GHOST_REGION, i, ghostCells, exchangeTag);
            }
        }

        typename ElectroMagFieldBase::Buffer& ElectroMagFieldBase::getGridStorage()
        {
            return *buffer;
        }

        ExtentLayout<spatialDims> ElectroMagFieldBase::getCellLayout()
        {
            return cellSetup.getCellLayout();
        }

        typename ElectroMagFieldBase::FieldViewType ElectroMagFieldBase::getHostView()
        {
            return buffer->getHostStore().getAccessor();
        }

        typename ElectroMagFieldBase::FieldViewType ElectroMagFieldBase::getDeviceView()
        {
            return buffer->getDeviceStore().getAccessor();
        }

        JobTicket ElectroMagFieldBase::asyncExchange(JobTicket predecessorEvent)
        {
            JobTicket eB = buffer->asyncExchange(predecessorEvent);
            return eB;
        }

        void ElectroMagFieldBase::reset(uint32_t)
        {
            buffer->getHostStore().reset(true);
            buffer->getDeviceStore().reset(false);
        }

        void ElectroMagFieldBase::pushToDevice()
        {
            buffer->copyHostToDevice();
        }

        void ElectroMagFieldBase::synchronize()
        {
            buffer->downloadToHost();
        }

        acclib::DatasetKey ElectroMagFieldBase::getSimDataId()
        {
            return id;
        }

    }
}
