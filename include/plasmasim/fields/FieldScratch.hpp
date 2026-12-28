
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields_iface.hpp"

#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/fields/FieldMappingHelper.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/PitchedAccessor.hpp>
#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace plasmasim
{
    class FieldScratch
        : public FieldMappingHelper<TilingDesc>
        , public IManagedData
    {
    public:
        using ValueType = vec1_X;

        using SiUnitVector = promotedType<scalar_64, ValueType>::type;

        using TileCellSize = TilingDesc::TileCellSize;

        using FieldViewType = DataAccessor<PitchedAccessor<ValueType, spatialDims>>;

        using ScratchStore = GridStore<ValueType, spatialDims>;

        FieldScratch(TilingDesc const& cellSetup, uint32_t slotIndex);

        ~FieldScratch() override = default;

        ScratchStore& getGridStorage();

        ExtentLayout<spatialDims> getCellLayout();

        FieldViewType getHostView();

        FieldViewType getDeviceView();

        virtual JobTicket asyncExchange(JobTicket predecessorEvent);

        void reset(uint32_t currentStep) override;

        void pushToDevice() override;

        void synchronize() override;

        static DatasetKey getSimDataId(uint32_t slotIndex);

        DatasetKey getSimDataId() override;

        template<class PageSolver>
        static SiUnitVector getSiUnit()
        {
            return PageSolver().getSiUnit();
        }

        template<class PageSolver>
        static std::vector<scalar_64> getSiDimension()
        {
            return PageSolver().getSiDimension();
        }

        TilingDesc cellDescriptor()
        {
            return this->cellSetup;
        }

        static std::string getName();

        JobTicket asyncGatherExchange(JobTicket predecessorEvent);

        void copyGhostToExchange(uint32_t exchangeMode);

        void accumulateIntoBorder(uint32_t exchangeMode);

    private:
        std::unique_ptr<ScratchStore> fieldScratch;

        std::unique_ptr<ScratchStore> fieldScratchRecv;

        uint32_t m_slotIndex;

        JobTicket m_scatterEvent;
        JobTicket m_gatherEvent;

        uint32_t m_scatterMsgTag;
        uint32_t m_gatherMsgTag;
    };

}
