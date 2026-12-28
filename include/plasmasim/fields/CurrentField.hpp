

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/fields/FieldMappingHelper.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/PitchedAccessor.hpp>
#include <acclib/memory/buffers/GridStore.hpp>
#include <acclib/types.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace plasmasim
{
    class CurrentField
        : public FieldMappingHelper<TilingDesc>
        , public IManagedData
    {
    public:
        using ValueType = vec3_X;

        static constexpr int fieldComponentCount = ValueType::dim;

        using SiUnitVector = promotedType<scalar_64, ValueType>::type;

        using Buffer = acclib::GridStore<ValueType, spatialDims>;

        using FieldViewType = DataAccessor<PitchedAccessor<ValueType, spatialDims>>;

        CurrentField(TilingDesc const& cellSetup);

        virtual ~CurrentField() = default;

        Buffer& getGridStorage();

        ExtentLayout<spatialDims> getCellLayout();

        FieldViewType getHostView()
        {
            return buffer.getHostStore().getAccessor();
        }

        FieldViewType getDeviceView()
        {
            return buffer.getDeviceStore().getAccessor();
        }

        virtual JobTicket asyncExchange(JobTicket predecessorEvent);

        void reset(uint32_t currentStep) override;

        void pushToDevice() override
        {
            ValueType tmp = vec3_X(0., 0., 0.);
            buffer.getDeviceStore().setValue(tmp);
        }

        void synchronize() override;

        DatasetKey getSimDataId() override;

        static SiUnitVector getSiUnit();

        static std::vector<scalar_64> getSiDimension();

        static std::string getName();

        void assign(ValueType value);

        void copyGhostToExchange(uint32_t exchangeMode);

        void accumulateIntoBorder(uint32_t exchangeMode);

    private:
        Buffer buffer;

        std::unique_ptr<Buffer> recvBuffer;
    };

}
