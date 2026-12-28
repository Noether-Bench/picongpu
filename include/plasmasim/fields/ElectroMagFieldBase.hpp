
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/fields/FieldMappingHelper.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/PitchedAccessor.hpp>
#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace plasmasim
{
    namespace fields
    {
        class ElectroMagFieldBase
            : public FieldMappingHelper<TilingDesc>
            , public IManagedData
        {
        public:
            using ValueType = vec3_X;

            static constexpr int fieldComponentCount = ValueType::dim;

            using Buffer = acclib::GridStore<ValueType, spatialDims>;

            using FieldViewType = acclib::DataAccessor<PitchedAccessor<ValueType, spatialDims>>;

            using TileCellSize = TilingDesc::TileCellSize;

            ElectroMagFieldBase(
                TilingDesc const& cellSetup,
                acclib::DatasetKey const& id,
                math::Vector<int, spatialDims> const& lowerHalo,
                math::Vector<int, spatialDims> const& upperHalo);

            Buffer& getGridStorage();

            ExtentLayout<spatialDims> getCellLayout();

            FieldViewType getHostView();

            FieldViewType getDeviceView();

            JobTicket asyncExchange(JobTicket predecessorEvent);

            void reset(uint32_t currentStep) override;

            void pushToDevice() override;

            void synchronize() override;

            DatasetKey getSimDataId() override;

        private:
            std::unique_ptr<Buffer> buffer;

            acclib::DatasetKey id;
        };

    }
}
