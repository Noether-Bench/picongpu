
#pragma once

#include "acclib/dimensions/ExtentLayout.hpp"
#include "acclib/mappings/kernel/TilingDescription.hpp"

#include <cstdint>

namespace acclib
{
    template<class CellGridSpec>
    class FieldMappingHelper
    {
    public:
        using TilingDesc = CellGridSpec;

        static constexpr uint32_t dim = TilingDesc::Dim;

        FieldMappingHelper(CellGridSpec description) : cellSetup(description)
        {
        }

        virtual ~FieldMappingHelper() = default;

        virtual void reset(uint32_t currentStep) = 0;

        virtual void pushToDevice() = 0;

        CellGridSpec cellDescriptor() const
        {
            return cellSetup;
        }

    protected:
        CellGridSpec cellSetup;
    };

}
