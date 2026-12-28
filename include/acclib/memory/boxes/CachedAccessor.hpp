

#pragma once

#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/SharedAccessor.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace CachedAccessor
    {
        template<uint32_t Id_, typename Element_, class BlockSpec_, typename T_Executor>
        DEVICE_INLINE auto create(T_Executor const& worker, BlockSpec_ const block)
        {
            using LeadingOffset = typename BlockSpec_::LeadingOffset;
            using Type = DataAccessor<SharedAccessor<Element_, typename BlockSpec_::FullTileSize, Id_>>;
            return Type{Type::init(worker)}.shift(NdVector<LeadingOffset::dim>{LeadingOffset::toRuntimeVector()});
        }

        template<uint32_t Id_, typename Element_, class BlockSpec_, typename T_Executor>
        DEVICE_INLINE auto create(T_Executor const& worker, Element_ const& value, BlockSpec_ const block)
        {
            return create<Id_, Element_, BlockSpec_>(worker);
        }
    }
}
