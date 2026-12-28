

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/particles/Identifier.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/particles/memory/frames/NullPage.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace privatePositionPredicate
    {
        template<unsigned T_spaceDim, class Base = NullPage>
        class PositionPredicate : public Base
        {
        public:
            static constexpr uint32_t dim = T_spaceDim;

        protected:
            NdVector<dim> offset;
            NdVector<dim> max;
            NdVector<dim> linearTileIdx;

        public:
            HOST_DEVICE_INLINE PositionPredicate() = default;

            HOST_DEVICE_INLINE void setWindowBounds(NdVector<dim> offset, NdVector<dim> size)
            {
                this->offset = offset;
                this->max = offset + size;
            }

            HOST_DEVICE_INLINE void setTileCellPosition(NdVector<dim> linearTileIdx)
            {
                this->linearTileIdx = linearTileIdx;
            }

            HOST_DEVICE_INLINE NdVector<dim> getOffset()
            {
                return offset;
            }

            template<class T_ParticleRef>
            HOST_DEVICE_INLINE bool operator()(T_ParticleRef const& particle)
            {
                NdVector<dim> cellInTile
                    = math::linearToNdCoords(T_ParticleRef::TileCellSize::toRuntimeVector(), static_cast<int>(particle[cellInTile_]));
                NdVector<dim> pos = this->linearTileIdx + cellInTile;
                bool result = true;
                for(uint32_t d = 0; d < dim; ++d)
                    result = result && (this->offset[d] <= pos[d]) && (pos[d] < this->max[d]);
                return Base::operator()(particle) && result;
            }
        };

    }

    template<class Base = NullPage>
    class PositionPredicate3D : public privatePositionPredicate::PositionPredicate<AXES3, Base>
    {
    };

    template<class Base = NullPage>
    class PositionPredicate2D : public privatePositionPredicate::PositionPredicate<AXES2, Base>
    {
    };

    template<unsigned dim>
    struct GetPositionPredicate;

    template<>
    struct GetPositionPredicate<AXES3>
    {
        using type = PositionPredicate3D<>;
    };

    template<>
    struct GetPositionPredicate<AXES2>
    {
        using type = PositionPredicate2D<>;
    };


}
