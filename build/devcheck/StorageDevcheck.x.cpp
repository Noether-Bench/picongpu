/* Compile check only: instantiates the particle-store operations that the simulation stages of this view do not
 * instantiate themselves (deleting the particles of guard tiles or of an area), so that `make -C build` compiles them.
 * Not used by the simulation. */

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include <cstdint>

namespace plasmasim::devcheck
{
    using CheckedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, acclib::mp_at_c<AllSpeciesList, 0>>;

    void purgeParticles(CheckedSpecies& species)
    {
        species.purgeGuardPtcls(1u);
        species.template purgePtclsInArea<acclib::GHOST_REGION>();
        species.template purgePtclsInArea<acclib::INNER + acclib::OUTER + acclib::GHOST_REGION>();
    }
}

/* Compile check only: the guard exchange of a grid quantity (copy of the guard into the exchange buffer, accumulation
 * of a received buffer into the border) and the device reduction, which the field and plugin code outside this view
 * instantiate. */

#include "plasmasim/fields/CurrentField.hpp"

#include <acclib/algorithms/TypeConvert.hpp>
#include <acclib/device/Reduce.hpp>
#include <acclib/fields/operations/BorderAccumulate.hpp>
#include <acclib/fields/operations/GuardToBufferCopy.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/DataAccessorDim1.hpp>
#include <acclib/memory/boxes/DataAccessorUnaryMap.hpp>

namespace plasmasim::devcheck
{
    void exchangeGrid(CurrentField::Buffer& buffer, uint32_t const exchangeMode)
    {
        acclib::fields::operations::GuardToBufferCopy{}(buffer, TileCellSize{}, exchangeMode);
        acclib::fields::operations::BorderAccumulate{}(buffer, TileCellSize{}, exchangeMode);
    }

    template<typename T_Item>
    struct SquaredWide
    {
        using result = typename acclib::algorithms::precisionConvert::TypeConvert<scalar_64, T_Item>::result;

        HOST_DEVICE_INLINE result operator()(T_Item const& value) const
        {
            return acclib::algorithms::precisionConvert::precisionConvert<scalar_64>(value * value);
        }
    };

    vec3_64 reduceGrid(acclib::device::Reduce& reducer, CurrentField& field)
    {
        using WideBox = acclib::DataAccessorUnaryMap<CurrentField::FieldViewType, SquaredWide>;
        NdVector<spatialDims> const core = field.getCellLayout().coreExtentND();
        WideBox wide(field.getDeviceView().shift(field.getCellLayout().guardExtentND()));
        acclib::DataAccessorDim1<WideBox> line(wide, core);
        return reducer(acclib::math::operation::Add(), line, core.componentProduct());
    }
}
