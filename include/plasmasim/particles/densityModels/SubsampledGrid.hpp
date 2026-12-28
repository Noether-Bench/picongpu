
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/densityModels/SubsampledGrid_iface.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<uint32_t... Args>
        struct SubsampledGridImpl<acclib::math::CT::UInt32<Args...>>
        {
            using RawStrideCells = acclib::math::CT::UInt32<Args...>;
            using StrideCells = typename acclib::math::CT::truncateTo<RawStrideCells, spatialDims>::type;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = SubsampledGridImpl<RawStrideCells>;
            };

            HOST_INLINE
            SubsampledGridImpl(uint32_t)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                auto const cellModStride(absoluteCellOffset % precisionConvert<int>(StrideCells::toRuntimeVector()));

                bool const isSeeded(cellModStride == NdVector<spatialDims>::create(0));

                scalar_X const weightCompensation(precisionConvert<scalar_X>(StrideCells::toRuntimeVector().componentProduct()));

                scalar_X result(0.0);
                if(isSeeded)
                    result = weightCompensation;

                return result;
            }
        };
    }
}
