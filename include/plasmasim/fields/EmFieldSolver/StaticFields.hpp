
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/StaticFields_iface.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/types.hpp>

#include <cstdint>
#include <limits>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            class None : public IManagedData
            {
            private:
                using TileCellSize = TilingDesc::TileCellSize;

            public:
                using MeshCellKind = fields::StaggeredCell;

                None(TilingDesc)
                {
                }

                void update_preCurrent(uint32_t)
                {
                }

                template<uint32_t T_region>
                void accumulateCurrent()
                {
                }

                void update_postCurrent(uint32_t)
                {
                }

                static acclib::traits::PropertyTree describeProperties()
                {
                    acclib::traits::PropertyTree propertyList("name", "none");
                    return propertyList;
                }

                static std::string getName()
                {
                    return "FieldSolverNone";
                }

                void synchronize() override {};

                DatasetKey getSimDataId() override
                {
                    return getName();
                }
            };

            template<typename T_DeferTag>
            struct StepLimitChecker<None, T_DeferTag>
            {
                scalar_X operator()() const
                {
                    return std::numeric_limits<scalar_X>::infinity();
                }
            };

        }
    }

    namespace traits
    {
        template<typename T_GridQuantity>
        struct HaloOf<plasmasim::fields::emSchemes::None, T_GridQuantity>
        {
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;
            using UpperHalo = LowerHalo;
        };
    }

}
