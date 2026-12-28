

#pragma once

#include "plasmasim/param/physicalConstants_param.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/random/distributions/Uniform.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct Flow200keVParam
            {
                static constexpr scalar_64 gamma = 1.39139;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using Set200keVFlow = singlePtcl::BulkFlow<Flow200keVParam, acclib::math::operation::Assign>;

            struct ThermalParamElectrons
            {
                static constexpr scalar_64 temperature
                    = sim.si.conv().jouleToElectronVolt(
                          sim.si.getLeptonMass() * sim.si.getLightVelocity() * sim.si.getLightVelocity())
                      * 0.2;
            };

            using AddThermalElectrons = singlePtcl::ThermalSpread<ThermalParamElectrons>;

            struct ThermalParamIons
            {
                static constexpr scalar_64 temperature
                    = sim.si.conv().jouleToElectronVolt(
                          sim.si.getLeptonMass() * sim.si.getLightVelocity() * sim.si.getLightVelocity())
                      * 0.18;
            };

            using AddThermalIons = singlePtcl::ThermalSpread<ThermalParamIons>;

            using SinglyIonized = singlePtcl::IonChargeSetter<1u>;

        }

        namespace placement
        {
            template<uint32_t numPtcls>
            struct VertexPlacementParam
            {
                static constexpr uint32_t macroPerCellCount = numPtcls;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using CellVertex1000ppc = SinglePositionImpl<VertexPlacementParam<NOMINAL_PARTICLES_PER_VOXEL>>;
            using CellVertex5000ppc = SinglePositionImpl<VertexPlacementParam<5u * NOMINAL_PARTICLES_PER_VOXEL>>;

        }

    }
}
