

#pragma once

#include "plasmasim/param/physicalConstants_param.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct FlowSlowParam
            {
                static constexpr scalar_64 gamma = 1.00005;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using SetSlowFlow = singlePtcl::BulkFlow<FlowSlowParam, acclib::math::operation::Assign>;

            struct FlowFastParam
            {
                static constexpr scalar_64 gamma = 1.00125;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using SetFastFlow = singlePtcl::BulkFlow<FlowFastParam, acclib::math::operation::Assign>;

            struct ThermalParamElectrons
            {
                static constexpr scalar_64 temperature
                    = sim.si.conv().jouleToElectronVolt(
                          sim.si.getLeptonMass() * sim.si.getLightVelocity() * sim.si.getLightVelocity())
                      * 0.0002;
            };

            using AddThermalElectrons = singlePtcl::ThermalSpread<ThermalParamElectrons>;

            struct ThermalParamIons
            {
                static constexpr scalar_64 temperature
                    = sim.si.conv().jouleToElectronVolt(
                          sim.si.getLeptonMass() * sim.si.getLightVelocity() * sim.si.getLightVelocity())
                      * 0.02;
            };

            using AddThermalIons = singlePtcl::ThermalSpread<ThermalParamIons>;


            using IonChargeSingle = singlePtcl::IonChargeSetter<1u>;

            using IonChargeTriple = singlePtcl::IonChargeSetter<3u>;

        }

        namespace placement
        {
            template<uint32_t numPtcls>
            struct VertexPlacementParam
            {
                static constexpr uint32_t macroPerCellCount = numPtcls;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using CellVertex100ppc = SinglePositionImpl<VertexPlacementParam<NOMINAL_PARTICLES_PER_VOXEL>>;
            using CellVertex1000ppc = SinglePositionImpl<VertexPlacementParam<10u * NOMINAL_PARTICLES_PER_VOXEL>>;

        }

    }
}
