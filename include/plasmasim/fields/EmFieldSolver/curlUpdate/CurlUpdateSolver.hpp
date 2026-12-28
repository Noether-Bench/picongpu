
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlUpdateBase.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/traits/GetPropertyTree.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_ECurlOp, typename T_BCurlOp>
            class CURLSTEP
                : public curlStep::CurlBase<T_ECurlOp, T_BCurlOp>
                , public IManagedData
            {
            public:
                using Base = curlStep::CurlBase<T_ECurlOp, T_BCurlOp>;

                using MeshCellKind = fields::StaggeredCell;

                CURLSTEP(TilingDesc const cellSetup) : Base(cellSetup)
                {
                }

                void update_preCurrent(uint32_t const currentStep)
                {
                    this->preCurrentUpdate(static_cast<scalar_X>(currentStep));
                }

                template<uint32_t T_region>
                void accumulateCurrent()
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                    constexpr scalar_X boostCoefficient = -(1.0_X / sim.scaledUnits.getPermittivity()) * sim.scaledUnits.getStepSize();
                    this->template accumulateCurrentImpl<T_region>(currentDensityField.getDeviceView(), boostCoefficient);
                }

                void update_postCurrent(uint32_t const currentStep)
                {
                    this->postCurrentUpdate(static_cast<scalar_X>(currentStep));
                }

                static acclib::traits::PropertyTree describeProperties()
                {
                    acclib::traits::PropertyTree propertyList("name", "CURLSTEP");
                    return propertyList;
                }

                static std::string getName()
                {
                    return "FieldSolverFDTD";
                }

                void synchronize() override {};

                DatasetKey getSimDataId() override
                {
                    return getName();
                }
            };

        }
    }

    namespace traits
    {
        template<typename T_ECurlOp, typename T_BCurlOp>
        struct HaloOf<fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>, MagneticField>
        {
            using LowerHalo = typename T_BCurlOp::LowerHalo;
            using UpperHalo = typename T_BCurlOp::UpperHalo;
        };

        template<typename T_ECurlOp, typename T_BCurlOp>
        struct HaloOf<fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>, ElectricField>
        {
            using LowerHalo = typename T_ECurlOp::LowerHalo;
            using UpperHalo = typename T_ECurlOp::UpperHalo;
        };

        template<typename T_ECurlOp, typename T_BCurlOp>
        struct HaloOf<fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>>
        {
        private:
            using FieldUpdater = fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>;

        public:
            using LowerHalo = typename acclib::math::CT::max<
                typename LowerExtentOf<FieldUpdater, MagneticField>::type,
                typename LowerExtentOf<FieldUpdater, ElectricField>::type>::type;
            using UpperHalo = typename acclib::math::CT::max<
                typename traits::UpperExtentOf<FieldUpdater, MagneticField>::type,
                typename traits::UpperExtentOf<FieldUpdater, ElectricField>::type>::type;
        };


    }
}
