
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"

#    include <string>
#    include <vector>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        class MeshAttributeSetter
        {
        private:
            static std::vector<scalar_64> buildGlobalGridOffset(uint32_t currentStep);
            static std::vector<scalar_X> buildCellSpacing();
            static std::vector<std::string> buildAxisNames();

        public:
            static constexpr ::openPMD::UnitDimension siBaseDimensions[7]
                = {::openPMD::UnitDimension::L,
                   ::openPMD::UnitDimension::M,
                   ::openPMD::UnitDimension::T,
                   ::openPMD::UnitDimension::I,
                   ::openPMD::UnitDimension::theta,
                   ::openPMD::UnitDimension::N,
                   ::openPMD::UnitDimension::J};

            std::vector<std::string> m_axisNames = buildAxisNames();
            ::openPMD::Mesh::DataOrder m_memoryLayout = ::openPMD::Mesh::DataOrder::C;
            ::openPMD::Mesh::Geometry m_coordinateSystem = ::openPMD::Mesh::Geometry::cartesian;
            std::vector<scalar_64> m_globalGridOffset;
            std::vector<scalar_X> m_cellSpacing = buildCellSpacing();
            double m_lengthUnitSI = sim.unit.length();
            scalar_X m_timeShift = 0.;
            std::map<::openPMD::UnitDimension, double> m_unitExponents{};

            std::vector<scalar_X> m_componentStagger = std::vector<scalar_X>(spatialDims, 0.5);
            double m_unitScaleSI = 1.0;

            MeshAttributeSetter(uint32_t currentStep);

            MeshAttributeSetter const& operator()(::openPMD::Mesh& mesh) const;

            MeshAttributeSetter const& operator()(::openPMD::MeshRecordComponent& dataset) const;
        };


        inline std::vector<std::string> MeshAttributeSetter::buildAxisNames()
        {
            using name_list_t = std::vector<std::string>;
            return spatialDims == AXES2 ? name_list_t{"y", "x"} : name_list_t{"z", "y", "x"};
        }

        inline std::vector<scalar_X> MeshAttributeSetter::buildCellSpacing()
        {
            std::vector<scalar_X> gridSpacing(spatialDims, 0.0);
            for(uint32_t d = 0; d < spatialDims; ++d)
            {
                gridSpacing.at(spatialDims - 1 - d) = sim.scaledUnits.getCellExtent()[d];
            }
            return gridSpacing;
        }

        inline std::vector<scalar_64> MeshAttributeSetter::buildGlobalGridOffset(uint32_t currentStep)
        {
            std::vector<scalar_64> gridGlobalOffset;
            auto windowRef = WindowSlider::sharedInstance().computeWindow(currentStep);
            gridGlobalOffset = std::vector<scalar_64>(spatialDims);
            NdVector<spatialDims> globalWindowShift;
            acclib::Selection<spatialDims> const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
            uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
            globalWindowShift.y() += slideCount * ownedDomain.size.y();
            for(uint32_t d = 0; d < spatialDims; ++d)
            {
                gridGlobalOffset.at(spatialDims - 1 - d)
                    = scalar_64(sim.scaledUnits.getCellExtent()[d])
                      * scalar_64(windowRef.globalDimensions.offset[d] + globalWindowShift[d]);
            }
            return gridGlobalOffset;
        }

        inline MeshAttributeSetter::MeshAttributeSetter(uint32_t currentStep)
            : m_globalGridOffset{buildGlobalGridOffset(currentStep)}
        {
        }

        inline MeshAttributeSetter const& MeshAttributeSetter::operator()(::openPMD::Mesh& mesh) const
        {
            mesh.setAxisLabels(m_axisNames);
            mesh.setDataOrder(m_memoryLayout);
            mesh.setGeometry(m_coordinateSystem);
            mesh.setGridGlobalOffset(m_globalGridOffset);
            mesh.setGridSpacing(m_cellSpacing);
            mesh.setGridUnitSI(m_lengthUnitSI);
            mesh.setTimeOffset(m_timeShift);
            mesh.setUnitDimension(m_unitExponents);
            if(mesh.scalar())
            {
                (*this)(static_cast<::openPMD::MeshRecordComponent&>(mesh));
            }
            return *this;
        }

        inline MeshAttributeSetter const& MeshAttributeSetter::operator()(::openPMD::MeshRecordComponent& dataset) const
        {
            dataset.setPosition(m_componentStagger);
            dataset.setUnitSI(m_unitScaleSI);
            return *this;
        }
    }
}

#endif
