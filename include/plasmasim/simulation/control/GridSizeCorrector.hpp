
#pragma once

#include "plasmasim/fields/sponge.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/mpi/MpiStructDescriptor.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>

#include <array>
#include <numeric>
#include <stdexcept>

namespace plasmasim
{
    class GridSizeCorrector
    {
    public:
        GridSizeCorrector(
            NdVector<spatialDims> const& numDevices,
            NdVector<spatialDims> const& devicePosition,
            NdVector<spatialDims> const& wrapsAxis,
            bool const windowScrolling)
            : m_deviceCounts(numDevices)
            , m_devicePosition(devicePosition)
            , m_periodicAxes(wrapsAxis)
            , m_hasMovingWindow(windowScrolling)
            , m_isOriginDevice(devicePosition == NdVector<spatialDims>::create(0))
        {
        }

        void operator()(
            NdVector<spatialDims>& wholeDomainCells,
            NdVector<spatialDims>& localPatchSize,
            NdVector<spatialDims>& subDomainOrigin);

        void setCheckOnly()
        {
            m_checkOnly = true;
        }

    private:
        void updateLocalGridOffset(size_t const dim);
        void alignToTileMultiple(size_t const dim);
        void minThreeTileCells(size_t const dim);
        void enforceAbsorberMinimum(size_t const dim);
        void computeLocalExtent(size_t const dim);
        void computeGlobalExtent(size_t const dim);
        void reportAdjustment(
            size_t const dim,
            std::string const& msg,
            int const currentSize,
            int const suggestedSize,
            std::string trailingNote = "") const;

        NdVector<spatialDims> m_globalExtent;
        NdVector<spatialDims> m_localGridSize;
        NdVector<spatialDims> m_subDomainOrigin;
        NdVector<spatialDims> const m_deviceCounts;
        NdVector<spatialDims> const m_devicePosition;
        NdVector<spatialDims> const m_periodicAxes;
        bool const m_hasMovingWindow;
        bool const m_isOriginDevice;

        bool m_checkOnly = false;
    };

    inline void GridSizeCorrector::operator()(
        NdVector<spatialDims>& wholeDomainCells,
        NdVector<spatialDims>& localPatchSize,
        NdVector<spatialDims>& subDomainOrigin)
    {
        m_globalExtent = wholeDomainCells;
        m_localGridSize = localPatchSize;

        for(uint32_t d = 0; d < spatialDims; ++d)
        {
            alignToTileMultiple(d);
            minThreeTileCells(d);
            enforceAbsorberMinimum(d);
            computeGlobalExtent(d);
            updateLocalGridOffset(d);
        }

        if(wholeDomainCells != m_globalExtent || localPatchSize != m_localGridSize)
        {
            std::cout << " new grid size (global|local|offset): " << m_globalExtent.toString() << "|"
                      << m_localGridSize.toString() << "|" << m_subDomainOrigin.toString() << std::endl;
        }

        wholeDomainCells = m_globalExtent;
        localPatchSize = m_localGridSize;
        subDomainOrigin = m_subDomainOrigin;
    }

    inline void GridSizeCorrector::reportAdjustment(
        size_t const dim,
        std::string const& msg,
        int const currentSize,
        int const suggestedSize,
        std::string trailingNote) const
    {
        std::array<char, 3> const axisLetters = {{'x', 'y', 'z'}};

        if(m_checkOnly)
            throw std::runtime_error(
                std::string("Dimension ") + axisLetters[dim] + ": " + msg + " Suggestion: set "
                + std::to_string(currentSize) + " to " + std::to_string(suggestedSize) + trailingNote);
        else
            std::cout << "Dimension " << axisLetters[dim] << ": " << msg << " Auto adjust from " << currentSize
                      << " to " << suggestedSize << trailingNote << std::endl;
    }

    inline void GridSizeCorrector::alignToTileMultiple(size_t const dim)
    {
        int const tileEdgeCells = TileCellSize::toRuntimeVector()[dim];
        int const alignedLocalSize = ((m_localGridSize[dim] + tileEdgeCells - 1) / tileEdgeCells) * tileEdgeCells;

        if(alignedLocalSize != m_localGridSize[dim])
        {
            reportAdjustment(
                dim,
                "Local grid size is not a multiple of tilecell size.",
                m_localGridSize[dim],
                alignedLocalSize);

            m_localGridSize[dim] = alignedLocalSize;
        }
    }

    inline void GridSizeCorrector::minThreeTileCells(size_t const dim)
    {
        int numTiles = m_localGridSize[dim] / TileCellSize::toRuntimeVector()[dim];

        if(numTiles < 3)
        {
            int minimalLocalSize = 3 * TileCellSize::toRuntimeVector()[dim];
            reportAdjustment(
                dim,
                "Local grid size is not containing at least 3 supercells.",
                m_localGridSize[dim],
                minimalLocalSize);

            m_localGridSize[dim] = minimalLocalSize;
        }
    }

    inline void GridSizeCorrector::enforceAbsorberMinimum(size_t const dim)
    {
        int alignedLocalSize = m_localGridSize[dim];

        bool const axisWraps = m_periodicAxes[dim];
        bool const isOuterDevice = (m_devicePosition[dim] == 0 || m_devicePosition[dim] == m_deviceCounts[dim] - 1);
        if(axisWraps || !isOuterDevice)
            return;

        auto const& sponge = fields::sponge::FieldEdgeDamping::get();
        auto const absorberDepth = sponge.getWholeDomainThickness();
        size_t boundary = m_devicePosition[dim] == 0u ? 0u : 1u;
        int absorberCellLimit = absorberDepth(dim, boundary);

        if(m_hasMovingWindow && dim == 1u)
        {
            absorberCellLimit
                = static_cast<int>(std::max(absorberDepth(dim, 0), absorberDepth(dim, 1)));
        }

        if(m_deviceCounts[dim] == 1)
            absorberCellLimit = absorberDepth(dim, 0) + absorberDepth(dim, 1);

        if(m_localGridSize[dim] < absorberCellLimit)
        {
            int const tileEdgeCells = TileCellSize::toRuntimeVector()[dim];
            alignedLocalSize = ((absorberCellLimit + tileEdgeCells - 1) / tileEdgeCells) * tileEdgeCells;
        }

        if(alignedLocalSize != m_localGridSize[dim])
        {
            reportAdjustment(
                dim,
                "Local grid size must fit the sponge.",
                m_localGridSize[dim],
                alignedLocalSize,
                "\nWarning: the adjustment probably lead to domain fully or almost fully covered by sponge. "
                "Please check if this is an intended effect for your setup");

            m_localGridSize[dim] = alignedLocalSize;
        }
    }

    inline void GridSizeCorrector::computeGlobalExtent(size_t const dim)
    {
        uint64_t adjustedGlobalSize = 0u;

        computeLocalExtent(dim);

        if(m_hasMovingWindow && dim == 1u)
        {
            adjustedGlobalSize = static_cast<uint64_t>(m_localGridSize[dim] * m_deviceCounts[dim]);
        }
        else
        {
            auto localPatchSize = static_cast<uint64_t>(m_localGridSize[dim]);
            acclib::mpi::MPISubgroupReducer reduceHandle;
            reduceHandle(
                acclib::math::operation::Add(),
                &adjustedGlobalSize,
                &localPatchSize,
                1,
                acclib::mpi::reductionStrategies::ReduceToAll());
            adjustedGlobalSize /= static_cast<uint64_t>(m_deviceCounts.componentProduct() / m_deviceCounts[dim]);
        }

        if(m_isOriginDevice && adjustedGlobalSize != static_cast<uint64_t>(m_globalExtent[dim]))
        {
            reportAdjustment(dim, "Invalid global grid size.", m_globalExtent[dim], adjustedGlobalSize);
        }

        m_globalExtent[dim] = static_cast<int>(adjustedGlobalSize);
    }

    inline void GridSizeCorrector::computeLocalExtent(size_t const dim)
    {
        if(m_hasMovingWindow && dim == 1u)
        {
            acclib::mpi::MPISubgroupReducer reduceHandle;

            int maxSizeAcrossRanks;
            reduceHandle(
                acclib::math::operation::Max(),
                &maxSizeAcrossRanks,
                &m_localGridSize[dim],
                1,
                acclib::mpi::reductionStrategies::ReduceToAll());

            int minSizeAcrossRanks;
            reduceHandle(
                acclib::math::operation::Min(),
                &minSizeAcrossRanks,
                &m_localGridSize[dim],
                1,
                acclib::mpi::reductionStrategies::ReduceToAll());

            if(m_isOriginDevice && maxSizeAcrossRanks != minSizeAcrossRanks)
            {
                reportAdjustment(
                    dim,
                    "Local grid size must be equal for all devices because moving window is enabled.",
                    m_localGridSize[dim],
                    maxSizeAcrossRanks);
            }

            m_localGridSize[dim] = maxSizeAcrossRanks;
        }
    }

    inline void GridSizeCorrector::updateLocalGridOffset(size_t const dim)
    {
        acclib::DomainDecomposer<spatialDims>& gc = acclib::Environment<spatialDims>::get().DomainDecomposer();

        int rankAxisIndex(gc.getRankCoord()[dim]);
        int mpiRankCount = gc.getWorldSize();

        std::vector<int> rankCoordinates(mpiRankCount);
        REQUIRE_MPI_SUCCESS(MPI_Allgather(
            &rankAxisIndex,
            1,
            MPI_INT,
            rankCoordinates.data(),
            1,
            MPI_INT,
            gc.getCommLink().getCartComm()));

        std::vector<uint64_t> gatheredLocalSizes(mpiRankCount);
        auto localSizeUnsigned = static_cast<uint64_t>(m_localGridSize[dim]);
        REQUIRE_MPI_SUCCESS(MPI_Allgather(
            &localSizeUnsigned,
            1,
            MPI_UINT64_T,
            gatheredLocalSizes.data(),
            1,
            MPI_UINT64_T,
            gc.getCommLink().getCartComm()));

        uint64_t offset = std::inner_product(
            rankCoordinates.begin(),
            rankCoordinates.end(),
            gatheredLocalSizes.begin(),
            uint64_t{0u},
            [](uint64_t sum, uint64_t size) { return sum + size; },
            [rankAxisIndex](int coordinate, uint64_t size) { return coordinate < rankAxisIndex ? size : uint64_t{0u}; });

        offset /= static_cast<uint64_t>(m_deviceCounts.componentProduct() / m_deviceCounts[dim]);
        m_subDomainOrigin[dim] = static_cast<int>(offset);
    }

}
