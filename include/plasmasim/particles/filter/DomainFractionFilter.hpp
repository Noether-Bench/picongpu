
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/DomainFractionFilter_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            namespace acc
            {
                template<typename T_Settings>
                struct DomainFractionFilter
                {
                    using Params = T_Settings;

                    HOST_DEVICE_INLINE DomainFractionFilter(
                        NdVector<spatialDims> const& subDomainOrigin,
                        NdVector<spatialDims> const& wholeDomainCells,
                        NdVector<spatialDims> const& localTileOffset)
                        : m_subDomainOrigin(subDomainOrigin)
                        , m_globalExtent(wholeDomainCells)
                        , m_localTileCellOffset(localTileOffset)
                    {
                    }

                    template<typename T_Executor, typename T_ParticleRef>
                    HOST_DEVICE_INLINE bool operator()(T_Executor const&, T_ParticleRef const& particle)
                    {
                        if(particle.isHandleLive())
                        {
                            using TileCellSize = typename T_ParticleRef::TileCellSize;
                            NdVector<spatialDims> globalTileCellOffset
                                = m_subDomainOrigin + (m_localTileCellOffset * TileCellSize::toRuntimeVector());
                            return isWithinFractionBounds(particle, globalTileCellOffset);
                        }
                        return false;
                    }

                private:
                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE bool isWithinFractionBounds(
                        T_ParticleRef const& particle,
                        NdVector<spatialDims> const& globalTileCellOffset) const
                    {
                        using TileCellSize = typename T_ParticleRef::TileCellSize;

                        int const cellInTileIdx = particle[cellInTile_];
                        NdVector<spatialDims> const cellInTileCell
                            = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), cellInTileIdx);
                        NdVector<spatialDims> const particleGlobalCell(globalTileCellOffset + cellInTileCell);

                        scalar_X const normalizedPosition = scalar_X(particleGlobalCell[Params::dimension])
                                                         / scalar_X(m_globalExtent[Params::dimension]);

                        return (Params::lowerBound <= normalizedPosition && normalizedPosition < Params::upperBound);
                    }

                    NdVector<spatialDims> const m_subDomainOrigin;
                    NdVector<spatialDims> const m_globalExtent;
                    NdVector<spatialDims> const m_localTileCellOffset;
                };

            }

            template<typename T_Settings>
            struct DomainFractionFilter
            {
                using Params = T_Settings;

                template<typename T_SpeciesArg>
                struct apply
                {
                    using type = DomainFractionFilter;
                };

                HOST_INLINE DomainFractionFilter()
                {
                    GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    wholeDomainCells = gridPartition.getGlobalRegion().size;
                    subDomainOrigin = gridPartition.getLocalRegion().offset;
                }

                template<typename T_Executor>
                HOST_DEVICE_INLINE acc::DomainFractionFilter<Params> operator()(
                    T_Executor const& worker,
                    NdVector<spatialDims> const& localTileOffset) const
                {
                    return acc::DomainFractionFilter<Params>(
                        subDomainOrigin,
                        wholeDomainCells,
                        localTileOffset);
                }

                HOST_INLINE static std::string getName()
                {
                    return T_Settings::name;
                }

                static constexpr bool isRepeatable = true;

                NdVector<spatialDims> subDomainOrigin;
                NdVector<spatialDims> wholeDomainCells;
            };

        }
    }
}
