#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        template<typename T_ParticleRef>
        HOST_DEVICE_INLINE int moveToNeighbourCell(T_ParticleRef& particle, NdVector<spatialDims> dir)
        {
            using TVec = TilingDesc::TileCellSize;

            int const cellInTileIdx = particle[cellInTile_];
            NdVector<TVec::dim> const tileExtent = TVec::toRuntimeVector();

            NdVector<TVec::dim> particleCellCoord = acclib::math::linearToNdCoords(tileExtent, cellInTileIdx);
            particleCellCoord += dir;

            int neighbourMask = 1;
            uint32_t exchangeMode = 1;
            for(uint32_t i = 0; i < spatialDims; ++i)
            {
                if(precisionConvert<uint32_t>(particleCellCoord[i]) < precisionConvert<uint32_t>(tileExtent[i]))
                    dir[i] = 0;
                particleCellCoord[i] -= dir[i] * tileExtent[i];

                neighbourMask += (dir[i] == -1 ? 2 : dir[i]) * exchangeMode;
                exchangeMode *= 3;
            }
            particle[cellInTile_] = acclib::math::linearize(tileExtent, particleCellCoord);
            return neighbourMask;
        }

        template<typename T_ParticleRef>
        HOST_DEVICE_INLINE bool relocateParticle(T_ParticleRef& particle, vecD_X targetPos)
        {

#if (ALPAKA_COMP_HIP)

            volatile
#else
            constexpr
#endif
                auto shift
                = 0.5_X;
            vecD_X pos = targetPos - shift;

            NdVector<spatialDims> dir;

            for(uint32_t i = 0; i < spatialDims; ++i)
            {
                scalar_X crossDir = 0.0_X;

                if(pos[i] < -0.5_X)
                    crossDir = -1.0_X;
                if(pos[i] >= 0.5_X)
                    crossDir = 1.0_X;

                pos[i] -= crossDir;
                particle[position_][i] = pos[i] + shift;
                dir[i] = precisionConvert<int>(crossDir);
            }

            int newExchangeMask = 1;

            if(dir != NdVector<spatialDims>::create(0))
            {
                newExchangeMask = moveToNeighbourCell(particle, dir);
                if(newExchangeMask >= 2)
                    particle[multiplicityTag_] = newExchangeMask;
            }
            return newExchangeMask >= 2;
        }

    }
}
