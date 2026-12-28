
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/particles/functor/misc/Rng.hpp"
#include "plasmasim/particles/functor/misc/GlobalOriginFunctor.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/OriginAwareFunctor_iface.hpp"

#include <string>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace singlePtcl
            {
                namespace acc
                {
                    template<typename T_Callable, typename T_RandomType>
                    struct CellOffsetWithRng : private T_Callable
                    {
                        using Functor = T_Callable;
                        using RandomType = T_RandomType;

                        HOST_DEVICE_INLINE CellOffsetWithRng(
                            Functor const& functor,
                            NdVector<spatialDims> const& tileCellToLocalOriginCellOffset,
                            RandomType const& rng)
                            : T_Callable(functor)
                            , m_tileCellToLocalOriginCellOffset(tileCellToLocalOriginCellOffset)
                            , m_rng(rng)
                        {
                        }

                        template<typename T_ParticleRef, typename T_Executor>
                        HOST_DEVICE_INLINE void operator()(T_Executor const&, T_ParticleRef& particle)
                        {
                            NdVector<spatialDims> const cellInTileCell = acclib::math::linearToNdCoords(
                                TileCellSize::toRuntimeVector(),
                                static_cast<int>(particle[cellInTile_]));
                            Functor::operator()(m_tileCellToLocalOriginCellOffset + cellInTileCell, m_rng, particle);
                        }

                    private:
                        NdVector<spatialDims> const m_tileCellToLocalOriginCellOffset;
                        RandomType m_rng;
                    };
                }

                template<typename T_Callable, typename T_Sampler>
                struct CellOffsetWithRng
                    : protected functor::User<T_Callable>
                    , private functor::misc::GlobalOriginFunctor
                    , private functor::misc::Rng<T_Sampler>
                {
                    using OriginOffsetFunctor = functor::misc::GlobalOriginFunctor;
                    using Functor = functor::User<T_Callable>;

                    using RandomStreamFunctor = functor::misc::Rng<T_Sampler>;
                    using Distribution = T_Sampler;

                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = CellOffsetWithRng;
                    };

                    HOST_INLINE CellOffsetWithRng(uint32_t currentStep, IdCounter idCounter)
                        : Functor(currentStep, idCounter)
                        , OriginOffsetFunctor(currentStep)
                        , RandomStreamFunctor(currentStep)
                    {
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, NdVector<spatialDims> const& localTileCellOffset)
                        const
                    {
                        auto& originOffsetFunctor = *static_cast<OriginOffsetFunctor const*>(this);
                        auto const rng = (*static_cast<RandomStreamFunctor const*>(this))(worker, localTileCellOffset);
                        return acc::CellOffsetWithRng<Functor, std::decay_t<decltype(rng)>>(
                            *static_cast<Functor const*>(this),
                            originOffsetFunctor(worker, localTileCellOffset),
                            rng);
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return Functor::name;
                    }
                };

            }
        }
    }
}
