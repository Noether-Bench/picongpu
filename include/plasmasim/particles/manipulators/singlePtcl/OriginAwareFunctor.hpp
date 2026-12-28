
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/User.hpp"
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
                    template<typename T_Callable>
                    struct OriginAwareFunctor : private T_Callable
                    {
                        using Functor = T_Callable;

                        HOST_DEVICE_INLINE OriginAwareFunctor(
                            Functor const& functor,
                            NdVector<spatialDims> const& tileCellToLocalOriginCellOffset)
                            : T_Callable(functor)
                            , m_tileCellToLocalOriginCellOffset(tileCellToLocalOriginCellOffset)
                        {
                        }

                        template<typename T_ParticleRef, typename T_Executor>
                        HOST_DEVICE_INLINE void operator()(T_Executor const&, T_ParticleRef& particle)
                        {
                            NdVector<spatialDims> const cellInTileCell = acclib::math::linearToNdCoords(
                                TileCellSize::toRuntimeVector(),
                                static_cast<int>(particle[cellInTile_]));
                            Functor::operator()(m_tileCellToLocalOriginCellOffset + cellInTileCell, particle);
                        }

                    private:
                        NdVector<spatialDims> const m_tileCellToLocalOriginCellOffset;
                    };
                }

                template<typename T_Callable>
                struct OriginAwareFunctor
                    : protected functor::User<T_Callable>
                    , private functor::misc::GlobalOriginFunctor
                {
                    using OriginOffsetFunctor = functor::misc::GlobalOriginFunctor;
                    using Functor = functor::User<T_Callable>;

                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = OriginAwareFunctor;
                    };

                    HOST_INLINE OriginAwareFunctor(uint32_t currentStep, IdCounter idCounter)
                        : Functor(currentStep, idCounter)
                        , OriginOffsetFunctor(currentStep)
                    {
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, NdVector<spatialDims> const& localTileCellOffset)
                        const -> acc::OriginAwareFunctor<Functor>
                    {
                        auto& originOffsetFunctor = *static_cast<OriginOffsetFunctor const*>(this);
                        return acc::OriginAwareFunctor<Functor>(
                            *static_cast<Functor const*>(this),
                            originOffsetFunctor(worker, localTileCellOffset));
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
