
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/misc/Rng.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

#include <string>
#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace generic
            {
                namespace acc
                {
                    template<typename T_Callable, typename T_RandomType>
                    struct RandomizedFunctor : private T_Callable
                    {
                        using Functor = T_Callable;
                        using RandomType = T_RandomType;

                        HOST_DEVICE_INLINE RandomizedFunctor(Functor const& functor, RandomType const& rng) : T_Callable(functor), m_rng(rng)
                        {
                        }

                        template<typename T_ParticleRef, typename T_Executor>
                        HOST_DEVICE_INLINE void operator()(T_Executor const&, T_ParticleRef& particle)
                        {
                            Functor::operator()(m_rng, particle);
                        }

                        template<typename T_ParticleRef>
                        HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
                        {
                            return Functor::template macroCountForCell<T_ParticleRef>(expectedPartsPerCell);
                        }

                    private:
                        RandomType m_rng;
                    };
                }

                template<typename T_Callable, typename T_Sampler>
                struct RandomizedFunctor
                    : protected T_Callable
                    , private plasmasim::particles::functor::misc::Rng<T_Sampler>
                {
                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = RandomizedFunctor;
                    };

                    using RandomStreamFunctor = plasmasim::particles::functor::misc::Rng<T_Sampler>;

                    using Functor = T_Callable;
                    using Distribution = T_Sampler;

                    template<typename LazyFunctor = Functor>
                    HOST_INLINE RandomizedFunctor(
                        uint32_t currentStep,
                        std::enable_if_t<
                            !std::is_default_constructible_v<LazyFunctor>
                            && std::is_constructible_v<LazyFunctor, uint32_t>>* = 0)
                        : Functor(currentStep)
                        , RandomStreamFunctor(currentStep)
                    {
                    }

                    template<typename LazyFunctor = Functor>
                    HOST_INLINE RandomizedFunctor(
                        uint32_t currentStep,
                        std::enable_if_t<std::is_default_constructible_v<LazyFunctor>>* = 0)
                        : Functor()
                        , RandomStreamFunctor(currentStep)
                    {
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, NdVector<spatialDims> const& localTileCellOffset)
                        const
                    {
                        auto const rng = (*static_cast<RandomStreamFunctor const*>(this))(worker, localTileCellOffset);

                        return acc::RandomizedFunctor<Functor, std::decay_t<decltype(rng)>>(
                            *static_cast<Functor const*>(this),
                            rng);
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return std::string("FreeRNG");
                    }
                };

            }
        }
    }
}
