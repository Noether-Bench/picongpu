
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/generic/RandomizedFunctor_iface.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/particles/functor/misc/Rng.hpp"

#include <string>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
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

                        template<typename T_ParticleRef, typename... T_Args, typename T_Executor>
                        HOST_DEVICE_INLINE bool operator()(T_Executor const&, T_ParticleRef const& particle)
                        {
                            bool const isValid = particle.isHandleLive();

                            return isValid && Functor::operator()(m_rng, particle);
                        }

                    private:
                        RandomType m_rng;
                    };
                }

                template<typename T_Callable, typename T_Sampler>
                struct RandomizedFunctor
                    : protected functor::User<T_Callable>
                    , private plasmasim::particles::functor::misc::Rng<T_Sampler>
                {
                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = RandomizedFunctor;
                    };

                    using RandomStreamFunctor = plasmasim::particles::functor::misc::Rng<T_Sampler>;

                    using Functor = functor::User<T_Callable>;
                    using Distribution = T_Sampler;

                    HOST_INLINE RandomizedFunctor(uint32_t currentStep, IdCounter idCounter)
                        : Functor(currentStep, idCounter)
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
                        return Functor::name;
                    }

                    static constexpr bool isRepeatable = Functor::isRepeatable;
                };

            }
        }
    }
}
