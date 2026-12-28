
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/placement/strategies/Stochastic.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

#include <acclib/algorithms/math/Constants.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct StochasticFluctuatingImpl : public StochasticImpl<T_ParamHolder>
                {
                    using Base = StochasticImpl<T_ParamHolder>;

                    template<typename T_RandomGenerator, typename T_ParticleRef>
                    HOST_DEVICE_INLINE void operator()(T_RandomGenerator& rng, T_ParticleRef& particle)
                    {
                        if(!m_weightDrawn)
                        {
                            ACCLIB_CASSERT_MSG(
                                __RandomBinomialImpl_numParticlesPerCell_must_be_at_least_8,
                                T_ParamHolder::macroPerCellCount >= 8);
                            auto const s = math::sqrt(static_cast<scalar_X>(T_ParamHolder::macroPerCellCount));
                            auto const z = drawNormalDeviate(rng);
                            this->m_macroWeight /= (1.0_X + z / s);
                            auto const weightFloor = MIN_MACRO_WEIGHT;
                            this->m_macroWeight = math::max(this->m_macroWeight, weightFloor);
                            m_weightDrawn = true;
                        }
                        Base::operator()(rng, particle);
                    }

                    bool m_weightDrawn = false;

                private:
                    template<typename T_UnitIntervalRng>
                    HOST_DEVICE_INLINE auto drawNormalDeviate(T_UnitIntervalRng& unitIntervalRng)
                    {
                        auto u1 = unitIntervalRng();
                        while(!u1)
                            u1 = unitIntervalRng();
                        auto const u2 = unitIntervalRng();
                        auto const z = math::sqrt(-2.0_X * math::log(u1))
                                       * math::cos(acclib::math::Pi<scalar_X>::doubleValue * u2);
                        return z;
                    }
                };

            }
        }
    }
}
