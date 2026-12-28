
#pragma once

#include "acclib/random/distributions/Uniform.hpp"
#include "acclib/random/distributions/uniform/Range.hpp"
#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
                template<typename T_Real, class T_PrngMethod>
                class UnitIntervalDraw
                {
                public:
                    using PrngMethod = T_PrngMethod;
                    using TaskPhaseType = typename PrngMethod::TaskPhaseType;
                    using result_type = T_Real;

                protected:
                    template<typename T_Executor>
                    DEVICE_INLINE static result_type openSample(T_Executor const& worker, TaskPhaseType& state)
                    {
                        if constexpr(std::is_same_v<T_Real, float>)
                        {
                            float const inverseTwoTo32 = 2.3283064e-10f;
                            uint32_t const random = PrngMethod().next32Bits(worker, state);
                            return static_cast<float>(random) * inverseTwoTo32 + (inverseTwoTo32 / 2.0f);
                        }
                        else
                        {
                            double const inverseTwoTo64 = 5.421010862427522e-20;
                            uint64_t const random = PrngMethod().next64Bits(worker, state);
                            return static_cast<double>(random) * inverseTwoTo64 + (inverseTwoTo64 / 2.0);
                        }
                    }
                };

                template<typename T_Real, class T_PrngMethod>
                class UniformOpenInterval : public UnitIntervalDraw<T_Real, T_PrngMethod>
                {
                    using Base = UnitIntervalDraw<T_Real, T_PrngMethod>;

                public:
                    template<typename T_Executor>
                    DEVICE_INLINE T_Real operator()(T_Executor const& worker, typename Base::TaskPhaseType& state) const
                    {
                        return Base::openSample(worker, state);
                    }
                };

                template<typename T_Real, class T_PrngMethod>
                class UniformUpperToZero : public UnitIntervalDraw<T_Real, T_PrngMethod>
                {
                    using Base = UnitIntervalDraw<T_Real, T_PrngMethod>;

                public:
                    template<typename T_Executor>
                    DEVICE_INLINE T_Real operator()(T_Executor const& worker, typename Base::TaskPhaseType& state) const
                    {
                        T_Real const uniformSample = Base::openSample(worker, state);
                        return uniformSample == T_Real(1.0) ? T_Real(0.0) : uniformSample;
                    }
                };

                template<typename T_Real, class T_PrngMethod>
                class UniformMantissaBits : public UnitIntervalDraw<T_Real, T_PrngMethod>
                {
                    using Base = UnitIntervalDraw<T_Real, T_PrngMethod>;

                public:
                    template<typename T_Executor>
                    DEVICE_INLINE T_Real operator()(T_Executor const& worker, typename Base::TaskPhaseType& state) const
                    {
                        if constexpr(std::is_same_v<T_Real, float>)
                        {
                            float const inverseTwoTo24 = 5.9604645e-08f;
                            float const integer24Bits = T_PrngMethod().next32Bits(worker, state) >> 8;
                            return static_cast<float>(integer24Bits) * inverseTwoTo24;
                        }
                        else
                        {
                            double const inverseTwoTo53 = 1.1102230246251565e-16;
                            double const integer53Bits = T_PrngMethod().next64Bits(worker, state) >> 11;
                            return integer53Bits * inverseTwoTo53;
                        }
                    }
                };

                template<typename T_Real, class T_PrngMethod>
                class UniformRejectUpper : public UnitIntervalDraw<T_Real, T_PrngMethod>
                {
                    using Base = UnitIntervalDraw<T_Real, T_PrngMethod>;

                public:
                    template<typename T_Executor>
                    DEVICE_INLINE T_Real operator()(T_Executor const& worker, typename Base::TaskPhaseType& state) const
                    {
                        T_Real uniformSample = Base::openSample(worker, state);
                        while(uniformSample == T_Real(1.0))
                            uniformSample = Base::openSample(worker, state);
                        return uniformSample;
                    }
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeLowerBound<double>, T_PrngMethod, void>
                    : public UniformOpenInterval<double, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeUpperBound<double>::UpperMapsToZero, T_PrngMethod, void>
                    : public UniformUpperToZero<double, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeUpperBound<double>::Reduced, T_PrngMethod, void>
                    : public UniformMantissaBits<double, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<typename uniform::ExcludeUpperBound<double>::Repeat, T_PrngMethod, void>
                    : public UniformRejectUpper<double, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeLowerBound<float>, T_PrngMethod, void>
                    : public UniformOpenInterval<float, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeUpperBound<float>::UpperMapsToZero, T_PrngMethod, void>
                    : public UniformUpperToZero<float, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<uniform::ExcludeUpperBound<float>::Reduced, T_PrngMethod, void>
                    : public UniformMantissaBits<float, T_PrngMethod>
                {
                };

                template<class T_PrngMethod>
                class Uniform<typename uniform::ExcludeUpperBound<float>::Repeat, T_PrngMethod, void>
                    : public UniformRejectUpper<float, T_PrngMethod>
                {
                };

            }
        }
    }
}
