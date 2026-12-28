
#pragma once

#include <acclib/attribute/unroll.hpp>
#include <acclib/memory/Array.hpp>
#include <acclib/traits/GetPropertyTree.hpp>
#include <acclib/types.hpp>

#include <type_traits>

namespace plasmasim
{
    struct ShapeWeightedTrilinear
    {
        template<int T_firstOffset, int T_lastOffset, typename T_Value, typename T_Sample, typename T_Weight>
        HOST_DEVICE_INLINE static T_Value weightedLineSum(T_Sample const& sampleAt, T_Weight const& weight)
        {
            [[maybe_unused]] constexpr int iterations = T_lastOffset - T_firstOffset + 1;

            auto sum = T_Value(0.0);
            ACCLIB_UNROLL(iterations)
            for(int i = T_firstOffset; i <= T_lastOffset; ++i)
                sum += sampleAt(i) * weight(i);
            return sum;
        }

        template<int T_firstOffset, int T_lastOffset, typename T_Value, typename T_Sample, typename T_Weights>
        HOST_DEVICE_INLINE static T_Value weightedPlaneSum(T_Sample const& sampleAt, T_Weights const& weightFunctors)
        {
            constexpr int iterations = T_lastOffset - T_firstOffset + 1;

            T_Value lineSums[iterations];
            ACCLIB_UNROLL(iterations)
            for(int y = T_firstOffset; y <= T_lastOffset; ++y)
                lineSums[y - T_firstOffset] = weightedLineSum<T_firstOffset, T_lastOffset, T_Value>(
                    [&](int x) { return sampleAt(x, y); },
                    weightFunctors[0]);

            auto sum = T_Value(0.0);
            ACCLIB_UNROLL(iterations)
            for(int y = T_firstOffset; y <= T_lastOffset; ++y)
                sum += lineSums[y - T_firstOffset] * weightFunctors[1](y);
            return sum;
        }

        template<int T_firstOffset, int T_lastOffset, typename T_FieldReader, typename T_WeightFunctor, size_t T_numAxes>
        HOST_DEVICE_INLINE static auto evaluateTrilinear(
            T_FieldReader const& fieldReader,
            acclib::memory::Array<T_WeightFunctor, T_numAxes> const& weightFunctors)
        {
            static_assert(T_numAxes == 2u || T_numAxes == 3u, "only two- and three-dimensional stencils are supported");

            if constexpr(T_numAxes == 3u)
            {
                [[maybe_unused]] constexpr int iterations = T_lastOffset - T_firstOffset + 1;
                using type = decltype(fieldReader({0, 0, 0}) * weightFunctors[0](0));

                auto sum = type(0.0);
                ACCLIB_UNROLL(iterations)
                for(int z = T_firstOffset; z <= T_lastOffset; ++z)
                {
                    auto const planeSum = weightedPlaneSum<T_firstOffset, T_lastOffset, type>(
                        [&](int x, int y) { return fieldReader({x, y, z}); },
                        weightFunctors);
                    sum += planeSum * weightFunctors[2](z);
                }
                return sum;
            }
            else
            {
                using type = decltype(fieldReader({0, 0}) * weightFunctors[0](0));
                return weightedPlaneSum<T_firstOffset, T_lastOffset, type>(
                    [&](int x, int y) { return fieldReader({x, y}); },
                    weightFunctors);
            }
        }

        static auto describeProperties() -> acclib::traits::PropertyTree
        {
            acclib::traits::PropertyTree propertyList("name", "uniform");
            return propertyList;
        }
    };


}
