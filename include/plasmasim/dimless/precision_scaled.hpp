
#pragma once

#include "plasmasim/param/dimension_param.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    using scalar_X = precisionPlasmaSim::floatingType;

    namespace floatPrecision
    {
        using scalar_X = floatingType;
        template<uint32_t T_n>
        using vecN_X = ::acclib::math::Vector<scalar_X, T_n>;

        using vec1_X = vecN_X<1u>;
        using vec2_X = vecN_X<2u>;
        using vec3_X = vecN_X<3u>;
        using vecD_X = vecN_X<spatialDims>;
    }

    namespace doublePrecision
    {
        using scalar_X = floatingType;
        template<uint32_t T_n>
        using vecN_X = ::acclib::math::Vector<scalar_X, T_n>;

        using vec1_X = vecN_X<1u>;
        using vec2_X = vecN_X<2u>;
        using vec3_X = vecN_X<3u>;
        using vecD_X = vecN_X<spatialDims>;
    }

    using scalar_32 = floatPrecision::scalar_X;
    using scalar_64 = doublePrecision::scalar_X;

    using vec1_X = ::acclib::math::Vector<scalar_X, 1u>;
    using vec2_X = ::acclib::math::Vector<scalar_X, 2u>;
    using vec3_X = ::acclib::math::Vector<scalar_X, 3u>;
    using vecD_X = ::acclib::math::Vector<scalar_X, spatialDims>;
    template<uint32_t T_n>
    using vecN_X = ::acclib::math::Vector<scalar_X, T_n>;

    using vec1_32 = floatPrecision::vec1_X;
    using vec2_32 = floatPrecision::vec2_X;
    using vec3_32 = floatPrecision::vec3_X;
    using vecD_32 = floatPrecision::vecD_X;
    template<uint32_t T_n>
    using vecN_32 = floatPrecision::vecN_X<T_n>;
    using vec1_64 = doublePrecision::vec1_X;
    using vec2_64 = doublePrecision::vec2_X;
    using vec3_64 = doublePrecision::vec3_X;
    using vecD_64 = doublePrecision::vecD_X;
    template<uint32_t T_n>
    using vecN_64 = doublePrecision::vecN_X<T_n>;

    constexpr scalar_X operator""_X(long double x)
    {
        return scalar_X(x);
    }

    using rootFn_X = sqrtPrecision::floatingType;
    using expFn_X = expPrecision::floatingType;
    using trigFn_X = trigPrecision::floatingType;

}
