
#pragma once

#include "plasmasim/fields/smoothing/StencilSmoother.hpp"
#include "plasmasim/fields/smoothing/PassThroughSmoother.hpp"

#include <acclib/math/Vector.hpp>
#include <acclib/traits/GetPropertyTree.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace currentFilter
        {
            struct CurrentSmoother
            {
            public:
                enum class Kind
                {
                    None,
                    StencilSmoother
                };

                Kind kind = Kind::StencilSmoother;

                static CurrentSmoother& get()
                {
                    static CurrentSmoother instance;
                    return instance;
                }

                static acclib::traits::PropertyTree describeProperties()
                {
                    return get().kind == Kind::None ? None::describeProperties() : StencilSmoother::describeProperties();
                }

                static acclib::math::Vector<int, spatialDims> lowerStencilReach()
                {
                    return get().kind == Kind::None ? None::LowerHalo::toRuntimeVector() : StencilSmoother::LowerHalo::toRuntimeVector();
                }

                static acclib::math::Vector<int, spatialDims> upperStencilReach()
                {
                    return get().kind == Kind::None ? None::UpperHalo::toRuntimeVector() : StencilSmoother::UpperHalo::toRuntimeVector();
                }

                CurrentSmoother(CurrentSmoother const&) = delete;

                CurrentSmoother& operator=(CurrentSmoother const&) = delete;

            private:
                CurrentSmoother() = default;
                ~CurrentSmoother() = default;
            };

        }
    }
}
