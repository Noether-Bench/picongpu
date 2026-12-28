

#pragma once

#include "plasmasim/particles/assignment/WeightSelector.hpp"
#include "plasmasim/traits/HaloOf.hpp"
#include <acclib/attribute/unroll.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/Array.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/types.hpp>

#include <boost/mpl/placeholders.hpp>

namespace plasmasim
{
    template<uint32_t T_stencilSize>
    struct StaggerShift
    {
        template<typename T_FieldView, typename T_PositionVector, typename T_StaggerType>
        HOST_DEVICE_INLINE void operator()(T_StaggerType const& staggerPos, T_PositionVector& pos, T_FieldView& fieldView)
        {
            constexpr uint32_t dim = T_PositionVector::dim;
            using ValueType = typename T_PositionVector::type;
            constexpr uint32_t support = T_stencilSize;
            constexpr bool isEvenStencil = (support % 2) == 0;

            ACCLIB_UNROLL(dim)
            for(uint32_t d = 0; d < dim; ++d)
                pos[d] = pos[d] - staggerPos[d] - ValueType{0.5};

            acclib::NdVector<dim> cellShift;
            ACCLIB_UNROLL(dim)
            for(uint32_t d = 0; d < dim; ++d)
            {
                if constexpr(isEvenStencil)
                    cellShift[d] = pos[d] >= ValueType{-0.5} ? 0 : -1;
                else
                    cellShift[d] = pos[d] >= ValueType{0.0} ? 1 : 0;
                pos[d] = pos[d] - ValueType(cellShift[d]) + ValueType{0.5};
            }
            fieldView = fieldView.shift(cellShift);
        }
    };

}

namespace plasmasim
{
    template<class T_ParticleForm, class GatherMethod>
    struct FieldGather
    {
        using WeightFunctor = typename T_ParticleForm::ChargeDepositOnSupport;
        static constexpr int supp = WeightFunctor::support;

        static constexpr int lowerHalo = supp / 2;
        static constexpr int upperHalo = (supp + 1) / 2;
        using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, lowerHalo>::type;
        using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, upperHalo>::type;

        ACCLIB_CASSERT_MSG(
            __FieldToParticleInterpolation_supercell_is_too_small_for_stencil,
            acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                    >= lowerHalo
                && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                       >= upperHalo);

        static constexpr int begin = -supp / 2 + (supp + 1) % 2;
        static constexpr int end = begin + supp - 1;

        HOST_DEVICE_INLINE auto buildWeightFunctors(vecD_X const& pos) const
        {
            acclib::memory::Array<shapes::Cached<WeightFunctor>, vecD_X::dim> result;
            ACCLIB_UNROLL(vecD_X::dim)
            for(uint32_t d = 0; d < vecD_X::dim; ++d)
                result[d] = shapes::Cached<WeightFunctor>(pos[d], true);
            return result;
        }

        template<class T_GridBox, class StaggerVector>
        HOST_DEVICE_INLINE auto operator()(T_GridBox const& field, vecD_X const& particleCoord, StaggerVector const& staggerPos)
        {
            using ResultType = typename T_GridBox::ValueType;

            ResultType result;
            ACCLIB_UNROLL(ResultType::dim)
            for(uint32_t i = 0; i < ResultType::dim; i++)
            {
                auto componentView = field;
                vecD_X componentPos = particleCoord;
                StaggerShift<supp>()(staggerPos[i], componentPos, componentView);
                result[i] = interpolateComponent(componentView, componentPos, i);
            }

            return result;
        }

        template<class T_GridBox>
        HOST_DEVICE_INLINE auto interpolateComponent(T_GridBox const& view, vecD_X const& pos, uint32_t const component)
            const
        {
            auto componentReader = [&](NdVector<spatialDims> const& idx) constexpr { return view(idx)[component]; };
            return GatherMethod::template evaluateTrilinear<begin, end>(componentReader, buildWeightFunctors(pos));
        }

        static acclib::traits::PropertyTree describeProperties()
        {
            GetPropertyTree<GatherMethod> propertyList;
            return propertyList;
        }
    };

    namespace traits
    {
        template<class ParticleForm, class GatherMethod>
        struct HaloOf<plasmasim::FieldGather<ParticleForm, GatherMethod>>
        {
        private:
            using GatherType = plasmasim::FieldGather<ParticleForm, GatherMethod>;

        public:
            using LowerHalo = typename GatherType::LowerHalo;
            using UpperHalo = typename GatherType::UpperHalo;
        };

    }

}
