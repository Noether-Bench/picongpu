
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedQuantity.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            template<
                typename T_PrimarySolver,
                typename T_SecondarySolver,
                typename T_ModifierOperation,
                typename T_AttributeInfo>
            struct ChainedSolver
            {
                using PrimarySolver = T_PrimarySolver;
                using SecondarySolver = T_SecondarySolver;
                using CombineOperation = T_ModifierOperation;

                using LowerHalo = typename acclib::math::CT::max<
                    typename PrimarySolver::LowerHalo,
                    typename SecondarySolver::LowerHalo>::type;
                using UpperHalo = typename acclib::math::CT::max<
                    typename PrimarySolver::UpperHalo,
                    typename SecondarySolver::UpperHalo>::type;

                HOST_DEVICE_INLINE vec1_64 getSiUnit() const;

                HOST_INLINE std::vector<scalar_64> getSiDimension() const;

                HOST_INLINE static std::string getName();
            };

            template<typename ChainedDeriveQuantity, typename T_ParticleGroup>
            struct GetChainedSolver;

            template<
                typename T_PrimaryDerivedQuantity,
                typename T_SecondaryDerivedQuantity,
                typename T_ModifierOperation,
                typename T_AttributeInfo,
                typename T_ParticleGroup>
            struct GetChainedSolver<
                ChainedDeriveQuantity<
                    T_PrimaryDerivedQuantity,
                    T_SecondaryDerivedQuantity,
                    T_ModifierOperation,
                    T_AttributeInfo>,
                T_ParticleGroup>
            {
                using SecondaryDerivedQuantity = T_SecondaryDerivedQuantity;
                using PrimaryShapeType = detail::GetQuantityFormFactor_t<T_ParticleGroup, T_PrimaryDerivedQuantity>;
                using SecondaryShapeType = detail::GetQuantityFormFactor_t<T_ParticleGroup, T_SecondaryDerivedQuantity>;

                using PrimarySolver = ComputeGridValuePerPage<PrimaryShapeType, T_PrimaryDerivedQuantity>;
                using SecondarySolver = ComputeGridValuePerPage<SecondaryShapeType, SecondaryDerivedQuantity>;
                using type = ChainedSolver<
                    PrimarySolver,
                    SecondarySolver,
                    typename T_ModifierOperation::template apply<T_ParticleGroup>::type,
                    T_AttributeInfo>;
            };

            template<typename T_ParticleGroup, typename T_Predicate, typename... T>
            struct CreateFieldScratchOperation<T_ParticleGroup, ChainedDeriveQuantity<T...>, T_Predicate>
            {
                using DerivedQuantity = ChainedDeriveQuantity<T...>;

                using FieldUpdater = typename GetChainedSolver<DerivedQuantity, T_ParticleGroup>::type;
                using type = FieldScratchOperation<FieldUpdater, T_ParticleGroup, T_Predicate>;
            };


            template<typename T_Scheme>
            struct ExtraSlotCount;

            template<typename... T_SolverPack>
            struct ExtraSlotCount<ComputeGridValuePerPage<T_SolverPack...>>
            {
                using type = std::integral_constant<uint32_t, 0u>;
            };

            template<typename... T_SolverPack>
            struct ExtraSlotCount<ChainedSolver<T_SolverPack...>>
            {
                using type = std::integral_constant<uint32_t, 1u>;
            };


        }

        namespace traits
        {
            template<
                typename T_ParticleGroup,
                typename T_PrimaryDerivedQuantity,
                typename T_SecondaryDerivedQuantity,
                typename... T>
            struct SpeciesSuitableForSolver<
                T_ParticleGroup,
                particleFieldDerivation::ChainedDeriveQuantity<T_PrimaryDerivedQuantity, T_SecondaryDerivedQuantity, T...>>
            {
                using SuitableForPrimary =
                    typename particles::traits::SpeciesSuitableForSolver<T_ParticleGroup, T_PrimaryDerivedQuantity>::type;
                using SuitableForSecondary =
                    typename particles::traits::SpeciesSuitableForSolver<T_ParticleGroup, T_SecondaryDerivedQuantity>::type;
                using type = acclib::mp_and<SuitableForPrimary, SuitableForSecondary>;
            };
        }
    }
}
