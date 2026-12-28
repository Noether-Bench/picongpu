
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/particles/traits/GetShape.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            template<typename T_ProducedSpecies>
            struct IonizedCurrentShapeBase
            {
                using Shape = typename ::plasmasim::traits::GetShape<T_ProducedSpecies>::type;
                using WeightFunctor = typename Shape::ChargeDepositOnSupport;
                static constexpr int supp = WeightFunctor::support;
                static constexpr int begin = -supp / 2 + (supp + 1) % 2;
                static constexpr int end = begin + supp;

                HOST_DEVICE_INLINE static void fillAxisWeights(scalar_X (&weights)[supp], scalar_X const offset)
                {
                    for(int k = 0; k < supp; ++k)
                        weights[k] = WeightFunctor{}(scalar_X(begin + k) - offset);
                }

                template<typename T_Executor, typename T_CurrentFieldBox, typename T_Cell>
                HOST_DEVICE_INLINE static void addToCell(
                    T_Executor const& worker,
                    T_CurrentFieldBox& jBoxPtcl,
                    T_Cell const& cell,
                    vec3_X const& cellCurrent)
                {
                    for(int i = 0; i <= 2; i++)
                    {
                        alpaka::atomicAdd(worker.getAccelerator(), &(jBoxPtcl(cell)[i]), cellCurrent[i]);
                    }
                }
            };

            template<typename T_ProducedSpecies, unsigned T_DimensionCount>
            struct IonizedCurrentShape;

            template<typename T_ProducedSpecies>
            struct IonizedCurrentShape<T_ProducedSpecies, AXES3> : public IonizedCurrentShapeBase<T_ProducedSpecies>
            {
                using Base = IonizedCurrentShapeBase<T_ProducedSpecies>;

                template<typename T_Executor, typename T_CurrentFieldBox>
                HOST_DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    vec3_X const jIonizationPtcl,
                    vec3_X const pos,
                    T_CurrentFieldBox jBoxPtcl)
                {
                    scalar_X weightX[Base::supp];
                    scalar_X weightY[Base::supp];
                    scalar_X weightZ[Base::supp];
                    Base::fillAxisWeights(weightX, pos.x());
                    Base::fillAxisWeights(weightY, pos.y());
                    Base::fillAxisWeights(weightZ, pos.z());

                    constexpr int supportCells = Base::supp * Base::supp * Base::supp;
                    for(int supportCell = 0; supportCell < supportCells; ++supportCell)
                    {
                        int const x = supportCell % Base::supp;
                        int const y = (supportCell / Base::supp) % Base::supp;
                        int const z = supportCell / (Base::supp * Base::supp);

                        vec3_X cellCurrent = jIonizationPtcl;
                        cellCurrent *= weightZ[z];
                        cellCurrent *= weightY[y];
                        cellCurrent *= weightX[x];
                        Base::addToCell(
                            worker,
                            jBoxPtcl,
                            NdVector<AXES3>(Base::begin + x, Base::begin + y, Base::begin + z),
                            cellCurrent);
                    }
                }
            };

            template<typename T_ProducedSpecies>
            struct IonizedCurrentShape<T_ProducedSpecies, AXES2> : public IonizedCurrentShapeBase<T_ProducedSpecies>
            {
                using Base = IonizedCurrentShapeBase<T_ProducedSpecies>;

                template<typename T_Executor, typename T_CurrentFieldBox>
                HOST_DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    vec3_X const jIonizationPtcl,
                    vec2_X const pos,
                    T_CurrentFieldBox jBoxPtcl)
                {
                    scalar_X weightX[Base::supp];
                    scalar_X weightY[Base::supp];
                    Base::fillAxisWeights(weightX, pos.x());
                    Base::fillAxisWeights(weightY, pos.y());

                    for(int x = 0; x < Base::supp; ++x)
                    {
                        for(int y = 0; y < Base::supp; ++y)
                        {
                            vec3_X cellCurrent = jIonizationPtcl;
                            cellCurrent *= weightY[y];
                            cellCurrent *= weightX[x];
                            Base::addToCell(worker, jBoxPtcl, NdVector<AXES2>(Base::begin + x, Base::begin + y), cellCurrent);
                        }
                    }
                }
            };

        }
    }
}
