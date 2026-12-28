
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/AttributeBundle.hpp"

#include <string>
#include <vector>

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
            HOST_DEVICE_INLINE vec1_64 ChainedSolver<
                T_PrimarySolver,
                T_SecondarySolver,
                T_ModifierOperation,
                T_AttributeInfo>::getSiUnit() const
            {
                return T_AttributeInfo().getSiUnit();
            }

            template<
                typename T_PrimarySolver,
                typename T_SecondarySolver,
                typename T_ModifierOperation,
                typename T_AttributeInfo>
            HOST_INLINE std::vector<scalar_64> ChainedSolver<
                T_PrimarySolver,
                T_SecondarySolver,
                T_ModifierOperation,
                T_AttributeInfo>::getSiDimension() const
            {
                return T_AttributeInfo().getSiDimension();
            }

            template<
                typename T_PrimarySolver,
                typename T_SecondarySolver,
                typename T_ModifierOperation,
                typename T_AttributeInfo>
            HOST_INLINE std::string ChainedSolver<
                T_PrimarySolver,
                T_SecondarySolver,
                T_ModifierOperation,
                T_AttributeInfo>::getName()
            {
                return T_AttributeInfo::getName();
            }
        }
    }
}
