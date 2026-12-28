
#include "plasmasim/particles/binaryScatter/IPairwiseOp_iface.hpp"
#pragma once

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace lorentzPairs
            {
                template<typename T_LogParam, bool ifDiagnostic>
                struct LorentzPairScatterConstLogImpl;

                template<typename T_LogParam, bool ifDiagnostic = false>
                using LorentzPairScatterConstLog = LorentzPairScatterConstLogImpl<T_LogParam, ifDiagnostic>;
            }
        }
    }

    namespace particles
    {
        namespace binaryScatter
        {
            namespace lorentzPairs
            {
                template<bool ifDiagnostic>
                struct LorentzPairScatterDynamicLogImpl;

                template<bool ifDiagnostic = false>
                using LorentzPairScatterDynamicLog = LorentzPairScatterDynamicLogImpl<ifDiagnostic>;
            }
        }
    }
}
