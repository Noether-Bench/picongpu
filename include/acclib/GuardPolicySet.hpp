
#pragma once

namespace acclib
{
    template<class T_MigratingPolicy, class T_NonMigratingPolicy>
    struct GuardPolicySet
    {
        using MigratingPolicy = T_MigratingPolicy;
        using NonMigratingPolicy = T_NonMigratingPolicy;
    };

}
