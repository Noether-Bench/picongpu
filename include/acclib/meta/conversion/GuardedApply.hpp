
#pragma once

namespace acclib
{
    template<typename T_GuardedType>
    struct GuardedApply
    {
        template<typename... T_Args>
        struct apply
        {
            using type = T_GuardedType;
        };
    };

}
