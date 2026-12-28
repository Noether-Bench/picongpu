

#pragma once

namespace acclib
{
    namespace traits
    {
        template<typename T_Wrapper>
        struct AliasUnwrap
        {
            using type = T_Wrapper;
        };

    }

}
