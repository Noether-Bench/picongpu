
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_MemberList, template<typename> typename T_Projector = mp_identity_t>
    struct SequenceMixin;

    template<typename... Ts, template<typename> typename T_Projector>
    struct SequenceMixin<mp_list<Ts...>, T_Projector> : T_Projector<Ts>...
    {
    };
}
