

#pragma once

namespace acclib
{
    namespace traits
    {
        template<typename T_Wrapper, typename T_Key>
        struct FlagPresence;

        template<typename T_Wrapper, typename T_Key>
        bool carriesFlag(T_Wrapper const& obj, T_Key const& key)
        {
            return FlagPresence<T_Wrapper, T_Key>::type::value;
        }

    }

}
