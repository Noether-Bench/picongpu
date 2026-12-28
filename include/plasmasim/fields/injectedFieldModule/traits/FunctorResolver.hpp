
#pragma once

namespace plasmasim::fields::injectedFieldModule::traits::detail
{

    template<typename T_UserProfile>
    struct GetFunctorInjectedE;

    template<typename T_UserProfile>
    struct GetFunctorInjectedB;



    template<typename T_UserProfile>
    using FunctorInjectedE = typename GetFunctorInjectedE<T_UserProfile>::type;

    template<typename T_UserProfile>
    using FunctorInjectedB = typename GetFunctorInjectedB<T_UserProfile>::type;

}
