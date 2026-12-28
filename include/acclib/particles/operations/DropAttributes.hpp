
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/meta/conversion/WrapInList.hpp"

namespace acclib
{
    namespace particles
    {
        namespace operations
        {
            namespace detail
            {
                template<typename T_MemberList, typename T_Wrapper>
                struct DropAttributes;

            }

            template<typename T_Omitted, typename T_Wrapper>
            HOST_DEVICE_INLINE decltype(auto) withoutAttributes(T_Wrapper& object)
            {
                using OmittedSeq = WrapInList<T_Omitted>;
                using BaseType = detail::DropAttributes<OmittedSeq, T_Wrapper>;

                return BaseType()(object);
            }

        }
    }
}
