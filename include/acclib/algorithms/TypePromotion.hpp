
#pragma once

namespace acclib
{
    namespace algorithms
    {
        namespace promotedType
        {
            template<class T1, class T2>
            struct promotedType
            {
                using type = T1;
            };

            template<>
            struct promotedType<float, double>
            {
                using type = double;
            };


        }
    }
}
