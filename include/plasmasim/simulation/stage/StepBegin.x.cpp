

#include "plasmasim/simulation/stage/StepBegin.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/param/iterationStart_param.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/functor/Call.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            void StepBegin::operator()(uint32_t const step) const
            {
                meta::IndexSweep<IterationStartCallbacks, acclib::functor::Call<boost::mpl::_1>> pipelineCaller;
                pipelineCaller(step);
            }

        }
    }
}
