
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/misc/RngWrapper.hpp"

#include <acclib/mpi/RankSeeder.hpp>
#include <acclib/random/PrngProvider.hpp>
#include <acclib/random/methods/methods.hpp>
#include <acclib/traits/GetTypeSerial.hpp>

#include <string>
#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace functor
        {
            namespace misc
            {
                template<typename T_Sampler>
                struct Rng
                {
                    using Distribution = T_Sampler;
                    using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
                    using RandomHandle = typename RandomHandleFactory::Handle;

                    HOST_INLINE Rng(uint32_t currentStep) : randomHandle(RandomHandleFactory::newRandomHandle())
                    {
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, NdVector<spatialDims> const& localTileCellOffset)
                        const
                    {
                        RandomHandle tmp(randomHandle);
                        auto randomOffset = NdVector<spatialDims>::create(0);
                        randomOffset.x() = worker.workerOrdinal();
                        auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                        numRandomStatesPerTile.x() = numPageSlots;
                        tmp.init(localTileCellOffset * numRandomStatesPerTile + randomOffset);
                        return RngWrapper<T_Executor, typename RandomHandle::SamplerStreamType<Distribution>::type>(
                            worker,
                            tmp.bindSampler<Distribution>());
                    }

                private:
                    RandomHandle randomHandle;
                };

            }
        }
    }
}
