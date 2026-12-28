
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/dataHandling/IManagedData.hpp"
#include "acclib/memory/buffers/HostDeviceStore.hpp"
#include "acclib/random/PrngHandle.hpp"
#include "acclib/random/Random.hpp"
#include "acclib/types.hpp"
#include "acclib/workerTeam/workerTeam.hpp"

#include <memory>

namespace acclib
{
    namespace random
    {
        template<uint32_t T_spaceDim, class T_PrngMethod>
        class PrngProvider : public IManagedData
        {
        public:
            static constexpr uint32_t dim = T_spaceDim;
            using PrngMethod = T_PrngMethod;
            using IndexVec = NdVector<dim>;

        private:
            using PrngState = typename PrngMethod::TaskPhaseType;

        public:
            using Buffer = HostDeviceStore<PrngState, dim>;
            using FieldViewType = typename Buffer::FieldViewType;
            using Handle = PrngHandle<PrngProvider>;

            template<class T_Sampler>
            struct SamplerStreamType
            {
                using Distribution = typename T_Sampler::template withRngMethod<PrngMethod>::type;
                using type = Random<Distribution, PrngMethod, Handle>;
            };

            PrngProvider(IndexVec const& size, std::string const& instanceLabel = "");

            void init(uint32_t seed);

            static Handle newRandomHandle(std::string const& id = getName());

            template<class T_Sampler>
            static typename SamplerStreamType<T_Sampler>::type makeRandomSource(std::string const& id = getName());

            static std::string getName();
            DatasetKey getSimDataId() override;
            void synchronize() override;

            void pushToDevice();

            Buffer& fetchRngStates();

            HOST_INLINE IndexVec getSize() const;

        private:
            FieldViewType getDeviceView();

            IndexVec const m_size;
            std::unique_ptr<Buffer> buffer;
            std::string const m_instanceLabel;
        };

    }

    namespace random
    {
        namespace kernel
        {
            template<uint32_t T_blockSize, typename T_PrngMethod>
            struct InitPrngProvider
            {
                template<typename T_Executor, typename T_PrngStateBox, typename T_RegionTag>
                DEVICE_INLINE void operator()(T_Executor const& worker, T_RegionTag const size, uint32_t seed, T_PrngStateBox prngStateBox)
                    const
                {
                    auto const blockStart = worker.blockDomainIndexND().x() * T_blockSize;
                    auto const cellCount = size.componentProduct();
                    auto cellLoop = workerTeam::makeIndexSweep<T_blockSize>(worker);

                    cellLoop(
                        [&](int32_t const linearIdx)
                        {
                            int32_t const flatThreadId = blockStart + linearIdx;
                            if(flatThreadId >= cellCount)
                                return;

                            seedCell(worker, size, seed, prngStateBox, flatThreadId);
                        });
                }

            private:
                template<typename T_Executor, typename T_PrngStateBox, typename T_RegionTag>
                DEVICE_INLINE static void seedCell(
                    T_Executor const& worker,
                    T_RegionTag const& size,
                    uint32_t seed,
                    T_PrngStateBox& prngStateBox,
                    int32_t const linearCell)
                {
                    T_RegionTag const tileCellCoord = math::linearToNdCoords(size, linearCell);
                    T_PrngMethod().init(worker, prngStateBox(tileCellCoord), seed, linearCell);
                }
            };

        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        PrngProvider<T_spaceDim, T_PrngMethod>::PrngProvider(IndexVec const& size, std::string const& instanceLabel)
            : m_size(size)
            , buffer(std::make_unique<Buffer>(size))
            , m_instanceLabel(instanceLabel.empty() ? getName() : instanceLabel)
        {
            if(m_size.componentProduct() == 0)
                throw std::invalid_argument("Cannot create PrngProvider with zero size");
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        void PrngProvider<T_spaceDim, T_PrngMethod>::init(uint32_t seed)
        {
            constexpr uint32_t blockSize = 256;

            uint32_t const gridSize = (m_size.componentProduct() + blockSize - 1u) / blockSize;

            auto deviceStateBox = buffer->getDeviceStore().getAccessor();

            ACCLIB_LOCKSTEP_KERNEL(kernel::InitPrngProvider<blockSize, PrngMethod>{})
                .template config<blockSize>(gridSize)(m_size, seed, deviceStateBox);
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        typename PrngProvider<T_spaceDim, T_PrngMethod>::Handle PrngProvider<T_spaceDim, T_PrngMethod>::newRandomHandle(
            std::string const& id)
        {
            auto provider = Environment<>::get().DatasetRegistry().get<PrngProvider>(id);
            Handle result(provider->getDeviceView());
            return result;
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        template<class T_Sampler>
        typename PrngProvider<T_spaceDim, T_PrngMethod>::template SamplerStreamType<T_Sampler>::type PrngProvider<
            T_spaceDim,
            T_PrngMethod>::makeRandomSource(std::string const& id)
        {
            using ResultType = typename SamplerStreamType<T_Sampler>::type;
            return ResultType(newRandomHandle());
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        typename PrngProvider<T_spaceDim, T_PrngMethod>::Buffer& PrngProvider<T_spaceDim, T_PrngMethod>::fetchRngStates()
        {
            return *buffer;
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        typename PrngProvider<T_spaceDim, T_PrngMethod>::IndexVec PrngProvider<T_spaceDim, T_PrngMethod>::getSize() const
        {
            return m_size;
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        typename PrngProvider<T_spaceDim, T_PrngMethod>::FieldViewType PrngProvider<T_spaceDim, T_PrngMethod>::getDeviceView()
        {
            return buffer->getDeviceStore().getAccessor();
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        std::string PrngProvider<T_spaceDim, T_PrngMethod>::getName()
        {
            return std::string("PrngProvider") + char('0' + dim)
                   + PrngMethod::getName();
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        DatasetKey PrngProvider<T_spaceDim, T_PrngMethod>::getSimDataId()
        {
            return m_instanceLabel;
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        void PrngProvider<T_spaceDim, T_PrngMethod>::synchronize()
        {
            buffer->downloadToHost();
        }

        template<uint32_t T_spaceDim, class T_PrngMethod>
        void PrngProvider<T_spaceDim, T_PrngMethod>::pushToDevice()
        {
            buffer->copyHostToDevice();
        }

    }
}
