
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/meta/RangePair.hpp>
#include <acclib/particles/views/SliceView.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    using namespace acclib;

    template<typename T_MetaValue>
    struct AllocMappedMemory
    {
        template<typename T_BufferSet, typename T_Page>
        HOST_INLINE void operator()(T_BufferSet& buffers, T_Page& frame, size_t const size) const
        {
            using type = typename acclib::traits::AliasUnwrap<T_MetaValue>::type::type;

            bool mappedMemoryAvailable = alpaka::hasMappedBufSupport<::alpaka::Platform<acclib::AcceleratorDevice>>;

            ACCLIB_VERIFY_MSG(mappedMemoryAvailable, "Device must support mapped memory!");

            frame.getTagData(T_MetaValue()) = nullptr;
            if(size != 0)
            {
                buffers.getTagData(T_MetaValue()) = alpaka::allocMappedBufIfSupported<type, BufferIndexType>(
                    manager::Device<CpuDevice>::get().current(),
                    manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                    MemSpace<AXES1>(size).toMemoryIndexVec());
                frame.getTagData(T_MetaValue()) = alpaka::getPtrNative(*buffers.getTagData(T_MetaValue()));
            }
        }
    };

    template<typename T_MetaValue>
    struct AllocHostMemory
    {
        template<typename T_BufferSet, typename T_Page>
        HOST_INLINE void operator()(T_BufferSet& buffers, T_Page& frame, size_t const size) const
        {
            using Attribute = T_MetaValue;
            using type = typename acclib::traits::AliasUnwrap<Attribute>::type::type;

            frame.getTagData(T_MetaValue()) = nullptr;
            if(size != 0)
            {
                buffers.getTagData(T_MetaValue()) = alpaka::allocBuf<type, BufferIndexType>(
                    manager::Device<CpuDevice>::get().current(),
                    MemSpace<AXES1>(size).toMemoryIndexVec());
                frame.getTagData(T_MetaValue()) = alpaka::getPtrNative(*buffers.getTagData(T_MetaValue()));
            }
        }
    };

    template<typename T_SpeciesArg>
    struct SpeciesHostCopier
    {
        typedef T_SpeciesArg ResolvedSpecies;

        HOST_INLINE void operator()() const
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particleDataset = dc.get<ResolvedSpecies>(ResolvedSpecies::PageType::getName());
            particleDataset->synchronize();
        }
    };

    struct VectorBoxFactory
    {
        template<typename InputWrapper>
        struct apply
        {
            using type
                = acclib::meta::RangePair<InputWrapper, acclib::LinearDataView<typename acclib::traits::AliasUnwrap<InputWrapper>::type::type>>;
        };
    };

    struct AlpakaBufferFactory
    {
        template<typename InputWrapper>
        struct apply
        {
            using ValueType = typename acclib::traits::AliasUnwrap<InputWrapper>::type::type;
            using BufferType = ::alpaka::Buf<CpuDevice, ValueType, DimensionTag<AXES1>, BufferIndexType>;
            using type = acclib::meta::RangePair<InputWrapper, std::optional<BufferType>>;
        };
    };

}
