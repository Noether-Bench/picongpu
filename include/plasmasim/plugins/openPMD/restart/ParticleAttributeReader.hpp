

#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/plugins/openPMD/ComponentElementType.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/traits/CODEToOpenPMD.hpp"

#    include <acclib/assert.hpp>
#    include <acclib/traits/ComponentElementType.hpp>
#    include <acclib/traits/ComponentCountTrait.hpp>
#    include <acclib/traits/AliasUnwrap.hpp>

#    include <memory>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;

        template<typename T_TagKey>
        struct ParticleAttributeReader
        {
            template<typename PageType>
            HOST_INLINE void operator()(
                WriterThreadState* params,
                PageType& frame,
                ::openPMD::ParticleSpecies particleSpecies,
                uint64_t const firstParticleIndex,
                uint64_t const elements)
            {
                using Identifier = T_TagKey;
                using ValueType = typename acclib::traits::AliasUnwrap<Identifier>::type::type;
                uint32_t const components = ComponentCountTrait<ValueType>::value;
                using ScalarElementType = typename ComponentElementType<ValueType>::type;
                plasmasim::traits::FileRecordName<Identifier> recordNameGetter;

                log<codeLog::FILE_IO>("openPMD: ( begin ) load species attribute: %1%") % recordNameGetter();

                std::string const component_names[] = {"x", "y", "z"};

                std::shared_ptr<ScalarElementType> componentChunk;
                if(elements > 0)
                {
                    componentChunk = std::shared_ptr<ScalarElementType>{
                        new ScalarElementType[elements],
                        [](ScalarElementType* ptr) { delete[] ptr; }};
                }

                for(uint32_t n = 0; n < components; ++n)
                {
                    ::openPMD::Record record = particleSpecies[recordNameGetter()];
                    ::openPMD::RecordComponent rc = components > 1 ? record[component_names[n]] : record;

                    ValueType* attributeStartPtr = frame.getTagData(Identifier()).dataPointer();

                    if(elements > 0)
                    {
                        eventHub::currentTransactionEvent().awaitTaskDone();
                        rc.loadChunk<ScalarElementType>(
                            componentChunk,
                            ::openPMD::Offset{firstParticleIndex},
                            ::openPMD::Extent{elements});
                    }

                    params->activeSeries->flush();

                    uint64_t totalElementCount = 1;
                    for(auto ext : rc.getExtent())
                    {
                        totalElementCount *= ext;
                    }

                    log<codeLog::FILE_IO>("openPMD:  Did read %1% local of %2% global elements for "
                                              "%3%")
                        % elements % totalElementCount % recordNameGetter();

#    pragma omp parallel for simd
                    for(size_t i = 0; i < elements; ++i)
                    {
                        ScalarElementType* ref = &reinterpret_cast<ScalarElementType*>(attributeStartPtr)[i * components + n];
                        *ref = componentChunk.get()[i];
                    }
                }

                log<codeLog::FILE_IO>("openPMD:  ( end ) load species attribute: %1%") % recordNameGetter();
            }
        };

    }
}

#endif
