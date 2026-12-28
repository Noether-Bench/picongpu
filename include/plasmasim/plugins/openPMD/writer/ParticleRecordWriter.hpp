
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/particles/traits/MacroWeightFlag.hpp"
#    include "plasmasim/particles/traits/WeightExponent.hpp"
#    include "plasmasim/plugins/openPMD/ComponentElementType.hpp"
#    include "plasmasim/plugins/openPMD/unitDimMapping.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/traits/CODEToOpenPMD_impl.hpp"

#    include <acclib/traits/ComponentElementType.hpp>
#    include <acclib/traits/ComponentCountTrait.hpp>
#    include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;

        static std::string const component_names[] = {"x", "y", "z"};

        template<typename T_TagKey>
        struct InitRecordDataset
        {
            HOST_INLINE void operator()(
                WriterThreadState* params,
                ::openPMD::Container<::openPMD::Record>& particleSpecies,
                size_t const numElementsOverall)
            {
                using Identifier = T_TagKey;
                using ValueType = typename acclib::traits::AliasUnwrap<Identifier>::type::type;
                uint32_t const components = ComponentCountTrait<ValueType>::value;
                using ScalarElementType = typename ComponentElementType<ValueType>::type;

                plasmasim::traits::FileRecordName<T_TagKey> recordNameGetter;
                ::openPMD::Record record = particleSpecies[recordNameGetter()];
                ::openPMD::Datatype recordDatatype = ::openPMD::determineDatatype<ScalarElementType>();

                plasmasim::traits::FileRecordUnit<T_TagKey> siUnitProvider;
                std::vector<scalar_64> unit = siUnitProvider();
                traits::FileRecordUnitDimension<T_TagKey> siDimensionProvider;
                std::vector<scalar_64> unitDimension = siDimensionProvider();
                bool const isPerMacroParticle = traits::MacroWeightFlag<T_TagKey>::get();
                uint32_t const perMacroParticleFlag = (isPerMacroParticle ? 1 : 0);
                scalar_64 const weightExponent = traits::WeightExponent<T_TagKey>::get();

                ACCLIB_ASSERT(unit.size() == components);
                ACCLIB_ASSERT(unitDimension.size() == 7);

                auto unitDimMap = makeUnitDimMap(unitDimension);

                record.setUnitDimension(unitDimMap);
                record.setAttribute("perMacroParticleFlag", perMacroParticleFlag);
                record.setAttribute("weightExponent", weightExponent);

                scalar_X const timeOffset = 0.0;
                record.setAttribute("timeOffset", timeOffset);

                for(uint32_t d = 0; d < components; d++)
                {
                    ::openPMD::RecordComponent recordComponent = components > 1 ? record[component_names[d]] : record;

                    params->setupRecordDataset<AXES1>(recordComponent, recordDatatype, {numElementsOverall});

                    if(unit.size() >= (d + 1))
                    {
                        recordComponent.setUnitSI(unit[d]);
                    }
                }
            }
        };

        template<typename T_TagKey>
        struct ParticleRecordWriter
        {
            template<typename PageType>
            HOST_INLINE void operator()(
                WriterThreadState* params,
                PageType& frame,
                ::openPMD::Container<::openPMD::Record>& particleSpecies,
                size_t const elements,
                size_t const numElementsOverall,
                size_t const globalOrigin,
                size_t& bytesWrittenTotal)
            {
                using Identifier = T_TagKey;
                using ValueType = typename acclib::traits::AliasUnwrap<Identifier>::type::type;
                using ScalarElementType = typename ComponentElementType<ValueType>::type;

                uint32_t const components = ComponentCountTrait<ValueType>::value;
                plasmasim::traits::FileRecordName<T_TagKey> recordNameGetter;
                ::openPMD::Record record = particleSpecies[recordNameGetter()];

                {
                    scalar_X const timeOffset = 0.0;
                    record.setAttribute("timeOffset", timeOffset);
                }
                if(elements == 0)
                {
                    if(numElementsOverall == 0)
                    {
                        return;
                    }

                    for(uint32_t d = 0; d < components; d++)
                    {
                        ::openPMD::RecordComponent recordComponent = components > 1 ? record[component_names[d]] : record;

                        recordComponent.storeChunk<ScalarElementType>(
                            ::openPMD::Offset{globalOrigin},
                            ::openPMD::Extent{elements});
                    }
                    return;
                }

                log<codeLog::FILE_IO>("openPMD:  (begin) write species attribute: %1%") % Identifier::getName();

                bytesWrittenTotal += components * elements * sizeof(ScalarElementType);

                for(uint32_t d = 0; d < components; d++)
                {
                    ::openPMD::RecordComponent recordComponent = components > 1 ? record[component_names[d]] : record;

                    ValueType* attributeStartPtr = frame.getTagData(Identifier()).dataPointer();
                    auto span
                        = recordComponent
                              .storeChunk<ScalarElementType>(::openPMD::Offset{globalOrigin}, ::openPMD::Extent{elements})
                              .currentBuffer();

#    pragma omp parallel for simd
                    for(size_t i = 0; i < elements; ++i)
                    {
                        span[i] = reinterpret_cast<ScalarElementType*>(attributeStartPtr)[d + i * components];
                    }
                }

                log<codeLog::FILE_IO>("openPMD:  ( end ) write species attribute: %1%") % Identifier::getName();
            }
        };

    }
}

#endif
