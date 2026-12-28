
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/fields/sponge/pml/Field.hpp"
#    include "plasmasim/plugins/misc/ComponentLabels.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/simulation/control/WindowSlider.hpp"
#    include "plasmasim/traits/IsFieldLimitedToDomain.hpp"
#    include "plasmasim/traits/IsFieldWriteOptional.hpp"

#    include <acclib/Environment.hpp>
#    include <acclib/communication/comm_shared_defs.hpp>
#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/dimensions/NdVector.hpp>
#    include <acclib/dimensions/ExtentLayout.hpp>
#    include <acclib/particles/page_types.hpp>
#    include <acclib/types.hpp>

#    include <optional>
#    include <sstream>
#    include <stdexcept>
#    include <string>
#    include <type_traits>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        class CheckpointFieldReader
        {
        public:
            template<class Data>
            static void readFieldData(
                Data& field,
                uint32_t const fieldComponentCount,
                std::string meshName,
                WriterThreadState* params,
                uint32_t const currentStep,
                bool const isDomainLimited,
                std::optional<NdVector<spatialDims>> const& domainOriginCells = std::nullopt,
                std::optional<NdVector<spatialDims>> const& localPatchSize = std::nullopt,
                std::optional<NdVector<spatialDims>> const& bufferOriginOffset = std::nullopt)
            {
                log<codeLog::FILE_IO>("Begin loading field '%1%'") % meshName;

                auto const component_name_table = plugins::misc::makeComponentLabels(fieldComponentCount);
                NdVector<spatialDims> const field_ghost = field.getCellLayout().guardExtentND();

                acclib::Selection<spatialDims> const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();

                using ValueType = typename Data::ValueType;
                field.getHostStore().setValue(ValueType::create(0.0));

                ::acclib::math::Vector<uint64_t, spatialDims> domain_origin = ownedDomain.offset;
                NdVector<spatialDims> local_extent = params->window.localDimensions.size;
                bool const customLayoutEnabled = domainOriginCells.has_value() && localPatchSize.has_value();
                NdVector<spatialDims> buffer_origin_offset = field_ghost;
                if(customLayoutEnabled)
                {
                    domain_origin = *domainOriginCells;
                    local_extent = *localPatchSize;
                    buffer_origin_offset = bufferOriginOffset.value_or(field_ghost);
                }

                auto const cellCount = local_extent.componentProduct();

                if(cellCount == 0)
                {
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    for(uint32_t d = 0; d < fieldComponentCount; d++)
                    {
                        params->activeSeries->flush(FlushTargetConfig::Disk);
                    }
                    return;
                }

                ::openPMD::Series& series = *params->activeSeries;
                ::openPMD::Mesh& mesh = series.iterations[currentStep].open().meshes[meshName];

                auto outBox = field.getHostStore().getAccessor();
                for(uint32_t n = 0; n < fieldComponentCount; ++n)
                {
                    log<codeLog::FILE_IO>("openPMD: Read from domain: offset=%1% size=%2%") % domain_origin
                        % local_extent;
                    ::openPMD::RecordComponent rc = fieldComponentCount > 1 ? mesh[component_name_table[n]] : mesh;

                    log<codeLog::FILE_IO>("openPMD: Read from field '%1%'") % meshName;

                    ::openPMD::Offset start
                        = toStdVector<::acclib::math::Vector<uint64_t, spatialDims>&, ::openPMD::Offset>(domain_origin);
                    ::openPMD::Extent count
                        = toStdVector<NdVector<spatialDims>&, ::openPMD::Extent>(local_extent);

                    log<codeLog::FILE_IO>("openPMD: Allocate %1% elements")
                        % local_extent.componentProduct();

                    eventHub::currentTransactionEvent().awaitTaskDone();

                    std::shared_ptr<scalar_X> field_chunk = rc.loadChunk<scalar_X>(start, count);

                    mesh.seriesFlush();


#    pragma omp parallel for simd
                    for(int flatIndex = 0; flatIndex < cellCount; ++flatIndex)
                    {
                        NdVector<spatialDims> outCellIdx;
                        if(customLayoutEnabled)
                        {
                            outCellIdx = acclib::math::linearToNdCoords(local_extent, flatIndex);
                            outCellIdx += buffer_origin_offset;
                        }
                        else
                        {
                            outCellIdx = acclib::math::linearToNdCoords(params->window.localDimensions.size, flatIndex);
                            outCellIdx += field_ghost + params->windowOriginInDomain;
                        }

                        outBox(outCellIdx)[n] = field_chunk.get()[flatIndex];
                    }
                }

                field.copyHostToDevice();

                eventHub::currentTransactionEvent().awaitTaskDone();

                log<codeLog::FILE_IO>("openPMD: Read from domain: offset=%1% size=%2%") % domain_origin
                    % local_extent;
                log<codeLog::FILE_IO>("openPMD: Finished loading field '%1%'") % meshName;
            }
        };

        template<typename T_GridQuantity>
        struct FieldRestoreFunctor
        {
        private:
            static constexpr bool isPmlSlabPart = std::is_same_v<T_GridQuantity, fields::sponge::pml::ElectricField>
                                                   || std::is_same_v<T_GridQuantity, fields::sponge::pml::MagneticField>;

            static std::string pmlSlabFieldName(std::string const& baseFieldName, uint32_t const slabIndex)
            {
                auto const slabTag = [&]()
                {
                    switch(slabIndex)
                    {
                    case 0u:
                        return "_xneg";
                    case 1u:
                        return "_xpos";
                    case 2u:
                        return "_yneg";
                    case 3u:
                        return "_ypos";
                    case 4u:
                        if constexpr(spatialDims == AXES3)
                            return "_zneg";
                        break;
                    case 5u:
                        if constexpr(spatialDims == AXES3)
                            return "_zpos";
                        break;
                    default:
                        break;
                    }
                    throw std::runtime_error("Invalid PML pmlLayer index for naming: " + std::to_string(slabIndex));
                }();
                return baseFieldName + slabTag;
            }

        public:
            HOST_INLINE void operator()(WriterThreadState* params, uint32_t const restartIteration)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                WriterThreadState* tp = params;

                if(traits::IsFieldWriteOptional<T_GridQuantity>::value && !dc.isMarkedToDrop(T_GridQuantity::getName()))
                    return;

                auto field = dc.get<T_GridQuantity>(T_GridQuantity::getName());

                bool const isDomainLimited = traits::IsFieldLimitedToDomain<T_GridQuantity>::value;

                if constexpr(isPmlSlabPart)
                {
                    auto const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
                    for(uint32_t slabIndex = 0u; slabIndex < T_GridQuantity::getSlabCount(); ++slabIndex)
                    {
                        auto const slabLabel = pmlSlabFieldName(T_GridQuantity::getName(), slabIndex);
                        auto const slabStartIdx = field->getSlabStart(slabIndex);
                        auto const slabViewStart = field->getSlabViewStart(slabIndex);
                        auto const slabViewExtent = field->getSlabViewExtent(slabIndex);
                        auto const bufferOriginOffset
                            = field->getGridStorage(slabIndex).getCellLayout().guardExtentND()
                              + (slabViewStart - slabStartIdx);
                        auto& slabStorage = field->getGridStorage(slabIndex);
                        CheckpointFieldReader::readFieldData(
                            slabStorage,
                            static_cast<uint32_t>(T_GridQuantity::fieldComponentCount),
                            slabLabel,
                            tp,
                            restartIteration,
                            isDomainLimited,
                            ownedDomain.offset + slabViewStart,
                            slabViewExtent,
                            bufferOriginOffset);
                    }
                }
                else
                {
                    CheckpointFieldReader::readFieldData(
                        field->getGridStorage(),
                        static_cast<uint32_t>(T_GridQuantity::fieldComponentCount),
                        T_GridQuantity::getName(),
                        tp,
                        restartIteration,
                        isDomainLimited);
                }
            }
        };

        using namespace acclib;

    }
}

#endif
