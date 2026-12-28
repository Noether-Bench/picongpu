
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    pragma once

#    include "plasmasim/defines.hpp"
#    include "plasmasim/fields/FieldScratch.hpp"
#    include "plasmasim/simulation/control/WindowSlider.hpp"

#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/memory/boxes/DataAccessorDim1.hpp>
#    include <acclib/memory/buffers/GridStore.hpp>
#    include <acclib/static_assert.hpp>

#    include <algorithm>
#    include <array>
#    include <cstdint>
#    include <functional>
#    include <memory>
#    include <numeric>
#    include <stdexcept>
#    include <string>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_SpeciesArg>
        struct RuntimeFilePath
        {
            static std::string& get()
            {
                static auto value = std::string{};
                return value;
            }
        };

        namespace detail
        {
            template<typename T_ParamHolder, typename T_SpeciesArg>
            struct FileDensityImpl : public T_ParamHolder
            {
                using ParamBase = T_ParamHolder;

                using ResolvedSpecies = T_SpeciesArg;

                HOST_INLINE FileDensityImpl(uint32_t currentStep)
                {
                    auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    localDomainOrigin = gridPartition.getGlobalRegion().offset + gridPartition.getLocalRegion().offset;
                    readDensityFile();
                }

                HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
                {
                    auto const idx = absoluteCellOffset - localDomainOrigin;
                    return precisionConvert<scalar_X>(deviceFieldView(idx).x());
                }

            private:
                void readDensityFile()
                {
                    auto& dc = Environment<>::get().DatasetRegistry();
                    ACCLIB_CASSERT_MSG(_please_allocate_at_least_one_FieldTmp_in_memory_param, fieldScratchNumSlots > 0);
                    auto fieldScratch = dc.get<FieldScratch>(FieldScratch::getSimDataId(0));
                    auto& stagingGrid = fieldScratch->getGridStorage();
                    stagingGrid.getHostStore().setValue(ParamBase::fillValue);
                    auto const guards = stagingGrid.getCellLayout().guardExtentND();
                    deviceFieldView = stagingGrid.getDeviceStore().getAccessor().shift(guards);

                    auto& gc = Environment<spatialDims>::get().DomainDecomposer();
                    auto const filename = resolveFilename();
                    log<codeLog::MODEL_EVENTS>("Loading speciesDensity for species \"%1%\" from file \"%2%\"")
                        % ResolvedSpecies::PageType::getName() % filename;
                    auto series
                        = ::openPMD::Series{filename, ::openPMD::Access::READ_ONLY, gc.getCommLink().getCartComm()};
                    auto mesh = series.iterations[ParamBase::iteration].open().meshes[ParamBase::meshLabel];
                    auto const axisOrder = AxisOrderConverter{mesh};
                    auto const datasetShape = axisOrder.fileToGrid(mesh.getExtent());

                    auto const& ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
                    bool hasChunk = true;
                    auto localViewStart = acclib::NdVector<spatialDims>::create(0);
                    auto loadOffset = ::openPMD::Offset(spatialDims, 0);
                    auto chunkShape = ::openPMD::Extent(spatialDims, 0);
                    for(uint32_t d = 0; d < spatialDims; ++d)
                    {
                        localViewStart[d] = std::max(ParamBase::offset[d] - localDomainOrigin[d], 0);
                        loadOffset[d] = std::max(localDomainOrigin[d] - ParamBase::offset[d], 0);
                        int32_t extent = std::min(
                            static_cast<int32_t>(ownedDomain.size[d] - localViewStart[d]),
                            static_cast<int32_t>(datasetShape[d] - loadOffset[d]));
                        if(extent <= 0)
                            hasChunk = false;
                        else
                            chunkShape[d] = extent;
                    }

                    using ValueType = FieldScratch::ValueType::type;
                    auto data = std::shared_ptr<ValueType>{nullptr};
                    if(hasChunk)
                    {
                        data = mesh.template loadChunk<ValueType>(
                            axisOrder.gridToFile(loadOffset),
                            axisOrder.gridToFile(chunkShape));
                    }
                    mesh.seriesFlush();

                    if(hasChunk)
                    {
                        auto const* fileValues = data.get();
                        auto const numElements = std::accumulate(
                            std::begin(chunkShape),
                            std::end(chunkShape),
                            1u,
                            std::multiplies<uint32_t>());
                        auto hostFieldView = stagingGrid.getHostStore().getAccessor().shift(guards + localViewStart);
                        for(uint32_t linearIdx = 0u; linearIdx < numElements; linearIdx++)
                        {
                            auto const idx = axisOrder.flatIndexToGrid(linearIdx, chunkShape);
                            hostFieldView(idx) = fileValues[linearIdx];
                        }
                    }

                    stagingGrid.copyHostToDevice();
                    eventHub::currentTransactionEvent().awaitTaskDone();
                }

                std::string resolveFilename() const
                {
                    auto const isFilenameFixed = (ParamBase::filename != "");
                    if(isFilenameFixed)
                        return ParamBase::filename;
                    else
                        return RuntimeFilePath<ResolvedSpecies>::get();
                }

                class AxisOrderConverter
                {
                public:
                    AxisOrderConverter(::openPMD::Mesh const& mesh)
                    {
                        if(mesh.dataOrder() != ::openPMD::Mesh::DataOrder::C)
                            throw std::runtime_error(
                                "Unsupported dataOrder in DensityFromFile speciesDensity dataset, only C is supported");
                        auto axisLabels = std::vector<std::string>{mesh.axisLabels()};
                        if(axisLabels.size() <= 1)
                            axisLabels = std::vector<std::string>{"x", "y", "z"};
                        std::array<std::string, 3> knownAxisNames = {"x", "y", "z"};
                        for(auto d = 0; d < spatialDims; d++)
                        {
                            auto it = std::find(begin(knownAxisNames), begin(knownAxisNames) + spatialDims, axisLabels[d]);
                            if(it != std::end(knownAxisNames))
                            {
                                fileAxisOrder[d] = std::distance(begin(knownAxisNames), it);
                                axisIdVector[fileAxisOrder[d]] = d;
                            }
                            else
                                throw std::runtime_error(
                                    "Unsupported axis label " + axisLabels[d] + " in DensityFromFile speciesDensity dataset");
                        }
                    }

                    template<typename T_PositionVector>
                    T_PositionVector gridToFile(T_PositionVector const& vector) const
                    {
                        auto result = vector;
                        for(auto d = 0; d < spatialDims; d++)
                            result[fileAxisOrder[d]] = vector[d];
                        return result;
                    }

                    template<typename T_PositionVector>
                    T_PositionVector fileToGrid(T_PositionVector const& vector) const
                    {
                        auto result = vector;
                        for(int32_t d = 0; d < spatialDims; d++)
                            result[axisIdVector[d]] = vector[d];
                        return result;
                    }

                    acclib::NdVector<spatialDims> flatIndexToGrid(uint32_t fileFlatIdx, ::openPMD::Extent gridChunkShape)
                        const
                    {
                        auto const fileChunkShape = gridToFile(gridChunkShape);
                        acclib::NdVector<spatialDims> fileIdx;
                        auto scratchIndex = fileFlatIdx;
                        for(int32_t d = spatialDims - 1; d >= 0; d--)
                        {
                            fileIdx[d] = scratchIndex % fileChunkShape[d];
                            scratchIndex /= fileChunkShape[d];
                        }
                        return fileToGrid(fileIdx);
                    }

                private:
                    acclib::NdVector<spatialDims> fileAxisOrder;

                    acclib::NdVector<spatialDims> axisIdVector;
                };

                ACCLIB_ALIGN(deviceFieldView, FieldScratch::FieldViewType);

                ACCLIB_ALIGN(localDomainOrigin, NdVector<spatialDims>);
            };
        }

        template<typename T_ParamHolder>
        struct FileDensityImpl : public T_ParamHolder
        {
            template<typename T_SpeciesArg>
            struct apply
            {
                using type = detail::FileDensityImpl<T_ParamHolder, T_SpeciesArg>;
            };
        };

    }
}

#endif
