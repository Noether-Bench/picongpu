
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    pragma once

#    include "plasmasim/defines.hpp"
#    include "plasmasim/fields/injectedFieldModule/Functors.hpp"
#    include "plasmasim/fields/injectedFieldModule/profiles/SampledFieldPulse_iface.hpp"

#    include <acclib/math/Complex.hpp>
#    include <acclib/memory/buffers/HostDeviceStore.hpp>

#    include <algorithm>
#    include <array>
#    include <cmath>
#    include <cstdint>
#    include <limits>
#    include <memory>
#    include <string>
#    include <type_traits>
#    include <vector>

#    include <openPMD/openPMD.hpp>


namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                namespace detail
                {
                    template<typename T_Settings>
                    struct SampledFieldPulseScaled : public T_Settings
                    {
                        using Params = T_Settings;
                        using dataType = typename Params::dataType;

                        static constexpr scalar_X HEADING_CODE_X = static_cast<scalar_X>(Params::HEADING_X);
                        static constexpr scalar_X HEADING_CODE_Y = static_cast<scalar_X>(Params::HEADING_Y);
                        static constexpr scalar_X HEADING_CODE_Z = static_cast<scalar_X>(Params::HEADING_Z);

                        static constexpr scalar_X headingNormSq = HEADING_CODE_X * HEADING_CODE_X + HEADING_CODE_Y * HEADING_CODE_Y + HEADING_CODE_Z * HEADING_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_direction_vector_must_be_unit____check_your_injectedField_param_file,
                            (headingNormSq > 0.9999) and (headingNormSq < 1.0001));

                        ACCLIB_CASSERT_MSG(
                            _error_laser_direction_vector_must_be_limited_to_one_axis____check_your_injectedField_param_file,
                            (HEADING_CODE_X * HEADING_CODE_X > 0.9999) and (HEADING_CODE_X * HEADING_CODE_X < 1.0001)
                                or (HEADING_CODE_Y * HEADING_CODE_Y > 0.9999) and (HEADING_CODE_Y * HEADING_CODE_Y < 1.0001)
                                or (HEADING_CODE_Z * HEADING_CODE_Z > 0.9999) and (HEADING_CODE_Z * HEADING_CODE_Z < 1.0001));

                        static constexpr scalar_X POLARISATION_CODE_X = static_cast<scalar_X>(Params::POLARISATION_VECTOR_X);
                        static constexpr scalar_X POLARISATION_CODE_Y = static_cast<scalar_X>(Params::POLARISATION_VECTOR_Y);
                        static constexpr scalar_X POLARISATION_CODE_Z = static_cast<scalar_X>(Params::POLARISATION_VECTOR_Z);

                        static constexpr scalar_X polarisationNormSq
                            = POLARISATION_CODE_X * POLARISATION_CODE_X + POLARISATION_CODE_Y * POLARISATION_CODE_Y + POLARISATION_CODE_Z * POLARISATION_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_polarisation_direction_vector_must_be_unit____check_your_injectedField_param_file,
                            (polarisationNormSq > 0.9999) && (polarisationNormSq < 1.0001));

                        ACCLIB_CASSERT_MSG(
                            _error_laser_direction_vector_must_be_limited_to_one_axis____check_your_injectedField_param_file,
                            (POLARISATION_CODE_X * POLARISATION_CODE_X > 0.9999) and (POLARISATION_CODE_X * POLARISATION_CODE_X < 1.0001)
                                or (POLARISATION_CODE_Y * POLARISATION_CODE_Y > 0.9999) and (POLARISATION_CODE_Y * POLARISATION_CODE_Y < 1.0001)
                                or (POLARISATION_CODE_Z * POLARISATION_CODE_Z > 0.9999) and (POLARISATION_CODE_Z * POLARISATION_CODE_Z < 1.0001));

                        static constexpr scalar_X directionPolarisationOverlap
                            = HEADING_CODE_X * POLARISATION_CODE_X + HEADING_CODE_Y * POLARISATION_CODE_Y + HEADING_CODE_Z * POLARISATION_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_polarisation_direction_vector_must_be_orthogonal_to_propagation_direction____check_your_injectedField_param_file,
                            (directionPolarisationOverlap > -0.0001) && (directionPolarisationOverlap < 0.0001));

                        ACCLIB_CASSERT_MSG(
                            _error_laser_propagation_direction_cannot_be_z_in_2D_simulations____check_your_injectedField_param_file,
                            ((spatialDims == AXES2) && (HEADING_CODE_Z > -0.0001) && (HEADING_CODE_Z < 0.0001)) || (spatialDims == AXES3));
                        ACCLIB_CASSERT_MSG(
                            _error_laser_polarisation_direction_cannot_be_z_in_2D_simulations____check_your_injectedField_param_file,
                            ((spatialDims == AXES2) && (POLARISATION_CODE_Z > -0.0001) && (POLARISATION_CODE_Z < 0.0001) || (spatialDims == AXES3)));

                        static constexpr scalar_X ONSET_TIME_OFFSET
                            = static_cast<scalar_X>(Params::ONSET_TIME_OFFSET_SI / sim.unit.time());
                        ACCLIB_CASSERT_MSG(
                            _error_laser_onset_time_offset_must_be_positive____check_your_injectedField_param_file,
                            (ONSET_TIME_OFFSET >= 0.0));

                        ACCLIB_CASSERT_MSG(
                            _error_propagationAxisLabel_is_not_valid____check_your_parameters,
                            (Params::propagationAxisLabel == "x" or Params::propagationAxisLabel == "y"
                             or Params::propagationAxisLabel == "z"));

                        ACCLIB_CASSERT_MSG(
                            _error_polarisationAxisLabel_is_not_valid____check_your_parameters,
                            (Params::polarisationAxisLabel == "x" or Params::polarisationAxisLabel == "y"
                             or Params::polarisationAxisLabel == "z"));

                        ACCLIB_CASSERT_MSG(
                            _error_propagationAxisLabel_and_polarisationAxisLabel_have_to_be_different____check_your_parameters,
                            (Params::polarisationAxisLabel != Params::propagationAxisLabel));

                        ACCLIB_CASSERT_MSG(
                            _error_unsupported_elementType____check_your_parameters,
                            (std::is_same<dataType, float>::value or std::is_same<dataType, double>::value
                             or std::is_same<dataType, std::complex<float>>::value));
                    };

                    template<typename T_Settings>
                    struct SampledFieldPulseFunctorInjectedE;

                    template<typename T_Settings>
                    struct SampledFieldBuffers : public SampledFieldPulseScaled<T_Settings>
                    {
                        using Params = SampledFieldPulseScaled<T_Settings>;
                        using dataType = typename Params::dataType;

                        using Functor = SampledFieldPulseFunctorInjectedE<T_Settings>;

                        //! sampled field values on the file grid
                        using SampleGridStore = acclib::HostDeviceStore<scalar_X, 3u>;
                        //! one entry per axis of the file grid
                        using PerAxisStore = acclib::HostDeviceStore<scalar_X, 1u>;

                        std::shared_ptr<SampleGridStore> bufferFieldValues;

                        std::shared_ptr<PerAxisStore> bufferFileExtent;
                        std::shared_ptr<PerAxisStore> bufferFileCellSize;
                        std::shared_ptr<PerAxisStore> bufferFileOffset;

                        static SampledFieldBuffers& get()
                        {
                            static SampledFieldBuffers sharedBuffers{};
                            return sharedBuffers;
                        }

                    private:
                        SampledFieldBuffers()
                        {
                            auto& gc = Environment<spatialDims>::get().DomainDecomposer();

                            auto series = ::openPMD::Series{
                                Params::filename,
                                ::openPMD::Access::READ_ONLY,
                                gc.getCommLink().getCartComm()};
                            ::openPMD::Mesh mesh = series.iterations[Params::iteration].meshes[Params::eFieldMeshName];
                            if(mesh.dataOrder() != ::openPMD::Mesh::DataOrder::C)
                                throw std::runtime_error(
                                    "Unsupported dataOrder in openPMD E-field dataset, only C is supported");

                            auto const axisLabels = std::vector<std::string>{mesh.axisLabels()};
                            NdVector<3u> const internalAxisMap = Functor::getInternalAxisMap();

                            NdVector<3u> fileToInternalAxis = NdVector<3u>::create(internalAxisMap[2]);

                            auto propagationLabelIter
                                = std::find(axisLabels.begin(), axisLabels.end(), Params::propagationAxisLabel);
                            if(propagationLabelIter != std::end(axisLabels))
                                fileToInternalAxis[std::distance(begin(axisLabels), propagationLabelIter)] = internalAxisMap[0];
                            else
                                throw std::runtime_error(
                                    "Error: could not find propagation axis "
                                    + std::string(Params::propagationAxisLabel) + " in OpenPMD dataset");

                            auto polarisationLabelIter
                                = std::find(axisLabels.begin(), axisLabels.end(), Params::polarisationAxisLabel);
                            if(polarisationLabelIter != std::end(axisLabels))
                                fileToInternalAxis[std::distance(begin(axisLabels), polarisationLabelIter)] = internalAxisMap[1];
                            else
                                throw std::runtime_error(
                                    "Could not find polarisation axis " + std::string(Params::polarisationAxisLabel)
                                    + " in OpenPMD dataset");

                            ::openPMD::MeshRecordComponent meshComponent = mesh[Params::polarisationAxisLabel];

                            ::openPMD::Extent const componentExtent = meshComponent.getExtent();
                            auto const fileCellSize = mesh.gridSpacing<scalar_X>();

                            bufferFileExtent = std::make_shared<PerAxisStore>(3u);
                            bufferFileCellSize = std::make_shared<PerAxisStore>(3u);
                            bufferFileOffset = std::make_shared<PerAxisStore>(3u);

                            auto hostExtentBox = bufferFileExtent->getHostStore().getAccessor();
                            auto hostCellSizeBox = bufferFileCellSize->getHostStore().getAccessor();
                            auto hostOffsetBox = bufferFileOffset->getHostStore().getAccessor();

                            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                            auto const extentCODE(gridPartition.getGlobalRegion().size);
                            NdVector<3u> fileExtent;

                            for(uint32_t d = 0u; d < 3u; d++)
                            {
                                fileExtent[fileToInternalAxis[d]] = static_cast<int>(componentExtent[d]);
                                hostExtentBox(fileToInternalAxis[d]) = static_cast<scalar_X>(componentExtent[d]);
                                hostCellSizeBox(fileToInternalAxis[d])
                                    = static_cast<scalar_X>(fileCellSize[d] * mesh.gridUnitSI()) / sim.unit.length();
                                hostOffsetBox(fileToInternalAxis[d])
                                    = 0.5_X
                                      * (static_cast<scalar_X>(extentCODE[fileToInternalAxis[d]] - 1)
                                             * sim.scaledUnits.getCellExtent()[fileToInternalAxis[d]]
                                         - (hostExtentBox(fileToInternalAxis[d]) - 1.0_X)
                                               * hostCellSizeBox(fileToInternalAxis[d]));
                            }

                            bufferFileExtent->copyHostToDevice();
                            bufferFileCellSize->copyHostToDevice();
                            bufferFileOffset->copyHostToDevice();
                            eventHub::currentTransactionEvent().awaitTaskDone();

                            bufferFieldValues = std::make_shared<SampleGridStore>(fileExtent);
                            auto loadedValues = std::shared_ptr<dataType>{nullptr};
                            loadedValues = meshComponent.loadChunk<dataType>();

                            series.flush();

                            uint32_t numElements = 1u;
                            for(auto const axisExtent : componentExtent)
                                numElements *= static_cast<uint32_t>(axisExtent);

                            auto hostFieldBox = bufferFieldValues->getHostStore().getAccessor();

                            for(uint32_t linearIdx = 0u; linearIdx < numElements; linearIdx++)
                            {
                                NdVector<3u> fileIdx;
                                auto scratchIndex = linearIdx;
                                for(int32_t d = 2u; d >= 0; d--)
                                {
                                    fileIdx[fileToInternalAxis[d]] = scratchIndex % componentExtent[d];
                                    scratchIndex /= componentExtent[d];
                                }
                                if constexpr(std::is_same<dataType, std::complex<float>>::value)
                                {
                                    hostFieldBox(fileIdx)
                                        = static_cast<scalar_X>(loadedValues.get()[linearIdx].real() * meshComponent.unitSI())
                                          / sim.unit.eFieldScale();
                                }
                                else if constexpr(
                                    std::is_same<dataType, float>::value or std::is_same<dataType, double>::value)
                                {
                                    hostFieldBox(fileIdx)
                                        = static_cast<scalar_X>(loadedValues.get()[linearIdx] * meshComponent.unitSI())
                                          / sim.unit.eFieldScale();
                                }
                            }

                            scalar_X peakAbsField(0.0_X);
                            scalar_X peakDiscardedField(0.0_X);
                            scalar_X sampleAbs, rightSampleAbs, leftSampleAbs;
                            bool discard = false;
                            for(uint32_t d = 0u; d < 3u; d++)
                            {
                                if(d != internalAxisMap[0] and hostOffsetBox(d) < 0)
                                {
                                    for(uint32_t i = 0; i < fileExtent[0]; i++)
                                    {
                                        for(uint32_t j = 0; j < fileExtent[1]; j++)
                                        {
                                            for(uint32_t k = 0; k < fileExtent[2]; k++)
                                            {
                                                if(discard == false)
                                                {
                                                    sampleAbs = acclib::math::abs(hostFieldBox(NdVector<3u>(i, j, k)));
                                                    if(sampleAbs > peakAbsField)
                                                        peakAbsField = sampleAbs;
                                                }
                                                if(d == 0
                                                   and i <= static_cast<int>(
                                                           acclib::math::abs(hostOffsetBox(d)) / hostCellSizeBox(d)))
                                                {
                                                    leftSampleAbs
                                                        = acclib::math::abs(hostFieldBox(NdVector<3u>(i, j, k)));
                                                    if(leftSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = leftSampleAbs;
                                                    rightSampleAbs = acclib::math::abs(hostFieldBox(
                                                        NdVector<3u>(fileExtent[d] - 1 - i, j, k)));
                                                    if(rightSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = rightSampleAbs;
                                                }
                                                if(d == 1
                                                   and j <= static_cast<int>(
                                                           acclib::math::abs(hostOffsetBox(d)) / hostCellSizeBox(d)))
                                                {
                                                    leftSampleAbs
                                                        = acclib::math::abs(hostFieldBox(NdVector<3u>(i, j, k)));
                                                    if(leftSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = leftSampleAbs;
                                                    rightSampleAbs = acclib::math::abs(hostFieldBox(
                                                        NdVector<3u>(i, fileExtent[d] - 1 - j, k)));
                                                    if(rightSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = rightSampleAbs;
                                                }
                                                if(d == 2
                                                   and k <= static_cast<int>(
                                                           acclib::math::abs(hostOffsetBox(d)) / hostCellSizeBox(d)))
                                                {
                                                    leftSampleAbs
                                                        = acclib::math::abs(hostFieldBox(NdVector<3u>(i, j, k)));
                                                    if(leftSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = leftSampleAbs;
                                                    rightSampleAbs = acclib::math::abs(hostFieldBox(
                                                        NdVector<3u>(i, j, fileExtent[d] - 1 - k)));
                                                    if(rightSampleAbs > peakDiscardedField)
                                                        peakDiscardedField = rightSampleAbs;
                                                }
                                            }
                                        }
                                    }
                                    discard = true;
                                }
                            }

                            if(discard == true)
                            {
                                acclib::DomainDecomposer<spatialDims>& gc = acclib::Environment<spatialDims>::get().DomainDecomposer();
                                acclib::CartesianCommunicator<spatialDims>& comm = gc.getCommLink();
                                uint32_t rank = comm.getMpiRank();

                                if(rank == 0)
                                    log<codeLog::MODEL_EVENTS>(
                                        "Warning: Transversal simulation window extent is smaller than "
                                        "measured data, discarding data at the border.\nMax. discarded "
                                        "fieldAmplitude relative to max. measured fieldAmplitude: %1% ")
                                        % (peakDiscardedField / peakAbsField);
                            }

                            bufferFieldValues->copyHostToDevice();
                            eventHub::currentTransactionEvent().awaitTaskDone();
                        }
                    };

                    template<typename T_Settings>
                    struct SampledFieldPulseFunctorInjectedE : public SampledFieldPulseScaled<T_Settings>
                    {
                        using Dimless = SampledFieldPulseScaled<T_Settings>;

                        HOST_INLINE SampledFieldPulseFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                            : timeOriginCODE(currentStep * sim.scaledUnits.getStepSize())
                        {
                            auto& sampledBuffers = SampledFieldBuffers<T_Settings>::get();

                            deviceFieldBox = sampledBuffers.bufferFieldValues->getDeviceStore().getAccessor();

                            fileExtentBox = sampledBuffers.bufferFileExtent->getDeviceStore().getAccessor();
                            fileCellSizeBox = sampledBuffers.bufferFileCellSize->getDeviceStore().getAccessor();
                            fileOffsetBox = sampledBuffers.bufferFileOffset->getDeviceStore().getAccessor();
                        }

                        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                        {
                            return getPolarisationDirection() * getFieldE(gridPositionCells);
                        }

                        HOST_DEVICE_INLINE static constexpr vec3_X getPolarisationDirection()
                        {
                            return vec3_X(Dimless::POLARISATION_CODE_X, Dimless::POLARISATION_CODE_Y, Dimless::POLARISATION_CODE_Z);
                        }

                        HOST_DEVICE_INLINE static constexpr vec3_X getPropagationDir()
                        {
                            return vec3_X(Dimless::HEADING_CODE_X, Dimless::HEADING_CODE_Y, Dimless::HEADING_CODE_Z);
                        }

                        HOST_DEVICE_INLINE static NdVector<3u> getInternalAxisMap()
                        {
                            vec3_X const axisIdVector{0.0_X, 1.0_X, 2.0_X};
                            NdVector<3u> const internalAxisMap{
                                static_cast<int>(acclib::math::abs(acclib::math::dot(axisIdVector, getPropagationDir()))),
                                static_cast<int>(
                                    acclib::math::abs(acclib::math::dot(axisIdVector, getPolarisationDirection()))),
                                static_cast<int>(acclib::math::abs(
                                    acclib::math::dot(
                                        axisIdVector,
                                        acclib::math::cross(getPropagationDir(), getPolarisationDirection()))))};

                            return internalAxisMap;
                        }

                    private:
                        HOST_DEVICE_INLINE scalar_X getFieldE(vecD_X const& gridPositionCells) const
                        {
                            vecD_X const posCODE = gridPositionCells * sim.scaledUnits.getCellExtent().shrink<spatialDims>();

                            NdVector<3u> internalAxisMap = getInternalAxisMap();

                            for(uint32_t d = 0u; d < spatialDims; d++)
                            {
                                if(d != internalAxisMap[0])
                                {
                                    if(posCODE[d] < fileOffsetBox(d)
                                       or posCODE[d]
                                              > fileOffsetBox(d)
                                                    + (fileExtentBox(d) - 1.0_X) * fileCellSizeBox(d))
                                        return 0.0_X;
                                }
                                else
                                {
                                    if((timeOriginCODE - Dimless::ONSET_TIME_OFFSET) < 0.0_X
                                       or (timeOriginCODE - Dimless::ONSET_TIME_OFFSET) > (fileExtentBox(d) - 1.0_X)
                                                                                       * fileCellSizeBox(d)
                                                                                       / sim.scaledUnits.getLightVelocity())
                                        return 0.0_X;
                                }
                            }

                            bool rh = true;
                            if(Dimless::propagationAxisLabel == "x" and Dimless::polarisationAxisLabel == "z"
                               or Dimless::propagationAxisLabel == "y" and Dimless::polarisationAxisLabel == "x"
                               or Dimless::propagationAxisLabel == "z" and Dimless::polarisationAxisLabel == "y")
                                rh = false;

                            scalar_X const polarisationComponentSum = getPolarisationDirection().componentSum();
                            scalar_X const crossComponentSum
                                = acclib::math::cross(getPropagationDir(), getPolarisationDirection()).componentSum();

                            vecD_X fractionalCellIndex;

                            for(uint32_t d = 0u; d < spatialDims; d++)
                            {
                                if(d != internalAxisMap[0])
                                {
                                    if(d == internalAxisMap[1] and polarisationComponentSum < 0
                                       or d == internalAxisMap[2]
                                              and (crossComponentSum < 0 and rh or crossComponentSum > 0 and !rh))
                                    {
                                        fractionalCellIndex[d]
                                            = fileExtentBox(d) - 1.0_X
                                              - (posCODE[d] - fileOffsetBox(d)) / fileCellSizeBox(d);
                                    }
                                    else
                                    {
                                        fractionalCellIndex[d]
                                            = (posCODE[d] - fileOffsetBox(d)) / fileCellSizeBox(d);
                                    }
                                }

                                else
                                {
                                    fractionalCellIndex[d] = (timeOriginCODE - Dimless::ONSET_TIME_OFFSET)
                                                       / fileCellSizeBox(d) * sim.scaledUnits.getLightVelocity();
                                }
                            }

                            return linearSample(deviceFieldBox, fractionalCellIndex);
                        }

                        HOST_DEVICE_INLINE scalar_X linearSample(
                            typename acclib::Buffer<scalar_X, 3u>::FieldViewType const& fieldView,
                            vecD_X const& pos) const
                        {
                            NdVector<3u> nearestCell;
                            for(uint32_t d = 0u; d < 3u; d++)
                            {
                                if(d == 2u and spatialDims == AXES2)
                                    nearestCell[d] = static_cast<uint>(fileExtentBox(d) / 2._X);
                                else
                                    nearestCell[d] = static_cast<uint>(pos[d] + 0.5_X);
                            }

                            NdVector<3u> neighborOffset;
                            NdVector<3u> neighborCell;
                            vec3_X weight;
                            for(uint32_t d = 0u; d < spatialDims; d++)
                            {
                                if(nearestCell[d] == 0u)
                                    neighborOffset[d] = 1u;
                                else if(pos[d] - static_cast<scalar_X>(nearestCell[d]) <= 0.0_X)
                                    neighborOffset[d] = -1u;
                                else
                                    neighborOffset[d] = 1u;

                                weight[d] = acclib::math::abs(static_cast<scalar_X>(nearestCell[d]) - pos[d]);
                            }

                            if constexpr(spatialDims == AXES2)
                            {
                                neighborOffset[2] = 0u;
                                weight[2] = 0._X;
                            }

                            scalar_X interpolatedValue = 0.0_X;

                            interpolatedValue
                                += fieldView(nearestCell) * (vec3_X::create(1.0_X) - weight).componentProduct();
                            for(uint32_t d = 0u; d < spatialDims; d++)
                            {
                                neighborCell = nearestCell;
                                vec3_X complementWeight = vec3_X::create(1.0_X);
                                neighborCell[d] = nearestCell[d] + neighborOffset[d];
                                complementWeight[d] = 0.0_X;
                                interpolatedValue -= fieldView(neighborCell) * (complementWeight - weight).componentProduct();
                                if constexpr(spatialDims == AXES3)
                                {
                                    if(d == 2)
                                    {
                                        neighborCell[0] = nearestCell[0] + neighborOffset[0];
                                        complementWeight[0] = 0.0_X;
                                    }
                                    else
                                    {
                                        neighborCell[d + 1] = nearestCell[d + 1] + neighborOffset[d + 1];
                                        complementWeight[d + 1] = 0.0_X;
                                    }
                                    interpolatedValue += fieldView(neighborCell) * (complementWeight - weight).componentProduct();
                                }
                            }
                            if constexpr(spatialDims == AXES2)
                                weight[2] = 1._X;
                            interpolatedValue += fieldView(nearestCell + neighborOffset) * weight.componentProduct();

                            return interpolatedValue;
                        }

                    protected:
                        scalar_X const timeOriginCODE;
                        ACCLIB_ALIGN(deviceFieldBox, typename acclib::Buffer<scalar_X, 3u>::FieldViewType);
                        typename acclib::Buffer<scalar_X, 1u>::FieldViewType fileExtentBox;
                        typename acclib::Buffer<scalar_X, 1u>::FieldViewType fileCellSizeBox;
                        typename acclib::Buffer<scalar_X, 1u>::FieldViewType fileOffsetBox;

                    };
                }

                template<typename T_Settings>
                struct SampledFieldPulse
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "SampledFieldPulse";
                    }
                };
            }

            namespace traits
            {
                namespace detail
                {
                    template<typename T_Settings>
                    struct GetFunctorInjectedE<profiles::SampledFieldPulse<T_Settings>>
                    {
                        using type = profiles::detail::SampledFieldPulseFunctorInjectedE<T_Settings>;
                    };

                    template<typename T_Settings>
                    struct GetFunctorInjectedB<profiles::SampledFieldPulse<T_Settings>>
                    {
                        using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                            typename GetFunctorInjectedE<profiles::SampledFieldPulse<T_Settings>>::type>;
                    };

                    template<typename T_Settings>
                    struct GetPhaseSpeed<profiles::SampledFieldPulse<T_Settings>>
                    {
                        HOST_INLINE scalar_X operator()() const
                        {
                            return sim.scaledUnits.getLightVelocity();
                        }
                    };
                }

                template<typename T_Settings>
                struct GetPeakEField<profiles::SampledFieldPulse<T_Settings>>
                {
                    static constexpr scalar_X value = 0.0_X;
                };
            }
        }
    }
}

#endif
