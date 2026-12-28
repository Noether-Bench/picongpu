
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/pml/Field.hpp"

#include <acclib/assert.hpp>
#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdint>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                namespace detail
                {
                    HOST_DEVICE_INLINE acclib::NdVector<spatialDims> makeIndex(int const x, int const y, int const z)
                    {
                        auto const idx = acclib::NdVector<3>{x, y, z};
                        acclib::NdVector<spatialDims> result;
                        for(uint32_t dim = 0u; dim < spatialDims; dim++)
                            result[dim] = idx[dim];
                        return result;
                    }

                    HOST_INLINE void checkWholeDomainThickness(
                        ExtentLayout<spatialDims> const& gridGeometry,
                        LayerDepths const& wholeDomainThickness)
                    {
                        auto const gridSize = gridGeometry.coreExtentND();
                        auto const lowBorderSize = wholeDomainThickness.getLowBorder();
                        auto const highBorderSize = wholeDomainThickness.getHighBorder();
                        for(uint32_t dim = 0u; dim < spatialDims; ++dim)
                        {
                            if(lowBorderSize[dim] > gridSize[dim] || highBorderSize[dim] > gridSize[dim])
                            {
                                std::ostringstream msg;
                                msg << "Requested global PML layerDepths exceeds local domain in dimension " << dim
                                    << " (negative=" << lowBorderSize << ", positive=" << highBorderSize
                                    << ", partitionExtent=" << gridSize[dim] << ").";
                                throw std::out_of_range(msg.str());
                            }
                        }
                    }

                    HOST_INLINE uint64_t countCells(acclib::NdVector<spatialDims> const& size)
                    {
                        uint64_t result = 1u;
                        for(uint32_t dim = 0u; dim < spatialDims; ++dim)
                            result *= size[dim];
                        return result;
                    }

                    HOST_INLINE acclib::NdVector<spatialDims> requiredAllocExtent(acclib::NdVector<spatialDims> const& size)
                    {
                        if(countCells(size) == 0u)
                            return acclib::NdVector<spatialDims>::create(1);
                        return size;
                    }

                }

                HOST_DEVICE_INLINE PsiComponents::PsiComponents(scalar_X const initialValue  )
                    : xy(initialValue)
                    , xz(initialValue)
                    , yx(initialValue)
                    , yz(initialValue)
                    , zx(initialValue)
                    , zy(initialValue)
                {
                }

                HOST_DEVICE_INLINE const PsiComponents PsiComponents::create(scalar_X const initialValue)
                {
                    return PsiComponents{initialValue};
                }

                HOST_DEVICE_INLINE scalar_X& PsiComponents::operator[](uint32_t const idx)
                {
                    return *(&xy + idx);
                }

                HOST_DEVICE_INLINE scalar_X const& PsiComponents::operator[](uint32_t const idx) const
                {
                    return *(&xy + idx);
                }

                template<typename T_Value>
                SlabStackView<T_Value>::SlabStackView(
                    ExtentLayout<spatialDims> const& gridGeometry,
                    std::array<SlabBounds, numPmlSlabs> const& inputSlabBounds,
                    std::array<DataAccessor, numPmlSlabs> const& inputSlabViews)
                    : slabViews(inputSlabViews)
                    , guardDepth(gridGeometry.guardExtentND())
                {
                    for(uint32_t i = 0u; i < numPmlSlabs; ++i)
                        layers[i] = Layer(inputSlabBounds[i]);
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE typename SlabStackView<T_Value>::ValueType const& SlabStackView<T_Value>::operator()(
                    Idx const& idx) const
                {
                    auto const [slotIdx, slabIndex] = locateInSlab(idx);
                    return slabViews[slabIndex](slotIdx);
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE typename SlabStackView<T_Value>::ValueType& SlabStackView<T_Value>::operator()(Idx const& idx)
                {
                    auto const [slotIdx, slabIndex] = locateInSlab(idx);
                    return slabViews[slabIndex](slotIdx);
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE std::tuple<typename SlabStackView<T_Value>::Idx, uint32_t> SlabStackView<
                    T_Value>::locateInSlab(Idx const& guardedIdx) const
                {
                    auto const idx = guardedIdx - guardDepth;
                    uint32_t slabIndex = 0u;
                    for(auto const& layer : layers)
                    {
                        if(layer.contains(idx))
                            return std::make_tuple(layer.toLayerLocalIdx(idx), slabIndex);
                        slabIndex++;
                    }
                    ACCLIB_ASSERT_MSG(false, "PML index is outside of allocated PML slabs.");
                    return std::make_tuple(detail::makeIndex(0, 0, 0), uint32_t{0u});
                };

                template<typename T_Value>
                HOST_DEVICE_INLINE SlabStackView<T_Value>::Layer::Layer(Idx const& firstIdx, Idx const& stopIdx)
                    : firstIdx{firstIdx}
                    , size{stopIdx - firstIdx}
                {
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE SlabStackView<T_Value>::Layer::Layer(SlabBounds const& inputSlabBounds)
                    : firstIdx{inputSlabBounds.begin}
                    , size{inputSlabBounds.end - inputSlabBounds.begin}
                {
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE bool SlabStackView<T_Value>::Layer::contains(Idx const& idx) const
                {
                    for(uint32_t dim = 0u; dim < spatialDims; dim++)
                        if((idx[dim] < firstIdx[dim]) || (idx[dim] >= firstIdx[dim] + size[dim]))
                            return false;
                    return true;
                }

                template<typename T_Value>
                HOST_DEVICE_INLINE typename SlabStackView<T_Value>::Idx SlabStackView<T_Value>::Layer::toLayerLocalIdx(
                    Idx const& idx) const
                {
                    return idx - firstIdx;
                }

                Field::Field(TilingDesc const& cellSetup, LayerDepths const& wholeDomainThickness)
                    : FieldMappingHelper<TilingDesc>(cellSetup)
                    , gridGeometry(cellSetup.getCellLayout())
                    , wholeDomainThickness(wholeDomainThickness)
                {
                    detail::checkWholeDomainThickness(gridGeometry, wholeDomainThickness);
                    initializeSlabBounds();

                    auto const noGuardExtent = acclib::NdVector<spatialDims>::create(0);
                    uint32_t slabIndex = 0u;
                    for(auto& pmlLayer : slabBuffers)
                    {
                        auto const size = detail::requiredAllocExtent(slabBounds[slabIndex].end - slabBounds[slabIndex].begin);
                        pmlLayer = std::make_unique<Buffer>(acclib::ExtentLayout<spatialDims>(size, noGuardExtent));
                        ++slabIndex;
                    }

                    assignSlabViews(wholeDomainThickness);
                }

                void Field::initializeSlabBounds()
                {
                    auto const gridSize = gridGeometry.coreExtentND();
                    auto const lowBorderSize = wholeDomainThickness.getLowBorder();
                    auto const highBorderSize = wholeDomainThickness.getHighBorder();
                    auto const highBorderStart = gridSize - highBorderSize;

                    using detail::makeIndex;
                    auto gridExtentZ = 0;

                    if constexpr(spatialDims == AXES3)
                    {
                        slabBounds[slabZLow] = SlabBounds{
                            detail::makeIndex(0, 0, 0),
                            detail::makeIndex(gridSize[0], gridSize[1], lowBorderSize[2])};
                        slabBounds[slabZHigh] = SlabBounds{
                            detail::makeIndex(0, 0, highBorderStart[2]),
                            detail::makeIndex(gridSize[0], gridSize[1], gridSize[2])};
                        gridExtentZ = gridSize[2];
                    }

                    slabBounds[slabXLow]
                        = SlabBounds{detail::makeIndex(0, 0, 0), detail::makeIndex(lowBorderSize[0], gridSize[1], gridExtentZ)};
                    slabBounds[slabXHigh] = SlabBounds{
                        detail::makeIndex(highBorderStart[0], 0, 0),
                        detail::makeIndex(gridSize[0], gridSize[1], gridExtentZ)};
                    slabBounds[slabYLow]
                        = SlabBounds{detail::makeIndex(0, 0, 0), detail::makeIndex(gridSize[0], lowBorderSize[1], gridExtentZ)};
                    slabBounds[slabYHigh] = SlabBounds{
                        detail::makeIndex(0, highBorderStart[1], 0),
                        detail::makeIndex(gridSize[0], gridSize[1], gridExtentZ)};
                }

                Field::Buffer& Field::getGridStorage(uint32_t const slabIndex)
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return *slabBuffers[slabIndex];
                }

                acclib::ExtentLayout<spatialDims> Field::getCellLayout(uint32_t const slabIndex)
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBuffers[slabIndex]->getCellLayout();
                }

                Field::FieldViewType Field::getHostView(uint32_t const slabIndex)
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBuffers[slabIndex]->getHostStore().getAccessor();
                }

                Field::FieldViewType Field::getDeviceView(uint32_t const slabIndex)
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBuffers[slabIndex]->getDeviceStore().getAccessor();
                }

                acclib::NdVector<spatialDims> Field::getSlabStart(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBounds[slabIndex].begin;
                }

                acclib::NdVector<spatialDims> Field::getSlabStop(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBounds[slabIndex].end;
                }

                acclib::NdVector<spatialDims> Field::getSlabExtent(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabBounds[slabIndex].end - slabBounds[slabIndex].begin;
                }

                acclib::NdVector<spatialDims> Field::getSlabViewStart(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabViewBounds[slabIndex].begin;
                }

                acclib::NdVector<spatialDims> Field::getSlabViewStop(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabViewBounds[slabIndex].end;
                }

                acclib::NdVector<spatialDims> Field::getSlabViewExtent(uint32_t const slabIndex) const
                {
                    ACCLIB_ASSERT(slabIndex < numPmlSlabs);
                    return slabViewBounds[slabIndex].end - slabViewBounds[slabIndex].begin;
                }

                void Field::assignSlabViews(LayerDepths const& rankThickness)
                {
                    auto const gridSize = gridGeometry.coreExtentND();
                    auto const lowBorderSize = rankThickness.getLowBorder();
                    auto const highBorderSize = rankThickness.getHighBorder();
                    auto const highBorderStart = gridSize - highBorderSize;

                    using detail::makeIndex;
                    auto highBorderStartZ = 0;
                    auto lowBorderSizeZ = 0;

                    if constexpr(spatialDims == AXES3)
                    {
                        slabViewBounds[slabZLow]
                            = SlabBounds{makeIndex(0, 0, 0), makeIndex(gridSize[0], gridSize[1], lowBorderSize[2])};
                        slabViewBounds[slabZHigh] = SlabBounds{
                            makeIndex(0, 0, highBorderStart[2]),
                            makeIndex(gridSize[0], gridSize[1], gridSize[2])};
                        highBorderStartZ = highBorderStart[2];
                        lowBorderSizeZ = lowBorderSize[2];
                    }

                    slabViewBounds[slabYLow] = SlabBounds{
                        makeIndex(lowBorderSize[0], 0, lowBorderSizeZ),
                        makeIndex(highBorderStart[0], lowBorderSize[1], highBorderStartZ)};
                    slabViewBounds[slabYHigh] = SlabBounds{
                        makeIndex(lowBorderSize[0], highBorderStart[1], lowBorderSizeZ),
                        makeIndex(highBorderStart[0], gridSize[1], highBorderStartZ)};

                    slabViewBounds[slabXLow] = SlabBounds{
                        makeIndex(0, 0, lowBorderSizeZ),
                        makeIndex(lowBorderSize[0], gridSize[1], highBorderStartZ)};
                    slabViewBounds[slabXHigh] = SlabBounds{
                        makeIndex(highBorderStart[0], 0, lowBorderSizeZ),
                        makeIndex(gridSize[0], gridSize[1], highBorderStartZ)};
                }

                Field::SlabStackViewType Field::getDeviceSlabStackView()
                {
                    std::array<FieldViewType, numPmlSlabs> slabViews;
                    uint32_t slabIndex = 0u;
                    for(auto& slabViewRef : slabViews)
                    {
                        slabViewRef = getDeviceView(slabIndex);
                        ++slabIndex;
                    }
                    return SlabStackViewType{gridGeometry, slabViewBounds, slabViews};
                }

                JobTicket Field::asyncExchange(JobTicket predecessorEvent)
                {
                    auto event = predecessorEvent;
                    for(auto& pmlLayer : slabBuffers)
                        event += pmlLayer->asyncExchange(event);
                    return event;
                }

                void Field::reset(uint32_t)
                {
                    for(auto& pmlLayer : slabBuffers)
                    {
                        pmlLayer->getHostStore().reset(true);
                        pmlLayer->getDeviceStore().reset(false);
                    }
                }

                void Field::pushToDevice()
                {
                    for(auto& pmlLayer : slabBuffers)
                        pmlLayer->copyHostToDevice();
                }

                void Field::synchronize()
                {
                    for(auto& pmlLayer : slabBuffers)
                        pmlLayer->downloadToHost();
                }

            }
        }
    }
}
