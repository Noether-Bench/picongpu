
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/fields/sponge/LayerDepths.hpp"
#include "plasmasim/fields/sponge/pml/Parameters.hpp"
#include "plasmasim/traits/FieldStagger.hpp"
#include "plasmasim/traits/IsFieldLimitedToDomain.hpp"
#include "plasmasim/traits/IsFieldWriteOptional.hpp"

#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/fields/FieldMappingHelper.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/PitchedAccessor.hpp>
#include <acclib/memory/buffers/GridStore.hpp>

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                inline constexpr uint32_t numPmlSlabs = 2 * spatialDims;

                struct PsiComponents
                {
                    scalar_X xy, xz, yx, yz, zx, zy;

                    static constexpr int fieldComponentCount = 6;

                    HOST_DEVICE_INLINE PsiComponents(scalar_X const initialValue = 0._X);

                    HOST_DEVICE_INLINE static const PsiComponents create(scalar_X const initialValue);

                    HOST_DEVICE_INLINE scalar_X& operator[](uint32_t const idx);

                    HOST_DEVICE_INLINE scalar_X const& operator[](uint32_t const idx) const;
                };

                struct SlabBounds
                {
                    acclib::NdVector<spatialDims> begin;
                    acclib::NdVector<spatialDims> end;
                };

                template<typename T_FieldView>
                class SlabStackView
                {
                public:
                    using DataAccessor = T_FieldView;

                    using ValueType = typename DataAccessor::ValueType;

                    using Idx = acclib::NdVector<spatialDims>;

                    SlabStackView(
                        ExtentLayout<spatialDims> const& gridGeometry,
                        std::array<SlabBounds, numPmlSlabs> const& slabBounds,
                        std::array<DataAccessor, numPmlSlabs> const& slabViews);

                    HOST_DEVICE_INLINE ValueType const& operator()(Idx const& idx) const;

                    HOST_DEVICE_INLINE ValueType& operator()(Idx const& idx);

                private:
                    HOST_DEVICE_INLINE std::tuple<Idx, uint32_t> locateInSlab(Idx const& guardedIdx) const;

                    class Layer
                    {
                    public:
                        HOST_DEVICE_INLINE Layer(Idx const& firstIdx = Idx::create(0), Idx const& stopIdx = Idx::create(0));

                        HOST_DEVICE_INLINE Layer(SlabBounds const& inputSlabBounds);

                        HOST_DEVICE_INLINE bool contains(Idx const& idx) const;

                        HOST_DEVICE_INLINE Idx toLayerLocalIdx(Idx const& idx) const;

                    private:
                        Idx firstIdx;

                        Idx size;
                    };

                    std::array<Layer, numPmlSlabs> layers;

                    std::array<DataAccessor, numPmlSlabs> slabViews;

                    Idx const guardDepth;
                };

                class Field
                    : public FieldMappingHelper<TilingDesc>
                    , public IManagedData
                {
                public:
                    using ValueType = PsiComponents;

                    static constexpr int fieldComponentCount = PsiComponents::fieldComponentCount;

                    using SiUnitVector = acclib::math::Vector<scalar_64, fieldComponentCount>;

                    using Buffer = acclib::GridStore<ValueType, spatialDims>;

                    using FieldViewType = acclib::DataAccessor<acclib::PitchedAccessor<ValueType, spatialDims>>;

                    using SlabStackViewType = SlabStackView<FieldViewType>;

                    using TileCellSize = TilingDesc::TileCellSize;

                    HOST_INLINE Field(TilingDesc const& cellSetup, LayerDepths const& wholeDomainThickness);

                    HOST_INLINE static constexpr uint32_t getSlabCount()
                    {
                        return numPmlSlabs;
                    }

                    HOST_INLINE Buffer& getGridStorage(uint32_t slabIndex);

                    HOST_INLINE acclib::ExtentLayout<spatialDims> getCellLayout(uint32_t slabIndex);

                    HOST_INLINE FieldViewType getHostView(uint32_t slabIndex);

                    HOST_INLINE FieldViewType getDeviceView(uint32_t slabIndex);

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabStart(uint32_t slabIndex) const;

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabStop(uint32_t slabIndex) const;

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabExtent(uint32_t slabIndex) const;

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabViewStart(uint32_t slabIndex) const;

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabViewStop(uint32_t slabIndex) const;

                    HOST_INLINE acclib::NdVector<spatialDims> getSlabViewExtent(uint32_t slabIndex) const;

                    HOST_INLINE void assignSlabViews(LayerDepths const& rankThickness);

                    HOST_INLINE SlabStackViewType getDeviceSlabStackView();

                    HOST_INLINE virtual JobTicket asyncExchange(JobTicket predecessorEvent);

                    HOST_INLINE void reset(uint32_t currentStep) override;

                    HOST_INLINE void pushToDevice() override;

                    HOST_INLINE void synchronize() override;

                private:
                    static constexpr uint32_t slabXLow = 0u;
                    static constexpr uint32_t slabXHigh = 1u;
                    static constexpr uint32_t slabYLow = 2u;
                    static constexpr uint32_t slabYHigh = 3u;
                    static constexpr uint32_t slabZLow = 4u;
                    static constexpr uint32_t slabZHigh = 5u;

                    HOST_INLINE void initializeSlabBounds();

                    std::array<std::unique_ptr<Buffer>, numPmlSlabs> slabBuffers;

                    std::array<SlabBounds, numPmlSlabs> slabBounds;

                    std::array<SlabBounds, numPmlSlabs> slabViewBounds;

                    acclib::ExtentLayout<spatialDims> gridGeometry;

                    LayerDepths wholeDomainThickness;
                };

                using SlabStackHandle = Field::SlabStackViewType;

                class ElectricField : public Field
                {
                public:
                    HOST_INLINE ElectricField(TilingDesc const& cellSetup, LayerDepths const& wholeDomainThickness)
                        : Field(cellSetup, wholeDomainThickness)
                    {
                    }

                    HOST_INLINE DatasetKey getSimDataId()
                    {
                        return getName();
                    }

                    HOST_DEVICE_INLINE static SiUnitVector getSiUnit()
                    {
                        return SiUnitVector::create(sim.unit.eFieldScale());
                    }

                    static std::vector<scalar_64> getSiDimension()
                    {
                        return plasmasim::ElectricField::getSiDimension();
                    }

                    static std::string getName()
                    {
                        return "Convolutional PML E";
                    }
                };

                class MagneticField : public Field
                {
                public:
                    HOST_INLINE MagneticField(TilingDesc const& cellSetup, LayerDepths const& wholeDomainThickness)
                        : Field(cellSetup, wholeDomainThickness)
                    {
                    }

                    HOST_INLINE DatasetKey getSimDataId()
                    {
                        return getName();
                    }

                    static SiUnitVector getSiUnit()
                    {
                        return SiUnitVector::create(sim.unit.bFieldScale());
                    }

                    static std::vector<scalar_64> getSiDimension()
                    {
                        return plasmasim::MagneticField::getSiDimension();
                    }

                    static std::string getName()
                    {
                        return "Convolutional PML B";
                    }
                };

            }
        }
    }

    namespace traits
    {
        template<typename T_StaggerKind, typename T_UnderlyingField, uint32_t T_spaceDim>
        struct PmlFieldLocationFromBase
        {
            using Base = FieldStagger<T_StaggerKind, T_UnderlyingField, T_spaceDim>;
            using ComponentLocation = std::remove_cv_t<std::remove_reference_t<decltype(Base{}()[0])>>;
            using Result = ::acclib::math::Vector<ComponentLocation, fields::sponge::pml::PsiComponents::fieldComponentCount> const;

            HOST_DEVICE_INLINE PmlFieldLocationFromBase() = default;

            HOST_DEVICE_INLINE Result operator()() const
            {
                auto const base = Base{}();
                return Result(base[0], base[0], base[1], base[1], base[2], base[2]);
            }
        };

        template<uint32_t T_spaceDim>
        struct FieldStagger<fields::StaggeredCell, fields::sponge::pml::ElectricField, T_spaceDim>
            : PmlFieldLocationFromBase<fields::StaggeredCell, ElectricField, T_spaceDim>
        {
        };

        template<uint32_t T_spaceDim>
        struct FieldStagger<fields::StaggeredCell, fields::sponge::pml::MagneticField, T_spaceDim>
            : PmlFieldLocationFromBase<fields::StaggeredCell, MagneticField, T_spaceDim>
        {
        };

        template<>
        struct IsFieldLimitedToDomain<fields::sponge::pml::ElectricField> : std::true_type
        {
        };

        template<>
        struct IsFieldLimitedToDomain<fields::sponge::pml::MagneticField> : std::true_type
        {
        };

        template<>
        struct IsFieldWriteOptional<fields::sponge::pml::ElectricField> : std::true_type
        {
        };

        template<>
        struct IsFieldWriteOptional<fields::sponge::pml::MagneticField> : std::true_type
        {
        };

    }
}

namespace acclib
{
    namespace traits
    {
        template<>
        struct ComponentElementType<plasmasim::fields::sponge::pml::PsiComponents, false>
        {
            using type = plasmasim::scalar_X;
        };

        template<>
        struct ComponentCountTrait<plasmasim::fields::sponge::pml::PsiComponents, false>
        {
            static constexpr uint32_t value = plasmasim::fields::sponge::pml::PsiComponents::fieldComponentCount;
        };

    }
}

#include "plasmasim/fields/sponge/pml/Field_slabs.hpp"
