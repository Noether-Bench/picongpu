
#pragma once

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/fields/Fields.hpp"
#include "plasmasim/particles/DeviceMemoryPool.hpp"
#include "plasmasim/particles/boundary/Description.hpp"
#include "plasmasim/particles/boundary/Utility.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"

#include <acclib/GuardPolicySet.hpp>
#include <acclib/boundary/Utility.hpp>
#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/workerTeam/LockstepBlockSpec.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/memory/dataRecords/Mask.hpp>
#include <acclib/meta/LookupKeyByAlias.hpp>
#include <acclib/particles/SpeciesDescription.hpp>
#include <acclib/particles/PtclStoreBase.hpp>
#include <acclib/particles/memory/buffers/ParticleStore.hpp>
#include <acclib/particles/HandlingPolicies.hpp>
#include <acclib/traits/StaticNameOf.hpp>
#include <acclib/traits/AliasUnwrap.hpp>
#include <acclib/types.hpp>

#include <array>
#include <memory>
#include <sstream>
#include <string>

namespace plasmasim
{
    using namespace acclib;

    template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
    class SpeciesBuffer
        : public PtclStoreBase<
              SpeciesDescription<
                  T_SpeciesName,
                  std::integral_constant<uint32_t, numPageSlots>,
                  TileCellSize,
                  T_AttrSet,
                  T_FlagSet,
                  acclib::mp_if<
                      acclib::mp_contains<T_FlagSet, typename LookupKeyByAlias<T_FlagSet, boundaryPolicy<>>::type>,
                      typename acclib::traits::AliasUnwrap<
                          typename LookupKeyByAlias<T_FlagSet, boundaryPolicy<>>::type>::type,
                      acclib::GuardPolicySet<
                          acclib::particles::policies::ShareParticles,
                          acclib::particles::policies::SkipParticles>>>,
              TilingDesc,
              DeviceMemoryPool>
        , public IManagedData
    {
    public:
        using SpeciesLayout = acclib::SpeciesDescription<
            T_SpeciesName,
            std::integral_constant<uint32_t, numPageSlots>,
            TileCellSize,
            T_AttrSet,
            T_FlagSet,
            acclib::mp_if<
                acclib::mp_contains<T_FlagSet, typename LookupKeyByAlias<T_FlagSet, boundaryPolicy<>>::type>,
                typename acclib::traits::AliasUnwrap<typename LookupKeyByAlias<T_FlagSet, boundaryPolicy<>>::type>::type,
                acclib::GuardPolicySet<
                    acclib::particles::policies::ShareParticles,
                    acclib::particles::policies::SkipParticles>>>;
        using ParticleSpeciesBaseType = PtclStoreBase<SpeciesLayout, plasmasim::TilingDesc, DeviceMemoryPool>;
        using PageType = typename ParticleSpeciesBaseType::PageType;
        using PageTypeBorder = typename ParticleSpeciesBaseType::PageTypeBorder;
        using ParticleSpeciesBoxType = typename ParticleSpeciesBaseType::ParticleSpeciesBoxType;


        SpeciesBuffer(
            std::shared_ptr<DeviceMemoryPool> const& heap,
            plasmasim::TilingDesc cellSetup,
            DatasetKey dataSlotId);

        void allocateBuffer();

        void update(uint32_t const currentStep);

        template<typename T_TilerFactory>
        inline void shiftBetweenTileCells(T_TilerFactory const& tilerFactory, acclib::TileCellSweep sweep);

        void applyBoundary(uint32_t const currentStep);

        template<
            typename T_SrcSpeciesName,
            typename T_SrcAttrSet,
            typename T_SrcFlagSet,
            typename T_TransformFunctor,
            typename T_SrcPredicate>
        void deviceCloneFrom(
            SpeciesBuffer<T_SrcSpeciesName, T_SrcAttrSet, T_SrcFlagSet>& src,
            T_TransformFunctor& transformFunctor,
            T_SrcPredicate& srcSelectFunctor);

        DatasetKey getSimDataId() override;

        void synchronize() override;

        void pushToDevice() override;

        static std::array<particles::boundary::Description, spatialDims>& boundaryConfig()
        {
            static std::array<particles::boundary::Description, spatialDims> kinds = getDefaultBoundaryConfig();
            return kinds;
        }

        static acclib::traits::PropertyTree describeProperties()
        {
            acclib::traits::PropertyTree propertyList;

            for(auto exchange : particles::boundary::listAxisExchanges())
            {
                auto const axis = acclib::boundary::exchangeAxis(exchange);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                auto const temperature = boundaryConfig()[axis].temperature;

                std::string const exchangeLabel = NeighborSideNames()[exchange];
                propertyList[exchangeLabel]["param"] = std::string("none");
                switch(boundaryConfig()[axis].kind)
                {
                case particles::boundary::Kind::CyclicEdge:
                    propertyList[exchangeLabel]["name"] = "periodicFlags";
                    break;
                case particles::boundary::Kind::Sink:
                    propertyList[exchangeLabel]["name"] = "absorbing";
                    propertyList[exchangeLabel]["param"] = std::string("without field correction");
                    break;
                case particles::boundary::Kind::Bounce:
                    propertyList[exchangeLabel]["name"] = "reflecting";
                    break;
                case particles::boundary::Kind::Reinject:
                    propertyList[exchangeLabel]["name"] = "reinjecting";
                    propertyList[exchangeLabel]["param"]
                        = std::string("thermal, T=") + std::to_string(temperature) + "keV";
                    break;
                default:
                    propertyList[exchangeLabel]["name"] = "unknown";
                }
            }
            return propertyList;
        }

        template<typename T_Integrator>
        void push(uint32_t const currentStep);

    private:
        DatasetKey m_dataSlotId;

        size_t exchangeBufferBytes(uint32_t ex) const;

        ElectricField* electricField;
        MagneticField* magneticField;

        static std::array<particles::boundary::Description, spatialDims> getDefaultBoundaryConfig()
        {
            using namespace particles::boundary;
            std::array<Description, spatialDims> result;
            NdVector<AXES3> const periodicFlags
                = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();
            for(uint32_t d = 0; d < spatialDims; d++)
            {
                result[d].kind = (periodicFlags[d] ? Kind::CyclicEdge : Kind::Sink);
                result[d].offset = 0u;
            }
            return result;
        }
    };

}

namespace acclib
{
    namespace traits
    {
        template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
        struct StaticNameOf<::plasmasim::SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>>
        {
            using type = T_SpeciesName;
        };

    }

    namespace workerTeam::traits
    {
        template<typename T_SpeciesName, typename T_FlagSet, typename T_AttrSet>
        struct DeriveBlockConfig<plasmasim::SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>> : std::true_type
        {
            static constexpr uint32_t pageCapacity
                = plasmasim::SpeciesBuffer<T_SpeciesName, T_FlagSet, T_AttrSet>::PageType::pageCapacity;
            using type = LockstepBlockSpec<math::CT::UInt32<pageCapacity>>;
        };
    }
}
