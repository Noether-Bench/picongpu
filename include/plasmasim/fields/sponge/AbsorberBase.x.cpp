
#include "plasmasim/fields/sponge/AbsorberBase.hpp"

#include "plasmasim/fields/sponge/ExponentialAbsorber.hpp"
#include "plasmasim/fields/sponge/NoAbsorber.hpp"
#include "plasmasim/fields/sponge/pml/Pml.hpp"
#include "plasmasim/particles/filter/filter.hpp"

#include <cstdint>
#include <memory>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            AbsorberBase::AbsorberBase(Kind const kind, TilingDesc const cellSetup)
                : FieldEdgeDamping(kind)
                , cellSetup(cellSetup)
            {
            }

            namespace
            {
                std::unique_ptr<AbsorberBase> absorberBaseInstance = nullptr;
            }

            AbsorberBase& AbsorberBase::getActiveBase(TilingDesc const cellSetup)
            {
                if(!absorberBaseInstance)
                {
                    auto& factory = AbsorberBuilder::get();
                    absorberBaseInstance = factory.makeBase(cellSetup);
                }
                else if(absorberBaseInstance->cellSetup != cellSetup)
                    throw std::runtime_error("AbsorberBase::getActiveBase() called with a different mapping description");
                return *absorberBaseInstance;
            }

            void AbsorberBase::reset()
            {
                absorberBaseInstance.reset();
            }

            exponential::ExpDampingImpl& AbsorberBase::asExpDampingImpl()
            {
                auto* result = dynamic_cast<exponential::ExpDampingImpl*>(this);
                if(!result)
                    throw std::runtime_error("Invalid conversion of sponge to ExpDampingImpl");
                return *result;
            }

            pml::MatchedLayerImpl& AbsorberBase::asMatchedLayerImpl()
            {
                auto* result = dynamic_cast<pml::MatchedLayerImpl*>(this);
                if(!result)
                    throw std::runtime_error("Invalid conversion of sponge to MatchedLayerImpl");
                return *result;
            }

            std::unique_ptr<FieldEdgeDamping> AbsorberBuilder::make() const
            {
                if(!isConfigured)
                    throw std::runtime_error("FieldEdgeDamping factory used before being initialized");
                auto const instance = FieldEdgeDamping{kind};
                return std::make_unique<FieldEdgeDamping>(instance);
            }

            std::unique_ptr<AbsorberBase> AbsorberBuilder::makeBase(TilingDesc const cellSetup) const
            {
                if(!isConfigured)
                    throw std::runtime_error("FieldEdgeDamping factory used before being initialized");
                if(kind == FieldEdgeDamping::Kind::Pml)
                    return std::make_unique<pml::MatchedLayerImpl>(cellSetup);
                if(kind == FieldEdgeDamping::Kind::Exponential)
                    return std::make_unique<exponential::ExpDampingImpl>(cellSetup);
                if(kind == FieldEdgeDamping::Kind::None)
                    return std::make_unique<none::NoAbsorberImpl>(cellSetup);
                throw std::runtime_error("Unsupported sponge kind requested to be made");
            }

        }
    }
}
