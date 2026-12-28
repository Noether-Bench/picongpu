
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/FieldEdgeDamping.hpp"

#include <cstdint>
#include <memory>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            class AbsorberBase : public FieldEdgeDamping
            {
            public:
                AbsorberBase(Kind kind, TilingDesc cellSetup);

                ~AbsorberBase() override = default;

                static AbsorberBase& getActiveBase(TilingDesc cellSetup);

                static void reset();

                exponential::ExpDampingImpl& asExpDampingImpl();

                pml::MatchedLayerImpl& asMatchedLayerImpl();

            protected:
                TilingDesc cellSetup;
            };

            class AbsorberBuilder
            {
            public:
                static AbsorberBuilder& get()
                {
                    static AbsorberBuilder instance;
                    return instance;
                }

                std::unique_ptr<FieldEdgeDamping> make() const;

                std::unique_ptr<AbsorberBase> makeBase(TilingDesc cellSetup) const;

                void assignKind(FieldEdgeDamping::Kind nextKind)
                {
                    kind = nextKind;
                    isConfigured = true;
                }

            private:
                FieldEdgeDamping::Kind kind;
                bool isConfigured = false;
            };

        }
    }
}
