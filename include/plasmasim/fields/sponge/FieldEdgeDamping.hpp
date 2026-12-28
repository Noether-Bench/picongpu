
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/LayerDepths.hpp"

#include <acclib/traits/GetPropertyTree.hpp>

#include <cstdint>
#include <memory>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            class FieldEdgeDamping
            {
            public:
                enum class Kind
                {
                    Exponential,
                    None,
                    Pml
                };

                virtual ~FieldEdgeDamping() = default;

                static FieldEdgeDamping& get();

                Kind getAbsorberKind() const;

                LayerDepths getWholeDomainThickness() const;

                LayerDepths getRankThickness() const;

                static acclib::traits::PropertyTree describeProperties();

            protected:
                uint32_t layerThickness[3][2];

                Kind kind;

                std::string name;

                FieldEdgeDamping(Kind kind);

                friend class AbsorberBuilder;
            };

            namespace exponential
            {
                class ExpDampingImpl;
            }

            namespace pml
            {
                class MatchedLayerImpl;
            }


        }
    }
}
