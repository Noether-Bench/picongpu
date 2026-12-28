

#include "plasmasim/fields/sponge/FieldEdgeDamping.hpp"

#include "plasmasim/fields/sponge/AbsorberBase.hpp"
#include "plasmasim/fields/sponge/param.hpp"
#include "plasmasim/particles/filter/filter.hpp"

#include <acclib/Environment.hpp>

#include <memory>
#include <sstream>
#include <type_traits>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            FieldEdgeDamping::FieldEdgeDamping(Kind const kind) : kind(kind)
            {
                switch(kind)
                {
                case Kind::Exponential:
                    name = std::string{"exponential damping"};
                    break;
                case Kind::None:
                    name = std::string{"none"};
                    break;
                case Kind::Pml:
                    name = std::string{"convolutional PML"};
                    break;
                default:
                    throw std::runtime_error("Unsupported sponge kind requested to be made");
                }
                for(uint32_t axis = 0u; axis < spatialDims; axis++)
                    for(uint32_t direction = 0u; direction < 2u; direction++)
                        layerThickness[axis][direction] = sponge::LAYER_CELLS[axis][direction];
            }

            FieldEdgeDamping& FieldEdgeDamping::get()
            {
                static std::unique_ptr<FieldEdgeDamping> instancePtr = nullptr;
                if(!instancePtr)
                {
                    auto& factory = AbsorberBuilder::get();
                    instancePtr = factory.make();
                }
                return *instancePtr;
            }

            FieldEdgeDamping::Kind FieldEdgeDamping::getAbsorberKind() const
            {
                return kind;
            }

            LayerDepths FieldEdgeDamping::getWholeDomainThickness() const
            {
                LayerDepths layerDepths;
                for(uint32_t axis = 0u; axis < 3u; axis++)
                    for(uint32_t direction = 0u; direction < 2u; direction++)
                        layerDepths(axis, direction) = layerThickness[axis][direction];
                NdVector<AXES3> const periodicAxes
                    = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();
                for(uint32_t axis = 0u; axis < 3u; axis++)
                    if(periodicAxes[axis])
                    {
                        layerDepths(axis, 0) = 0u;
                        layerDepths(axis, 1) = 0u;
                    }
                return layerDepths;
            }

            LayerDepths FieldEdgeDamping::getRankThickness() const
            {
                LayerDepths layerDepths = getWholeDomainThickness();
                auto const exchangeCount = ExchangeCount<spatialDims>::value;
                auto const neighbourMask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                for(uint32_t exchange = 1u; exchange < exchangeCount; exchange++)
                {
                    if(X_GROUP_START % exchange != 0)
                        continue;

                    uint32_t axis = 0;
                    if(exchange >= Y_GROUP_START && exchange <= TOP)
                        axis = 1;
                    if(exchange >= Z_GROUP_START)
                        axis = 2;
                    uint32_t direction = exchange % 2;

                    bool hasAdjacentRank = neighbourMask.isBitSet(exchange);
                    if(hasAdjacentRank)
                        layerDepths(axis, direction) = 0u;
                }
                return layerDepths;
            }

            acclib::traits::PropertyTree FieldEdgeDamping::describeProperties()
            {
                auto& sponge = get();
                auto const layerDepths = sponge.getWholeDomainThickness();
                acclib::traits::PropertyTree propertyList;
                NdVector<AXES3> const periodicFlags
                    = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();

                for(uint32_t i = 1; i < ExchangeCount<spatialDims>::value; ++i)
                {
                    if(X_GROUP_START % i == 0)
                    {
                        std::string const exchangeLabel = NeighborSideNames()[i];
                        NdVector<AXES3> const neighbourOffsets = Mask::getNeighbourOffsets<AXES3>(i);

                        bool wrapsAxis = false;
                        uint32_t axis = 0;
                        uint32_t axisSide = 0;
                        for(uint32_t d = 0; d < spatialDims; d++)
                        {
                            if(neighbourOffsets[d] * periodicFlags[d] != 0)
                                wrapsAxis = true;
                            if(neighbourOffsets[d] != 0)
                                axis = d;
                        }
                        if(neighbourOffsets[axis] > 0)
                            axisSide = 1;

                        std::string boundaryLabel = "open";
                        if(wrapsAxis)
                            boundaryLabel = "periodicFlags";

                        if(boundaryLabel == "open")
                        {
                            std::ostringstream boundaryDetail;
                            boundaryDetail << sponge.name + " over " << layerDepths(axis, axisSide) << " cells";
                            propertyList[exchangeLabel]["param"] = boundaryDetail.str();
                        }
                        else
                        {
                            propertyList[exchangeLabel]["param"] = "none";
                        }

                        propertyList[exchangeLabel]["name"] = boundaryLabel;
                    }
                }
                return propertyList;
            }


        }
    }
}
