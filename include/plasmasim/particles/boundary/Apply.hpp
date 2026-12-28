
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/boundary/kinds/DiscardBoundary.hpp"
#include "plasmasim/particles/boundary/Apply_iface.hpp"
#include "plasmasim/particles/boundary/Description.hpp"
#include "plasmasim/particles/boundary/kinds/BounceBoundary.hpp"
#include "plasmasim/particles/boundary/kinds/ThermalReinjection.hpp"

#include <acclib/Environment.hpp>
#include <acclib/boundary/Utility.hpp>
#include <acclib/moduleSystem/IModule.hpp>

#include <cstdint>
#include <list>
#include <stdexcept>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            namespace detail
            {
                template<typename T_ParticleGroup>
                inline void notifyPluginsOfLeave(T_ParticleGroup& species, int32_t const exchangeMode)
                {
                    using PluginPtrList = std::list<acclib::IModule*>;
                    PluginPtrList plugins = Environment<>::get().ModuleConnector().getAllModules();
                    for(PluginPtrList::iterator iter = plugins.begin(); iter != plugins.end(); iter++)
                        (*iter)->onParticleExit(T_ParticleGroup::PageType::getName(), exchangeMode);
                }
            }

            template<typename T_ParticleGroup>
            inline void apply(T_ParticleGroup&& species, uint32_t currentStep)
            {
                auto const neighbourMask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                for(auto exchange : listAxisExchanges())
                {
                    bool hasAdjacentRank = neighbourMask.isBitSet(exchange);
                    if(hasAdjacentRank)
                        continue;

                    detail::notifyPluginsOfLeave(species, exchange);

                    auto axis = acclib::boundary::exchangeAxis(exchange);
                    if(axis >= spatialDims)
                        throw std::runtime_error("The used exchange results into an invalid selected axis.");
                    auto const kind = species.boundaryConfig()[axis].kind;
                    if(kind == Kind::Sink)
                        dispatchBoundary<Kind::Sink>(species, exchange, currentStep);
                    else if(kind == Kind::CyclicEdge)
                        dispatchBoundary<Kind::CyclicEdge>(species, exchange, currentStep);
                    else if(kind == Kind::Reinject)
                        dispatchBoundary<Kind::Reinject>(species, exchange, currentStep);
                    else if(kind == Kind::Bounce)
                        dispatchBoundary<Kind::Bounce>(species, exchange, currentStep);
                    else
                        throw std::runtime_error("Unsupported boundary kind when trying to apply particle boundary");
                }
            }

        }
    }
}
