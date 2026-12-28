
#pragma once

#include "plasmasim/particles/filter/All.hpp"

namespace plasmasim
{
    template<typename T_Scheme, typename T_ParticleGroup, typename T_Predicate = particles::filter::All>
    struct FieldScratchOperation
    {
        using FieldUpdater = T_Scheme;
        using Species = T_ParticleGroup;
        using Filter = T_Predicate;

        using LowerHalo = typename FieldUpdater::LowerHalo;
        using UpperHalo = typename FieldUpdater::UpperHalo;

        static std::string getName()
        {
            std::stringstream str;
            str << T_ParticleGroup::PageType::getName();
            str << "_";
            str << T_Predicate::getName();
            str << "_";
            str << T_Scheme::getName();
            return str.str();
        }
    };

    class FieldScratch;

    class ElectricField;

    class MagneticField;

    class CurrentField;

}
