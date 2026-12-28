

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/identifier/alias.hpp>
#include <acclib/identifier/identifier.hpp>
#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/IdAllocator.hpp>
#include <acclib/particles/Identifier.hpp>

#include <cstdint>

namespace plasmasim
{
    alias(position);

    value_slot_callable(
        uint64_t,
        particleSerial,
        ([](auto const& worker, IdCounter& idCounter) constexpr { return idCounter.takeNextId(worker); }),
        (acclib::particles::identifier::ValueCopier{}),
        (acclib::particles::identifier::ValueInitializer{}));

    value_slot(vecD_X, position_code, vecD_X::create(0.));

    value_slot(vec3_X, momentum, vec3_X::create(0.));

    value_slot(vec3_X, momentumPrevious, vec3_X::create(0._X));

    value_slot(scalar_X, weighting, 0._X);

    value_slot(scalar_X, weightDampingScale, 1._X);

    value_slot(vec3_X, fieldSampleE, vec3_X::create(0.));

    value_slot(vec3_X, fieldSampleB, vec3_X::create(0.));

    value_slot(bool, emissionMask, false);

    value_slot(bool, transitionEmissionMask, false);

    value_slot(scalar_X, heldElectrons, 0._X);

    alias(ionizationModels);

    alias(bindingEnergies);

    alias(protonNumbers);

    alias(screenedCharges);

    value_slot(NdVector<spatialDims>, gridPositionCells, NdVector<spatialDims>());

    alias(shape);

    alias(particleMover);

    alias(photonEmission);

    alias(interpolation);

    alias(current);

    alias(relativeMass);

    alias(relativeCharge);

    alias(relativeDensity);

    alias(exchangeMemorySettings);

    alias(boundaryPolicy);

}
