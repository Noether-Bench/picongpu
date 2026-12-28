
#pragma once

#include "plasmasim/defines.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                struct Parameters
                {
                    Parameters()
                        : normalizedSigmaPeak(vecD_X::create(0.0_X))
                        , sigmaKappaExponent(0.0_X)
                        , kappaPeak(vecD_X::create(0.0_X))
                        , normalizedAlphaPeak(vecD_X::create(0.0_X))
                        , alphaExponent(0.0_X)
                    {
                    }

                    vecD_X normalizedSigmaPeak;

                    scalar_X sigmaKappaExponent;

                    vecD_X kappaPeak;

                    vecD_X normalizedAlphaPeak;

                    scalar_X alphaExponent;
                };

            }
        }
    }
}
