

#pragma once

#include "plasmasim/particles/ionizerModels/byImpact/collisionIonizerCore_iface.hpp"
#include "plasmasim/particles/ionizerModels/byImpact/ionizerSet_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/fieldRateEval_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/ionizerSet_iface.hpp"

namespace plasmasim
{
    namespace ionizerModels
    {
        namespace protonNumbers
        {
            struct SpeciesH_t
            {
                static constexpr scalar_X protonCount = 1.0;
                static constexpr scalar_X neutronCount = 0.0;
            };

            struct DIonEnergies_t
            {
                static constexpr scalar_X protonCount = 1.0;
                static constexpr scalar_X neutronCount = 1.0;
            };

            struct HeIonEnergies_t
            {
                static constexpr scalar_X protonCount = 2.0;
                static constexpr scalar_X neutronCount = 2.0;
            };

            struct SpeciesC_t
            {
                static constexpr scalar_X protonCount = 6.0;
                static constexpr scalar_X neutronCount = 6.0;
            };

            struct SpeciesN_t
            {
                static constexpr scalar_X protonCount = 7.0;
                static constexpr scalar_X neutronCount = 7.0;
            };

            struct OIonEnergies_t
            {
                static constexpr scalar_X protonCount = 8.0;
                static constexpr scalar_X neutronCount = 8.0;
            };

            struct AlIonEnergies_t
            {
                static constexpr scalar_X protonCount = 13.0;
                static constexpr scalar_X neutronCount = 14.0;
            };

            struct Silicon_t
            {
                static constexpr scalar_X protonCount = 14.0;
                static constexpr scalar_X neutronCount = 14.0;
            };

            struct ArIonEnergies_t
            {
                static constexpr scalar_X protonCount = 18.0;
                static constexpr scalar_X neutronCount = 22.0;
            };

            struct CuIonEnergies_t
            {
                static constexpr scalar_X protonCount = 29.0;
                static constexpr scalar_X neutronCount = 34.0;
            };

            struct AuIonEnergies_t
            {
                static constexpr scalar_X protonCount = 79.0;
                static constexpr scalar_X neutronCount = 118.0;
            };
        }

        namespace screenedCharges
        {
            ACCLIB_CONST_VECTOR(
                scalar_X,
                1,
                SpeciesH,
                1.);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                1,
                DIonEnergies,
                1.);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                2,
                HeIonEnergies,
                1.688,
                1.688);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                6,
                SpeciesC,
                3.136,
                3.136,
                3.217,
                3.217,
                5.673,
                5.673);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                7,
                SpeciesN,
                3.834,
                3.834,
                3.834,
                3.874,
                3.874,
                6.665,
                6.665);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                8,
                OIonEnergies,
                4.453,
                4.453,
                4.453,
                4.453,
                4.492,
                4.492,
                7.658,
                7.658);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                13,
                AlIonEnergies,
                4.066,
                4.117,
                4.117,
                8.963,
                8.963,
                8.963,
                8.963,
                8.963,
                8.963,
                8.214,
                8.214,
                12.591,
                12.591);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                14,
                Silicon,
                4.285,
                4.285,
                4.903,
                4.903,
                9.945,
                9.945,
                9.945,
                9.945,
                9.945,
                9.945,
                9.020,
                9.020,
                13.575,
                13.575);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                18,
                ArIonEnergies,
                6.764,
                6.764,
                6.764,
                6.764,
                6.764,
                6.764,
                7.757,
                7.757,
                14.008,
                14.008,
                14.008,
                14.008,
                14.008,
                14.008,
                12.230,
                12.230,
                17.508,
                17.508);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                29,
                CuIonEnergies,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                13.201,
                5.842,
                14.731,
                14.731,
                14.731,
                14.731,
                14.731,
                14.731,
                15.594,
                15.594,
                25.097,
                25.097,
                25.097,
                25.097,
                25.097,
                25.097,
                21.020,
                21.020,
                28.339,
                28.339);

            ACCLIB_CONST_VECTOR(
                scalar_X,
                79,
                AuIonEnergies,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                20.126,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                40.650,
                10.938,
                25.170,
                25.170,
                25.170,
                25.170,
                25.170,
                25.170,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                41.528,
                27.327,
                27.327,
                43.547,
                43.547,
                43.547,
                43.547,
                43.547,
                43.547,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                65.508,
                44.413,
                44.413,
                56.703,
                56.703,
                56.703,
                56.703,
                56.703,
                56.703,
                55.763,
                55.763,
                74.513,
                74.513,
                74.513,
                74.513,
                74.513,
                74.513,
                58.370,
                58.370,
                77.476,
                77.476);
        }
    }

    namespace particles
    {
        namespace ionizerModels
        {
            namespace screeningFitConstants
            {
                constexpr scalar_X FitAlpha = 14.3139;
                constexpr scalar_X FitBeta = 0.6624;

                constexpr scalar_X FITA1 = 3.323e-3;
                constexpr scalar_X FITA2 = 9.718e-1;
                constexpr scalar_X FITA3 = 9.26148e-5;
                constexpr scalar_X FITA4 = 3.10165;

                constexpr scalar_X FITB0 = -1.7630;
                constexpr scalar_X FITB1 = 1.43175;
                constexpr scalar_X FITB2 = 0.31546;

                constexpr scalar_X FITC1 = -0.366667;
                constexpr scalar_X FITC2 = 0.983333;

                constexpr scalar_X LIMIT_MAX_ENERGY_KEV = 50.0;
                constexpr scalar_X LIMIT_MAX_ENERGY = sim.si.conv().electronVoltToJoule(LIMIT_MAX_ENERGY_KEV * 1.0e3);

                constexpr scalar_X LIMIT_LOW_DENSITY = 1.7422e27;

                constexpr scalar_X LIMIT_LOW_TEMPERATURE_EV = 1.0;

            }
        }
    }
}
