
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdint>

namespace plasmasim::simulation::stage
{
    class SynchrotronEmission
    {
    private:
        template<typename T_Numeric>
        T_Numeric integrateExpSegment(
            T_Numeric const abscissaLeft,
            T_Numeric const abscissaMiddle,
            T_Numeric const abscissaRight,
            T_Numeric const ordinateLeft,
            T_Numeric const ordinateMiddle);

        scalar_64 besselK53Integral(scalar_64 const zq);

        scalar_64 besselK23Term(scalar_64 const x);

        void clearFailureFlag();

        bool checkFailureFlag();

        template<typename T_Projector>
        void writeTableEntry(uint32_t const iZq, T_Projector const accessor, scalar_X const value);

    public:
        SynchrotronEmission(TilingDesc const cellSetup);

        void operator()(uint32_t const step);

    private:
        void init();

        TilingDesc cellSetup;

        std::shared_ptr<GridStore<scalar_X, 2>> interpTable;
        enum struct TableColumn : uint32_t
        {
            f1 = 0u,
            f2 = 1u
        };

        constexpr uint32_t u32(TableColumn const t)
        {
            return static_cast<uint32_t>(t);
        }

        std::shared_ptr<GridStore<int32_t, 1>> failureFlags;
        bool failureWarned;
    };
}
