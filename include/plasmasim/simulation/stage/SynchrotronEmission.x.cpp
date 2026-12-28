
#include "plasmasim/simulation/stage/SynchrotronEmission.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/param/synchrotron_param.hpp"
#include "plasmasim/particles/creation/creation.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/photonEmission/ElectronPhotonEmission.hpp"

#include <acclib/meta/IndexSweep.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

#include <cstdint>

namespace plasmasim::simulation::stage
{
    template<typename T_SpeciesArg>
    struct SpeciesEmission
    {
        using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
        using PageType = typename ResolvedSpecies::PageType;

        using EmissionTargetAlias = typename acclib::traits::FlagTypeLookup<PageType, plasmasim::photonEmission<>>::type;

        using EmissionSpecies = typename acclib::traits::AliasUnwrap<EmissionTargetAlias>::type;

        template<typename T_CellGeometry>
        HOST_INLINE void operator()(
            T_CellGeometry cellGeometry,
            uint32_t const currentStep,
            GridStore<scalar_X, 2>::FieldViewType synchrotronTableBuff,
            std::shared_ptr<GridStore<int32_t, 1>> failureFlags) const
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            auto sourceSpeciesHandle = dc.get<ResolvedSpecies>(PageType::getName());
            auto emissionSpeciesPtr = dc.get<EmissionSpecies>(EmissionSpecies::PageType::getName());

            auto emissionAlgorithm = particles::photonEmission::ElectronPhotonEmission<ResolvedSpecies, EmissionSpecies>(
                currentStep,
                synchrotronTableBuff,
                failureFlags->getDeviceStore().getAccessor());

            particles::creation::spawnParticles(cellGeometry, *sourceSpeciesHandle, emissionAlgorithm, *emissionSpeciesPtr);
            emissionSpeciesPtr->compactAllHoles();
        }
    };

    template<typename T_Numeric>
    T_Numeric SynchrotronEmission::integrateExpSegment(
        T_Numeric const abscissaLeft,
        T_Numeric const abscissaMiddle,
        T_Numeric const abscissaRight,
        T_Numeric const ordinateLeft,
        T_Numeric const ordinateMiddle)
    {
        if(abscissaLeft == abscissaMiddle)
        {
            return 0;
        }
        if(ordinateLeft < 0 || ordinateMiddle < 0)
        {
            std::cerr << "Caught exception when precomputing besselK53Integral" << std::endl;
            std::cerr << ", abscissaLeft: " << abscissaLeft << ", abscissaMiddle: " << abscissaMiddle << ", abscissaRight: " << abscissaRight << std::endl;
            std::cerr << "ordinateLeft: " << ordinateLeft << ", ordinateMiddle: " << ordinateMiddle << std::endl;
            throw std::runtime_error(
                "SynchrotronEmission.hpp: integrateExpSegment(): ordinateLeft and ordinateMiddle must not be negative.");
        }
        if(ordinateLeft == 0 || ordinateMiddle == 0)
        {
            return 0;
        }
        if(ordinateLeft == ordinateMiddle)
        {
            return (abscissaRight - abscissaLeft) * ordinateLeft;
        }

        T_Numeric const b = (math::log(ordinateMiddle) - math::log(ordinateLeft)) / (abscissaMiddle - abscissaLeft);
        T_Numeric const a = ordinateLeft / math::exp(b * abscissaLeft);

        T_Numeric const integral = (a / b) * (math::exp(b * abscissaRight) - math::exp(b * abscissaLeft));
        return integral;
    }

    scalar_64 SynchrotronEmission::besselK53Integral(scalar_64 const zq)
    {
        using plasmasim::particles::photonEmission::params::PhotonRateFunctionParams;

        scalar_64 const zq_log_start = std::log2(zq);
        scalar_64 const zq_log_step = (PhotonRateFunctionParams::logUpperBound - zq_log_start)
                                  / (PhotonRateFunctionParams::samplePointCount - 1);

        scalar_64 integral = 0.;

        scalar_64 abscissaLeft;
        scalar_64 abscissaRight = zq;

        for(unsigned int i = 0; i < PhotonRateFunctionParams::samplePointCount - 1; ++i)
        {
            abscissaLeft = abscissaRight;
            abscissaRight = math::pow(2., zq_log_start + zq_log_step * (i + 1));
            scalar_64 abscissaMiddle = (abscissaLeft + abscissaRight) / 2.0;

            scalar_64 ordinateLeft = std::cyl_bessel_k(5.0 / 3.0, abscissaLeft);
            scalar_64 ordinateMiddle = std::cyl_bessel_k(5.0 / 3.0, abscissaMiddle);
            integral += integrateExpSegment(abscissaLeft, abscissaMiddle, abscissaRight, ordinateLeft, ordinateMiddle);
        }
        return zq * integral;
    }

    scalar_64 SynchrotronEmission::besselK23Term(scalar_64 const x)
    {
        return x * std::cyl_bessel_k(2. / 3, x);
    }

    void SynchrotronEmission::clearFailureFlag()
    {
        failureFlags->getHostStore().getAccessor()(NdVector<1>{0}) = 0;
        failureFlags->copyHostToDevice();
    }

    bool SynchrotronEmission::checkFailureFlag()
    {
        failureFlags->downloadToHost();
        return failureFlags->getHostStore().getAccessor()(NdVector<1>{0}) == true;
    }

    template<typename T_Projector>
    void SynchrotronEmission::writeTableEntry(uint32_t const iZq, T_Projector const accessor, scalar_X const value)
    {
        interpTable->getHostStore().getAccessor()(NdVector<2>{iZq, u32(accessor)}) = value;
    }

    SynchrotronEmission::SynchrotronEmission(TilingDesc const cellSetup) : cellSetup(cellSetup)
    {
        using acclib::particles::traits::SpeciesByFlag;
        using EmittingSpecies = typename SpeciesByFlag<AllSpeciesList, plasmasim::photonEmission<>>::type;

        auto const numEmittingSpecies = acclib::mp_size<EmittingSpecies>::value;
        auto const emissionEnabled = numEmittingSpecies > 0;
        if(emissionEnabled)
        {
            init();
        }
    }

    void SynchrotronEmission::operator()(uint32_t const step)
    {
        using acclib::particles::traits::SpeciesByFlag;
        using EmittingSpecies = typename SpeciesByFlag<AllSpeciesList, plasmasim::photonEmission<>>::type;

        auto const numEmittingSpecies = acclib::mp_size<EmittingSpecies>::value;
        auto const emissionEnabled = numEmittingSpecies > 0;
        if(emissionEnabled)
        {
            acclib::meta::IndexSweep<EmittingSpecies, SpeciesEmission<boost::mpl::_1>> radiationStage;

            radiationStage(
                cellSetup,
                step,
                interpTable->getDeviceStore().getAccessor(),
                failureFlags);

            if constexpr(particles::photonEmission::params::silenceRequirementWarning == false)
            {
                if(checkFailureFlag())
                {
                    if((failureWarned) == false)
                    {
                        printf(
                            "Synchrotron Extension validityMeasure1 or validityMeasure2 failed; should be less than 0.1 "
                            "-> "
                            "reduce the timestep.\n");
                        printf("This warning is printed only once per simulation. Next warnings are dots.\n");
                        failureWarned = true;
                    }
                    printf(".");
                    clearFailureFlag();
                }
            }
        }
    }

    void SynchrotronEmission::init()
    {
        using plasmasim::particles::photonEmission::params::ZqTableParams;
        auto table_extent = NdVector<2>{ZqTableParams::tableEntryCount, 2};
        auto table_layout = ExtentLayout<2>{table_extent};

        interpTable = std::make_shared<GridStore<scalar_X, 2>>(table_layout);
        failureFlags = std::make_shared<GridStore<int32_t, 1>>(NdVector<1>{1});
        clearFailureFlag();
        failureWarned = false;

        constexpr scalar_64 zqExpMin = ZqTableParams::zqPowerMin;
        constexpr scalar_64 zqExpMax = ZqTableParams::zqPowerMax;
        constexpr scalar_64 tableSize = ZqTableParams::tableEntryCount;

        for(uint32_t iZq = 0; iZq < tableSize; iZq++)
        {
            scalar_64 zq = std::pow(2., zqExpMin + (zqExpMax - zqExpMin) * iZq / (tableSize - 1));

            scalar_64 const F1 = besselK53Integral(zq);
            scalar_64 const F2 = besselK23Term(zq);

            writeTableEntry(iZq, TableColumn::f1, static_cast<scalar_X>(F1));
            writeTableEntry(iZq, TableColumn::f2, static_cast<scalar_X>(F2));
        }
        interpTable->copyHostToDevice();
    }
}
