
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"

#include <acclib/algorithms/CollectiveReduction.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <memory>

namespace plasmasim
{
    using namespace acclib;

    namespace po = boost::program_options;

    class GaussLawCheck : public IMappedPlugin
    {
    private:
        std::string name;
        std::string prefix;
        std::string triggerInterval;
        std::string const filename;
        TilingDesc* cellSetup;
        std::ofstream output_file;

        std::unique_ptr<algorithms::CollectiveReduction> maxReducer;
        ::acclib::mpi::reductionStrategies::Reduce mpiReductionKind;

        HOST_INLINE void restart(uint32_t restartIteration, std::string const resumeFolder) override;
        HOST_INLINE void checkpoint(uint32_t currentStep, std::string const checkpointFolder) override;

        HOST_INLINE void pluginSetup() override;

    public:
        HOST_INLINE GaussLawCheck();

        virtual ~GaussLawCheck()
        {
        }

        HOST_INLINE void notify(uint32_t currentStep) override;
        HOST_INLINE void setTilingDescription(TilingDesc*) override;
        HOST_INLINE void pluginDeclareOptions(po::options_description& desc) override;
        HOST_INLINE std::string pluginDisplayName() const override;
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup>
            struct SpeciesSuitableForSolver<T_ParticleGroup, GaussLawCheck>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using type = acclib::mp_and<
                    typename acclib::traits::CarriesIdentifiers<PageType, MakeList_t<weighting>>::type,
                    typename acclib::traits::FlagPresence<PageType, relativeCharge<>>::type>;
            };

        }
    }
}

CODE_REGISTER_PLUGIN(plasmasim::GaussLawCheck);

#include "GaussLawCheck_impl.hpp"
