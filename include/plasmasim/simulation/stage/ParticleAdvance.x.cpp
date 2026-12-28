
#include "plasmasim/simulation/stage/ParticleAdvance.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/boundary/Apply.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/communication/DeferredTransfer.hpp>
#include <acclib/eventHub/Manager.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include <algorithm>
#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        template<typename T_SpeciesArg>
        struct SpeciesAdvancer
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            template<typename T_TaskList>
            HOST_INLINE void operator()(uint32_t const currentStep, JobTicket const& inputTask, T_TaskList& updateTask)
                const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto species = dc.get<ResolvedSpecies>(PageType::getName());

                eventHub::openTransaction(inputTask);
                species->update(currentStep);
                species->applyBoundary(currentStep);
                JobTicket ev = eventHub::closeTransaction();
                updateTask.push_back(ev);
            }
        };

        template<typename T_SpeciesArg>
        struct SpeciesExchange
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            template<typename T_TaskList>
            HOST_INLINE void operator()(T_TaskList& updateTaskList, T_TaskList& commTaskList) const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto species = dc.get<ResolvedSpecies>(PageType::getName());

                JobTicket updateTask(*(updateTaskList.begin()));

                updateTaskList.pop_front();
                commTaskList.push_back(communication::asyncExchange(*species, updateTask));
            }
        };

        struct FullSpeciesAdvance
        {
            static void joinAll(JobTicket& combined, std::list<JobTicket> const& tasks)
            {
                std::for_each(tasks.begin(), tasks.end(), [&combined](JobTicket const& task) { combined += task; });
            }

            HOST_INLINE void operator()(
                uint32_t const currentStep,
                JobTicket const& inputTask,
                JobTicket& advanceTask,
                JobTicket& transferEvent) const
            {
                using TaskList = std::list<JobTicket>;
                TaskList updateTaskList;
                TaskList commTaskList;

                using PushableSpeciesList =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, particleMover<>>::type;
                meta::IndexSweep<PushableSpeciesList, SpeciesAdvancer<boost::mpl::_1>> speciesAdvanceLoop;
                speciesAdvanceLoop(currentStep, inputTask, updateTaskList);

                joinAll(advanceTask, updateTaskList);

                meta::IndexSweep<PushableSpeciesList, particles::SpeciesExchange<boost::mpl::_1>>
                    speciesExchanger;
                speciesExchanger(updateTaskList, commTaskList);

                joinAll(transferEvent, commTaskList);
            }
        };
    }

    namespace simulation
    {
        namespace stage
        {
            void ParticleAdvance::operator()(uint32_t const step, acclib::JobTicket& transferEvent) const
            {
                acclib::JobTicket initTask = eventHub::currentTransactionEvent();
                acclib::JobTicket updateTask;
                plasmasim::particles::FullSpeciesAdvance fullSpeciesAdvance;
                fullSpeciesAdvance(step, initTask, updateTask, transferEvent);
                eventHub::assignTransactionEvent(updateTask);
            }
        }
    }
}
