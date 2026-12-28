
#pragma once

#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"

#include <acclib/meta/ListCrossProduct.hpp>
#include <acclib/preprocFunctions.hpp>

#include <memory>
#include <vector>

namespace plasmasim
{
    using namespace acclib;

    struct IPluginCreator
    {
        virtual std::shared_ptr<IMappedPlugin> instantiatePlugin() = 0;
    };

    template<typename T_PluginClass>
    struct TypedPluginCreator : IPluginCreator
    {
        std::shared_ptr<IMappedPlugin> instantiatePlugin() override
        {
            return std::make_shared<T_PluginClass>();
        }
    };

    struct PluginCatalog
    {
        static PluginCatalog& get()
        {
            static PluginCatalog instance = PluginCatalog{};
            return instance;
        }

        template<typename T_PluginClass>
        static void enrollSpeciesPlugin()
        {
            using SpeciesPluginPairs = acclib::ListCrossProduct<AllSpeciesList, MakeList_t<T_PluginClass>>;

            using SuitableSpeciesPluginPairs
                = acclib::mp_copy_if<SpeciesPluginPairs, SpeciesPluginTuple::IsSuitable>;

            using SpeciesPluginList
                = acclib::mp_transform<SpeciesPluginTuple::Apply, SuitableSpeciesPluginPairs>;


            meta::IndexSweep<SpeciesPluginList, CreatorAppender<boost::mpl::_1>> appendCreator;
            appendCreator(PluginCatalog::get().pluginCreators);
        }

        template<typename T_PluginClass>
        static void enrollStandAlonePlugin()
        {
            meta::IndexSweep<MakeList_t<T_PluginClass>, CreatorAppender<boost::mpl::_1>> appendCreator;
            appendCreator(PluginCatalog::get().pluginCreators);
        }

        auto getPluginCreators() const
        {
            return pluginCreators;
        }

    private:
        std::vector<std::shared_ptr<IPluginCreator>> pluginCreators;

        PluginCatalog() = default;

        struct SpeciesPluginTuple
        {
            enum Names
            {
                species = 0,
                plugin = 1
            };

            template<typename T_PairVector>
            using Apply = typename boost::mpl::
                apply1<acclib::mp_at_c<T_PairVector, plugin>, acclib::mp_at_c<T_PairVector, species>>::type;

            template<typename T_PairVector>
            struct IsSuitable
            {
                using Species = acclib::mp_at_c<T_PairVector, species>;
                using FieldUpdater = acclib::mp_at_c<T_PairVector, plugin>;

                static constexpr bool value
                    = particles::traits::SpeciesSuitableForSolver<Species, FieldUpdater>::type::value;
            };
        };

        template<typename T_Item>
        struct CreatorAppender
        {
            template<typename T>
            void operator()(T& pluginCreators)
            {
                pluginCreators.push_back(std::make_shared<TypedPluginCreator<T_Item>>());
            }
        };
    };

}

#define CODE_REGISTER_PLUGIN_DO(counter, registerAction, ...)                                                       \
                                                                                                                      \
    namespace plasmasim::plugin                                                                                        \
    {                                                                                                                 \
        struct ACCLIB_JOIN(registrar_, counter)                                                                           \
        {                                                                                                             \
            ACCLIB_JOIN(registrar_, counter)()                                                                            \
            {                                                                                                         \
                plasmasim::PluginCatalog::registerAction<__VA_ARGS__>();                                           \
            }                                                                                                         \
        };                                                                                                            \
    }                                                                                                                 \
    static plasmasim::plugin::ACCLIB_JOIN(registrar_, counter) ACCLIB_JOIN(registrar_instance, counter)                        \
    {                                                                                                                 \
    }

#define CODE_REGISTER_PLUGIN(...) CODE_REGISTER_PLUGIN_DO(__COUNTER__, enrollStandAlonePlugin, __VA_ARGS__)

#define CODE_REGISTER_SPECIES_PLUGIN(...) CODE_REGISTER_PLUGIN_DO(__COUNTER__, enrollSpeciesPlugin, __VA_ARGS__)
