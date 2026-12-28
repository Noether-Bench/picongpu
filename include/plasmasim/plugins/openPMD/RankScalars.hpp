
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/plugins/common/particleMeshDataDefinitions_iface.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"

#    include <acclib/Environment.hpp>
#    include <acclib/types.hpp>

#    include <stdexcept>
#    include <tuple>
#    include <utility>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        template<typename T_ScalarValue, typename T_MetaValue = uint64_t>
        struct WriteRankScalars
        {
            WriteRankScalars(
                std::string const& baseName,
                std::string const& group,
                std::string const& dataset,
                std::string const& attrName = "")
                : baseName(baseName)
                , group(group)
                , dataset(dataset)
                , attrName(attrName)
            {
            }

        private:
            std::tuple<::openPMD::MeshRecordComponent, ::openPMD::Offset, ::openPMD::Extent> prepare(
                WriterThreadState& params,
                uint32_t const currentStep,
                T_MetaValue attribute)
            {
                auto name = baseName + "/" + group + "/" + dataset;
                auto const scalarDatatype = ::openPMD::determineDatatype<T_ScalarValue>();
                using Dimensions = acclib::math::UInt64<spatialDims>;

                log<codeLog::FILE_IO>("openPMD: prepare write %1%D scalars: %2%") % spatialDims % name;

                Dimensions wholeDomainCells = Dimensions::create(1);
                Dimensions subDomainOrigin = Dimensions::create(0);

                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    wholeDomainCells[d] = Environment<spatialDims>::get().DomainDecomposer().getDeviceCounts()[d];
                    subDomainOrigin[d] = Environment<spatialDims>::get().DomainDecomposer().getRankCoord()[d];
                }

                ::openPMD::Series& series = *params.activeSeries;
                ::openPMD::MeshRecordComponent mrc
                    = series.writeIterations()[currentStep].meshes[baseName + "_" + group][dataset];

                if(!attrName.empty())
                {
                    log<codeLog::FILE_IO>("openPMD: write attribute %1% of %2%D scalars: %3%") % attrName % spatialDims
                        % name;

                    mrc.setAttribute(attrName, attribute);
                }

                params.setupRecordDataset<spatialDims>(mrc, scalarDatatype, std::move(wholeDomainCells));

                return std::make_tuple(
                    std::move(mrc),
                    static_cast<::openPMD::Offset>(toStdVector(std::move(subDomainOrigin))),
                    static_cast<::openPMD::Extent>(toStdVector(Dimensions::create(1))));
            }

        public:
            void operator()(
                WriterThreadState& params,
                uint32_t const currentStep,
                T_ScalarValue value,
                T_MetaValue attribute = T_MetaValue())
            {
                auto tuple = prepare(params, currentStep, std::move(attribute));
                auto name = baseName + "/" + group + "/" + dataset;
                log<codeLog::FILE_IO>("openPMD: write %1%D scalars: %2%") % spatialDims % name;

                std::get<0>(tuple).storeChunk(
                    std::make_shared<T_ScalarValue>(value),
                    std::move(std::get<1>(tuple)),
                    std::move(std::get<2>(tuple)));
                params.activeSeries->flush(FlushTargetConfig::Buffer);
            }

        private:
            std::string const baseName, group, dataset, attrName;
            int64_t dataHandleId;
        };

        template<typename T_ScalarValue, typename T_MetaValue = uint64_t>
        struct ReadRankScalars
        {
            void operator()(
                WriterThreadState& params,
                uint32_t const currentStep,
                std::string const& baseName,
                std::string const& group,
                std::string const& dataset,
                T_ScalarValue* value,
                std::string const& attrName = "",
                T_MetaValue* attribute = nullptr)
            {
                auto name = baseName + "/" + group + "/" + dataset;
                log<codeLog::FILE_IO>("openPMD: read %1%D scalars: %2%") % spatialDims % name;


                auto meshLabel = baseName + "/" + group + "/" + dataset;
                ::openPMD::Series& series = *params.activeSeries;
                ::openPMD::MeshRecordComponent mrc
                    = series.iterations[currentStep].open().meshes[baseName + "_" + group][dataset];
                auto ndim = mrc.getDimensionality();
                if(ndim != spatialDims)
                {
                    throw std::runtime_error(std::string("Invalid dimensionality for ") + name);
                }

                NdVector<spatialDims> rankGridCoord = Environment<spatialDims>::get().DomainDecomposer().getRankCoord();
                ::openPMD::Offset start;
                ::openPMD::Extent count;
                ::openPMD::Extent extent = mrc.getExtent();
                start.reserve(ndim);
                count.reserve(ndim);
                for(int d = 0; d < ndim; ++d)
                {
                    start.push_back(rankGridCoord.revert()[d] % extent[d]);
                    count.push_back(1);
                }

                eventHub::currentTransactionEvent().awaitTaskDone();

                log<codeLog::FILE_IO>("openPMD: Schedule read scalar %1%)") % meshLabel;

                std::shared_ptr<T_ScalarValue> loadedScalar = mrc.loadChunk<T_ScalarValue>(start, count);

                mrc.seriesFlush();

                *value = *loadedScalar;

                if(!attrName.empty())
                {
                    log<codeLog::FILE_IO>("openPMD: read attribute %1% for scalars: %2%") % attrName % name;
                    *attribute = mrc.getAttribute(attrName).get<T_MetaValue>();
                }
            }
        };

    }
}

#endif
