
#pragma once

#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/angleDetector/ParticleDetectorFunctors.hpp"
#include "plasmasim/plugins/angleDetector/param.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/algorithms/math.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/shared/Allocate.hpp>

namespace plasmasim
{
    using namespace acclib;

    struct DetectorBinning
    {
        scalar_X yawLimit;
        scalar_X pitchLimit;
        uint32_t yawBinCount;
        uint32_t pitchBinCount;
        uint32_t energyBinCount;
        scalar_X photonEnergyThreshold;
        scalar_X upperEnergyBound;
        bool useLogEnergyBins;
    };

    struct CalorimeterPageBasis
    {
        vec3_X x;
        vec3_X y;
        vec3_X z;
    };

    template<typename T_DetectorDataBox>
    struct DetectorFunctor
    {
        T_DetectorDataBox m_detectorBox;

        scalar_X const yawLimit;
        scalar_X const pitchLimit;
        uint32_t const yawBinCount;
        uint32_t const pitchBinCount;
        int32_t const energyBinCount;
        scalar_X const photonEnergyThreshold;
        scalar_X const upperEnergyBound;
        bool const useLogEnergyBins;

        vec3_X const calorimeterPageBasisX;
        vec3_X const calorimeterPageBasisY;
        vec3_X const calorimeterPageBasisZ;

        DetectorFunctor(DetectorBinning const& binning, CalorimeterPageBasis const& pageBasis)
            : yawLimit(binning.yawLimit)
            , pitchLimit(binning.pitchLimit)
            , yawBinCount(binning.yawBinCount)
            , pitchBinCount(binning.pitchBinCount)
            , energyBinCount(binning.energyBinCount)
            , photonEnergyThreshold(binning.photonEnergyThreshold)
            , upperEnergyBound(binning.upperEnergyBound)
            , useLogEnergyBins(binning.useLogEnergyBins)
            , calorimeterPageBasisX(pageBasis.x)
            , calorimeterPageBasisY(pageBasis.y)
            , calorimeterPageBasisZ(pageBasis.z)
        {
        }

        HOST_DEVICE_INLINE DetectorFunctor(DetectorFunctor const&) = default;

        HOST_INLINE void setDetectorData(T_DetectorDataBox const& detectorBox)
        {
            this->m_detectorBox = detectorBox;
        }

        HOST_DEVICE_INLINE static int32_t angularBinOf(scalar_X const unitCoord, uint32_t const binCount)
        {
            int32_t binIdx = unitCoord * static_cast<scalar_X>(binCount);
            binIdx = binIdx >= static_cast<int32_t>(binCount) ? binCount - 1 : binIdx;
            return binIdx < 0 ? 0 : binIdx;
        }

        HOST_DEVICE_INLINE vec3_X toPageFrame(vec3_X const& direction) const
        {
            return vec3_X(
                acclib::math::dot(this->calorimeterPageBasisX, direction),
                acclib::math::dot(this->calorimeterPageBasisY, direction),
                acclib::math::dot(this->calorimeterPageBasisZ, direction));
        }

        HOST_DEVICE_INLINE int32_t energyBinOf(scalar_X const energyScale) const
        {
            int32_t const outOfRangeBinCount = 2;
            auto const binCoord = useLogEnergyBins ? acclib::math::log10(energyScale) : energyScale;
            int32_t binIdx
                = acclib::math::floor_to_int(
                      (binCoord - photonEnergyThreshold) / (upperEnergyBound - photonEnergyThreshold)
                      * static_cast<scalar_X>(this->energyBinCount - outOfRangeBinCount))
                  + 1;
            binIdx = binIdx < this->energyBinCount ? binIdx : this->energyBinCount - 1;
            return binIdx > 0 ? binIdx : 0;
        }

        template<typename T_ParticleRef, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_ParticleRef& particle)
        {
            vec3_X const mom = particle[momentum_];
            scalar_X const momentumSq = acclib::math::dot(mom, mom);
            vec3_X unitMomentum = mom * math::rsqrt(momentumSq);

            using namespace acclib::math;
            unitMomentum = toPageFrame(unitMomentum);

            scalar_X const yaw = math::atan2(unitMomentum.x(), unitMomentum.y());
            scalar_X const pitch = math::asin(unitMomentum.z());

            if(math::abs(yaw) < this->yawLimit && math::abs(pitch) < this->pitchLimit)
            {
                vec2_X const normedAnglePos
                    = angleDetector::yawPitchToUnitCoords(yaw, pitch, this->yawLimit, this->pitchLimit);

                int32_t const yawBinIdx = angularBinOf(normedAnglePos.x(), yawBinCount);
                int32_t const pitchBinIdx = angularBinOf(normedAnglePos.y(), pitchBinCount);

                scalar_X const weighting = particle[weighting_];
                scalar_X const normalizedWeight
                    = weighting / static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle());
                scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);
                scalar_X const energyScale = KineticEnergy<>()(mom, mass) / weighting;

                int32_t const energyBinIdx = this->energyBinCount > 1 ? energyBinOf(energyScale) : 0;

                alpaka::atomicAdd(
                    worker.getAccelerator(),
                    &this->m_detectorBox(NdVector<AXES3>(yawBinIdx, pitchBinIdx, energyBinIdx)),
                    energyScale * normalizedWeight,
                    ::alpaka::hierarchy::Threads{});
            }
        }
    };

}
