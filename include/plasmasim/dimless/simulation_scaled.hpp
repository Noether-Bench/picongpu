

#pragma once

#include "plasmasim/param/precision_param.hpp"

#include <acclib/math/FixedVector.hpp>
#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    struct Sim
    {
        struct CodeUnits
        {
            template<typename T_Item = scalar_X>
            static constexpr math::Vector<T_Item, 3u> getCellExtent()
            {
                return precisionConvert<T_Item>(si.getCellExtent() / unit.length());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getStepSize()
            {
                return static_cast<T_Item>(si.getStepSize() / unit.time());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getLightVelocity()
            {
                return static_cast<T_Item>(si.getLightVelocity() / unit.speed());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getReferenceMass()
            {
                return static_cast<T_Item>(si.getReferenceMass() / unit.mass());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getReferenceCharge()
            {
                return static_cast<T_Item>(si.getReferenceCharge() / unit.charge());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getReferenceDensity()
            {
                return static_cast<T_Item>(si.getReferenceDensity() * unit.length() * unit.length() * unit.length());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getLeptonMass()
            {
                return static_cast<T_Item>(si.getLeptonMass() / unit.mass());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getElementaryCharge()
            {
                return static_cast<T_Item>(si.getElementaryCharge() / unit.charge());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getPermeability()
            {
                return static_cast<T_Item>(si.getPermeability() / unit.length() / unit.mass() * unit.charge() * unit.charge());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getPermittivity()
            {
                return static_cast<T_Item>(
                    1. / scaledUnits.getPermeability<T_Item>() / scaledUnits.getLightVelocity<T_Item>() / scaledUnits.getLightVelocity<T_Item>());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getInvSpeedSquared()
            {
                return static_cast<T_Item>(1. / scaledUnits.getLightVelocity<T_Item>() / scaledUnits.getLightVelocity<T_Item>());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getImpedance()
            {
                return static_cast<T_Item>(scaledUnits.getPermeability<T_Item>() * scaledUnits.getLightVelocity<T_Item>());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getReducedPlanck()
            {
                return static_cast<T_Item>(si.getReducedPlanck() / unit.energyScale() / unit.time());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getHalfHartreeEnergy()
            {
                return static_cast<T_Item>(si.getHalfHartreeEnergy() / unit.energyScale());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item get_electronVolt()
            {
                return static_cast<T_Item>(si.get_electronVolt() / unit.energyScale());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getHartreeLength()
            {
                return static_cast<T_Item>(si.getHartreeLength() / unit.length());
            }

            template<typename T_Item = scalar_X>
            static constexpr T_Item getElectronRadius()
            {
                return static_cast<T_Item>(si.getElectronRadius() / unit.length());
            }

            struct Convert
            {
                template<typename T_Item = scalar_X>
                constexpr T_Item electronVoltToJoule(T_Item eV = 1.0) const
                {
                    return eV * static_cast<T_Item>(scaledUnits.get_electronVolt());
                }

                template<typename T_Item = scalar_X>
                constexpr T_Item hartreeEnergyToJoule(T_Item hartreeEnergy = 1.0) const
                {
                    return static_cast<T_Item>(si.conv().hartreeEnergyToJoule(hartreeEnergy) / unit.energyScale());
                }

                template<typename T_Item = scalar_X>
                constexpr T_Item hartreeTimeToTime(T_Item hartreeTime = 1.0) const
                {
                    return static_cast<T_Item>(si.conv().hartreeTimeToTime(hartreeTime) / unit.time());
                }


                template<typename T_Item = scalar_X>
                constexpr T_Item eFieldToHartreeField(T_Item eFieldScale = 1.0) const
                {
                    return static_cast<T_Item>(si.conv().eFieldToHartreeField(eFieldScale * unit.eFieldScale()));
                }

                template<typename T_Item = scalar_X>
                constexpr T_Item timeToHartreeTime(T_Item time = 1.0) const
                {
                    return static_cast<T_Item>(si.conv().timeToHartreeTime(time * unit.time()));
                }
            };

            static constexpr Convert conv()
            {
                return Convert{};
            }
        };

        struct PhysicalValues
        {
            static constexpr vec3_64 getCellExtent()
            {
                return {SI::VOXEL_WIDTH_SI, SI::VOXEL_HEIGHT_SI, SI::VOXEL_DEPTH_SI};
            }

            static constexpr scalar_64 getStepSize()
            {
                return SI::TIME_STEP_SI;
            }

            static constexpr scalar_64 getLightVelocity()
            {
                return SI::VACUUM_LIGHT_VELOCITY_SI;
            }

            static constexpr scalar_64 getReferenceDensity()
            {
                return SI::REFERENCE_DENSITY_SI;
            }

            static constexpr scalar_64 getReferenceMass()
            {
                return SI::REFERENCE_MASS_SI;
            }

            static constexpr scalar_64 getReferenceCharge()
            {
                return SI::REFERENCE_CHARGE_SI;
            }

            static constexpr scalar_64 getLeptonMass()
            {
                return SI::ELECTRON_REST_MASS_SI;
            }

            static constexpr scalar_64 getElementaryCharge()
            {
                return SI::NEGATIVE_UNIT_CHARGE_SI;
            }

            static constexpr scalar_64 getPermeability()
            {
                return SI::VACUUM_PERMEABILITY_SI;
            }

            static constexpr scalar_64 getPermittivity()
            {
                return 1.0 / getPermeability() / getLightVelocity() / getLightVelocity();
            }

            static constexpr scalar_64 getInvSpeedSquared()
            {
                return 1.0 / getLightVelocity() / getLightVelocity();
            }

            static constexpr scalar_64 getImpedance()
            {
                return getPermeability() * getLightVelocity();
            }

            static constexpr scalar_64 getReducedPlanck()
            {
                return 1.054571817e-34;
            }

            static constexpr scalar_64 getHalfHartreeEnergy()
            {
                return conv().electronVoltToJoule(13.605693122990);
            }

            static constexpr scalar_64 get_electronVolt()
            {
                return 1.602176634e-19;
            }

            static constexpr scalar_64 getHartreeLength()
            {
                return 5.29177210544e-11;
            }

            static constexpr scalar_64 getAvogadroNumber()
            {
                return 6.02214076e23;
            }

            static constexpr scalar_64 getElectronRadius()
            {
                return getElementaryCharge() * getElementaryCharge()
                       / (4.0 * PI * getPermittivity() * getLeptonMass() * getLightVelocity() * getLightVelocity());
            }

            struct Convert
            {
                constexpr scalar_64 electronVoltToJoule(scalar_64 eV = 1.0) const
                {
                    return eV * si.get_electronVolt();
                }

                constexpr scalar_64 jouleToElectronVolt(scalar_64 energyInJoule = 1.0) const
                {
                    return energyInJoule / si.get_electronVolt();
                }

                constexpr scalar_64 hartreeEnergyToJoule(scalar_64 hartreeEnergy = 1.0) const
                {
                    return hartreeEnergy * hartreeUnit.energyScale();
                }

                constexpr scalar_64 jouleToHartreeEnergy(scalar_64 energyInJoule = 1.0) const
                {
                    return energyInJoule / hartreeUnit.energyScale();
                }

                constexpr scalar_64 hartreeEnergyToElectronVolt(scalar_64 hartreeEnergy = 1.0) const
                {
                    return jouleToElectronVolt(hartreeEnergyToJoule(hartreeEnergy));
                }

                constexpr scalar_64 electronVoltToHartreeEnergy(scalar_64 ev = 1.0) const
                {
                    return ev / hartreeEnergyToElectronVolt(1.0);
                }

                constexpr scalar_64 hartreeFieldToEField(scalar_64 hartreeField = 1.0) const
                {
                    return hartreeField * hartreeUnit.eFieldScale();
                }

                constexpr scalar_64 eFieldToHartreeField(scalar_64 eFieldScale = 1.0) const
                {
                    return eFieldScale / hartreeUnit.eFieldScale();
                }

                constexpr scalar_64 hartreeTimeToTime(scalar_64 hartreeTime = 1.0) const
                {
                    return hartreeTime * hartreeUnit.time();
                }

                constexpr scalar_64 timeToHartreeTime(scalar_64 time = 1.0) const
                {
                    return time / hartreeUnit.time();
                }
            };

            static constexpr Convert conv()
            {
                return Convert{};
            }
        };

        struct HartreeUnits
        {
            static constexpr scalar_64 energyScale()
            {
                return 2.0 * si.getHalfHartreeEnergy();
            }

            static constexpr scalar_64 eFieldScale()
            {
                return 5.14e11;
            }

            static constexpr scalar_64 time()
            {
                return 2.4189e-17;
            }
        };

        struct UnitScales
        {
            static constexpr scalar_64 length()
            {
                return time() * speed();
            }

            static constexpr scalar_64 time()
            {
                return si.getStepSize();
            }

            static constexpr scalar_64 speed()
            {
                return si.getLightVelocity();
            }

            static constexpr scalar_64 mass()
            {
                return si.getReferenceMass() * nominalNumParticlesPerMacroParticle();
            }

            static constexpr scalar_64 charge()
            {
                return -1.0 * si.getReferenceCharge() * nominalNumParticlesPerMacroParticle();
            }

            static constexpr scalar_64 energyScale()
            {
                return mass() * length() * length() / (time() * time());
            }

            static constexpr scalar_64 eFieldScale()
            {
                return 1.0 / (time() * time() / mass() / length() * charge());
            }

            static constexpr scalar_64 bFieldScale()
            {
                return mass() / (time() * charge());
            }

            static constexpr scalar_64 nominalNumParticlesPerMacroParticle()
            {
                return (si.getReferenceDensity() * si.getCellExtent().componentProduct())
                       / static_cast<scalar_64>(getNominalNumParticlesPerCell());
            }
        };

        static constexpr uint32_t getNominalNumParticlesPerCell()
        {
            return NOMINAL_PARTICLES_PER_VOXEL;
        }

        static constexpr uint32_t dim()
        {
            static_assert(
                spatialDims == SIMULATION_DIM,
                "Preprocessor define SIMULATION_DIM and spatialDims must be equal! see file dimension_param.hpp");
            return spatialDims;
        }

        static constexpr CodeUnits scaledUnits{};
        static constexpr PhysicalValues si{};
        static constexpr UnitScales unit{};
        static constexpr HartreeUnits hartreeUnit{};
    };

    constexpr auto sim = Sim{};
}
