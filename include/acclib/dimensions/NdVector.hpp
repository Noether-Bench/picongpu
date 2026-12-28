
#pragma once

#include "acclib/algorithms/TypeConvert.hpp"
#include "acclib/algorithms/math.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/traits/ComponentCountTrait.hpp"
#include "acclib/traits/ComponentElementType.hpp"
#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    template<uint32_t T_spaceDim>
    using MemSpace = math::Vector<BufferIndexType, T_spaceDim>;

    template<unsigned T_spaceDim>
    class NdVector : public math::Vector<int, T_spaceDim>
    {
    public:
        static constexpr uint32_t Dim = T_spaceDim;
        using BaseType = math::Vector<int, T_spaceDim>;

        constexpr NdVector() : BaseType(BaseType::create(0))
        {
        }

        constexpr NdVector(NdVector const&) = default;

        HOST_DEVICE_INLINE constexpr NdVector& operator=(NdVector const&) = default;

        template<typename T_CoordType>
        HOST_DEVICE_INLINE explicit NdVector(alpaka::Vec<::alpaka::DimInt<T_spaceDim>, T_CoordType> const& value)
        {
            for(uint32_t i = 0u; i < T_spaceDim; i++)
                (*this)[T_spaceDim - 1 - i] = value[i];
        }

        template<typename... T_Args, typename = std::enable_if_t<(std::is_convertible_v<T_Args, int> && ...)>>
        constexpr NdVector(T_Args&&... args) : BaseType(std::forward<T_Args>(args)...)
        {
            static_assert(sizeof...(T_Args) == T_spaceDim, "Number of arguments must be equal to the NdVector dimension.");
        }

        constexpr NdVector(BaseType const& vec) : BaseType(vec)
        {
        }

        HOST_DEVICE_INLINE NdVector(math::SizeVector<T_spaceDim> const& vec)
        {
            for(uint32_t i = 0; i < T_spaceDim; ++i)
            {
                (*this)[i] = static_cast<int>(vec[i]);
            }
        }

        HOST_DEVICE_INLINE static NdVector<T_spaceDim> create(int value = 1)
        {
            NdVector<T_spaceDim> tmp;
            for(uint32_t i = 0; i < T_spaceDim; ++i)
            {
                tmp[i] = value;
            }
            return tmp;
        }

        HOST_DEVICE_INLINE int numAxes() const
        {
            return T_spaceDim;
        }

        HOST_INLINE bool anyComponentExceeds(MemSpace<T_spaceDim> const& other) const
        {
            for(uint32_t i = 0; i < T_spaceDim; ++i)
            {
                if((*this)[i] > other[i])
                    return true;
            }
            return false;
        }

        HOST_DEVICE_INLINE operator math::SizeVector<T_spaceDim>() const
        {
            math::SizeVector<T_spaceDim> result;
            for(uint32_t i = 0; i < T_spaceDim; i++)
                result[i] = static_cast<size_t>((*this)[i]);
            return result;
        }
    };

    namespace traits
    {
        template<unsigned T_spaceDim>
        struct ComponentElementType<NdVector<T_spaceDim>, false>
        {
            using type = typename NdVector<T_spaceDim>::type;
        };

        template<unsigned T_spaceDim>
        struct ComponentCountTrait<NdVector<T_spaceDim>, false>
        {
            static constexpr uint32_t value = T_spaceDim;
        };

    }

    namespace algorithms
    {
        namespace precisionConvert
        {
            template<unsigned T_DimensionCount>
            struct TypeConvert<int, acclib::NdVector<T_DimensionCount>>
            {
                using result = acclib::NdVector<T_DimensionCount> const;

                constexpr result operator()(acclib::NdVector<T_DimensionCount> const& vector) const
                {
                    return vector;
                }
            };

            template<typename T_CastTarget, unsigned T_DimensionCount>
            struct TypeConvert<T_CastTarget, acclib::NdVector<T_DimensionCount>>
            {
                using result = ::acclib::math::Vector<T_CastTarget, T_DimensionCount>;

                constexpr result operator()(acclib::NdVector<T_DimensionCount> const& vector) const
                {
                    return result(vector);
                }
            };

        }
    }

}
