
#pragma once

#include "acclib/math/vector/Vector.hpp"
#include "acclib/preprocFunctions.hpp"
#include "acclib/types.hpp"

#if (ACCLIB_DEVICE_COMPILE == 1)
#    define ACCLIB_USING_STATIC_CONST_VECTOR_NAMESPACE(id)                                                             \
        using namespace ACCLIB_JOIN(acclib_static_const_vector_device, id)
#else
#    define ACCLIB_USING_STATIC_CONST_VECTOR_NAMESPACE(id)                                                             \
        using namespace ACCLIB_JOIN(acclib_static_const_vector_host, id)
#endif

#if ALPAKA_LANG_CUDA || ALPAKA_LANG_HIP
#    define ACCLIB_STATIC_CONST_VECTOR_DIM_DEF_CUDA(id, Name, Type, ...)                                               \
        namespace ACCLIB_JOIN(acclib_static_const_vector_device, id)                                                    \
        {                                                                                                             \
                                                                     \
            __device__ const Type ACCLIB_JOIN(Name, _data)[] = {__VA_ARGS__};                                          \
        }
#else
#    define ACCLIB_STATIC_CONST_VECTOR_DIM_DEF_CUDA(id, Name, Type, ...)
#endif

#define ACCLIB_STATIC_CONST_VECTOR_DIM_DEF(id, Name, Type, Dim, count, ...)                                            \
    namespace ACCLIB_JOIN(acclib_static_const_storage, id)                                                              \
    {                                                                                                                 \
        ACCLIB_STATIC_CONST_VECTOR_DIM_DEF_CUDA(id, Name, Type, __VA_ARGS__);                                          \
        namespace ACCLIB_JOIN(acclib_static_const_vector_host, id)                                                      \
        {                                                                                                             \
                                                                       \
            [[maybe_unused]] constexpr Type ACCLIB_JOIN(Name, _data)[] = {__VA_ARGS__};                                \
        }                                                          \
                                          \
        ACCLIB_USING_STATIC_CONST_VECTOR_NAMESPACE(id);                                                                \
        template<typename T_Item, uint32_t T_spaceDim>                                                                     \
        struct ImmutableVectorStorage                                                                                      \
        {                                                                                                             \
            ACCLIB_CASSERT_MSG(                                                                                        \
                __CONST_VECTOR_dimension_needs_to_be_less_than_or_equal_to_the_number_of_arguments__,           \
                Dim <= count);                                                                                        \
            typedef T_Item type;                                                                                      \
            static constexpr uint32_t dim = T_spaceDim;                                                                    \
                                                                                                                      \
            HOST_DEVICE_INLINE const type& operator[](const int idx) const                                                      \
            {                                                                                                         \
                                                                        \
                return ACCLIB_JOIN(Name, _data)[idx];                                                                  \
            }                                                                                                         \
        };                                                                                                            \
                                            \
        typedef const acclib::math::Vector<Type, Dim, ImmutableVectorStorage<Type, Dim>> ACCLIB_JOIN(Name, _t);              \
    }                                                                   \
    using namespace ACCLIB_JOIN(acclib_static_const_storage, id)

#if ALPAKA_LANG_CUDA || ALPAKA_LANG_HIP
#    define ACCLIB_STATIC_CONST_VECTOR_DIM_INSTANCE_CUDA(Name, id)                                                     \
        namespace ACCLIB_JOIN(acclib_static_const_vector_device, id)                                                    \
        {                                                                                                             \
                                                                                  \
            [[maybe_unused]] __device__ constexpr ACCLIB_JOIN(Name, _t) Name{};                                        \
        }
#else
#    define ACCLIB_STATIC_CONST_VECTOR_DIM_INSTANCE_CUDA(Name, id)
#endif

#define ACCLIB_STATIC_CONST_VECTOR_DIM_INSTANCE(id, Name, Type, Dim, count, ...)                                       \
    namespace ACCLIB_JOIN(acclib_static_const_storage, id)                                                              \
    {                                                                                                                 \
                                                                \
        ACCLIB_STATIC_CONST_VECTOR_DIM_INSTANCE_CUDA(Name, id)                                                         \
        namespace ACCLIB_JOIN(acclib_static_const_vector_host, id)                                                      \
        {                                                                                                             \
                                                                                     \
            [[maybe_unused]] constexpr ACCLIB_JOIN(Name, _t) Name{};                                                   \
        }                                                          \
    }

#define ACCLIB_STATIC_CONST_VECTOR_DIM(id, Name, Type, Dim, count, ...)                                                \
    ACCLIB_STATIC_CONST_VECTOR_DIM_DEF(id, Name, Type, Dim, count, __VA_ARGS__);                                       \
    ACCLIB_STATIC_CONST_VECTOR_DIM_INSTANCE(id, Name, Type, Dim, count, __VA_ARGS__)


#define ACCLIB_CONST_VECTOR_DEF(type, dim, name, ...)                                                                  \
    ACCLIB_STATIC_CONST_VECTOR_DIM_DEF(__COUNTER__, name, type, dim, ACCLIB_COUNT_ARGS(type, __VA_ARGS__), __VA_ARGS__)

#define ACCLIB_CONST_VECTOR(type, dim, name, ...)                                                                      \
    ACCLIB_STATIC_CONST_VECTOR_DIM(__COUNTER__, name, type, dim, ACCLIB_COUNT_ARGS(type, __VA_ARGS__), __VA_ARGS__)
