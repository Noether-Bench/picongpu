#pragma once


#undef BOOST_NOINLINE
#define BOOST_NOINLINE
#include <boost/config.hpp>


#include <boost/utility/in_place_factory.hpp>
#include <boost/utility/typed_in_place_factory.hpp>
#include <boost/optional/optional.hpp>

#if defined(__CUDACC__)
#    pragma nv_diag_save
#    pragma nv_diag_suppress 186
#endif

#include <boost/mp11/detail/mp_count.hpp>

#if defined(__CUDACC__)
#    pragma nv_diag_restore
#endif

#if defined(__clang__) && defined(__CUDACC__)
#    undef BOOST_NO_CXX11_VARIADIC_TEMPLATES
#    undef BOOST_NO_VARIADIC_TEMPLATES
#endif

