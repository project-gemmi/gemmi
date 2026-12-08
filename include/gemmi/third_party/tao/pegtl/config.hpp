// Copyright (c) 2017-2020 Dr. Colin Hirsch and Daniel Frey
// Please see LICENSE for license or visit https://github.com/taocpp/PEGTL/

#ifndef TAO_PEGTL_CONFIG_HPP
#define TAO_PEGTL_CONFIG_HPP

// Compatibility, remove with 3.0.0
#ifdef TAOCPP_PEGTL_NAMESPACE
#define TAO_PEGTL_NAMESPACE TAOCPP_PEGTL_NAMESPACE
#endif

#ifndef TAO_PEGTL_NAMESPACE
#define TAO_PEGTL_NAMESPACE pegtl
#endif

// Default visibility for exception types that are thrown in one shared
// library and caught in another (e.g. parse_error thrown in libgemmi_cpp
// and caught in the Python module). With -fvisibility=hidden each library
// would otherwise get its own typeinfo, and libc++ compares typeinfo by
// address, so the catch would not match. MSVC matches exceptions by name.
#ifndef TAO_PEGTL_DEFAULT_VISIBILITY
#if defined(__GNUC__) && !defined(_WIN32) && !defined(__CYGWIN__)
#define TAO_PEGTL_DEFAULT_VISIBILITY __attribute__((visibility("default")))
#else
#define TAO_PEGTL_DEFAULT_VISIBILITY
#endif
#endif

// Enable some improvements to the readability of
// demangled type names under some circumstances.
// #define TAO_PEGTL_PRETTY_DEMANGLE

#endif
