// Copyright 2017 Global Phasing Ltd.

#include <gemmi/sprintf.hpp>
#if __cpp_lib_to_chars >= 201611L
# define GEMMI_HAS_CHARCONV
#endif
#include <gemmi/numb.hpp>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdarg.h>  // for va_list

#ifdef USE_STD_SNPRINTF  // useful for benchmarking and testing only
# include <cstdio>
# include <algorithm> // for min
#else
# define STB_SPRINTF_IMPLEMENTATION
# define STB_SPRINTF_STATIC
# define STB_SPRINTF_NOUNALIGNED 1
// Making functions from stb_sprintf static may trigger warnings.
# if defined(__GNUC__)
#  pragma GCC diagnostic ignored "-Wunused-function"
# endif
# if defined(__clang__)
#  pragma clang diagnostic ignored "-Wunused-function"
# endif

// To use system stb_sprintf.h (not recommended, but some Linux distros
// don't like bundled libraries) define GEMMI_USE_SYSTEM_STB or remove
// third_party/stb_sprintf.h.
# if defined(__has_include)
#  if !__has_include("../third_party/stb_sprintf.h")
#   define GEMMI_USE_SYSTEM_STB 1
#  endif
# endif
# ifdef GEMMI_USE_SYSTEM_STB
#  pragma message("Using system stb_sprintf.h, not the bundled one. It may not work.")
#  include <stb/stb_sprintf.h>
# else
#  include "../third_party/stb_sprintf.h"
# endif
#endif  // USE_STD_SNPRINTF

namespace gemmi {

// We copy functions from sprintf.h only to have them declared with GEMMI_DLL.
int sprintf_z(char *buf, char const *fmt, ...) {
  int result;
  va_list va;
  va_start(va, fmt);
#ifdef USE_STD_SNPRINTF
  result = std::vsprintf(buf, fmt, va);
#else
  result = STB_SPRINTF_DECORATE(vsprintfcb)(0, 0, buf, fmt, va);
#endif
  va_end(va);
  return result;
}

int snprintf_z(char *buf, int count, char const *fmt, ...) {
  // With count <= 0 nothing is written, only the length is returned.
  // stbsp_vsnprintf() writes outside buf when count <= 0 and buf != NULL
  // (CVE-2026-79516), so in this case we pass NULL.
  if (count <= 0) {
    count = 0;
    buf = nullptr;
  }
  int result;
  va_list va;
  va_start(va, fmt);
#ifdef USE_STD_SNPRINTF
  result = std::vsnprintf(buf, count, fmt, va);
  // stbsp_snprintf always returns a zero-terminated string
  if (count > 0)
    buf[std::min(result, count-1)] = '\0';
#else
  result = STB_SPRINTF_DECORATE(vsnprintf)(buf, count, fmt, va);
#endif
  va_end(va);
  return result;
}

namespace {

// Some standard libraries provide only the integer overloads of to_chars.
#ifdef GEMMI_HAS_CHARCONV
using std::to_chars;

// Prefer a non-template exact match. Reject conversions to other types.
template<typename T>
void to_chars(char*, char*, T) = delete;

template<typename T>
auto shortest(char* first, char* last, T value, int)
    -> decltype(to_chars(first, last, value).ptr) {
  auto result = to_chars(first, last, value);
  return result.ec == std::errc() ? result.ptr : nullptr;
}
#endif

template<typename T>
char* shortest(char*, char*, T, long) { return nullptr; }

template<typename T>
bool round_trips(const std::string& text, T value) {
  // The structure reader parses a double even for float fields.
  T parsed = static_cast<T>(cif::as_number(text));
  return parsed == value && (value != 0 || std::signbit(parsed) == std::signbit(value));
}

template<typename T>
std::string format_exact(T value) {
  if (!std::isfinite(value))
    return to_str(value);
  char buf[64];
  if (char* end = shortest(buf, buf + sizeof(buf), value, 0)) {
    std::string text(buf, end);
    if (round_trips(text, value))
      return text;
  }
  using Limits = std::numeric_limits<T>;
  for (int digits = Limits::digits10; digits <= Limits::max_digits10; ++digits) {
    int n = snprintf_z(buf, sizeof(buf), "%.*g", digits, static_cast<double>(value));
    if (n > 0 && n < static_cast<int>(sizeof(buf))) {
      std::string text(buf, n);
      if (round_trips(text, value))
        return text;
    }
  }
  // A system snprintf may use a locale-specific decimal separator.
  std::ostringstream stream;
  stream.imbue(std::locale::classic());
  stream << std::setprecision(Limits::max_digits10) << value;
  std::string text = stream.str();
  if (!stream || !round_trips(text, value))
    fail("Cannot format a finite value for exact CIF reconstruction: ", text);
  return text;
}

}  // namespace

std::string to_str_exact(double value) { return format_exact(value); }
std::string to_str_exact(float value) { return format_exact(value); }

}  // namespace gemmi
