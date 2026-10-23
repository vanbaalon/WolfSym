# Locate FLINT 3 (and its GMP/MPFR dependencies). FLINT is linked dynamically
# (ADR-002: LGPL component, relinkable).
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(PC_FLINT QUIET flint)
endif()

find_path(FLINT_INCLUDE_DIR flint/flint.h
  HINTS ${PC_FLINT_INCLUDE_DIRS} /opt/homebrew/include /usr/local/include)
find_library(FLINT_LIBRARY NAMES flint
  HINTS ${PC_FLINT_LIBRARY_DIRS} /opt/homebrew/lib /usr/local/lib)
find_path(GMP_INCLUDE_DIR gmp.h
  HINTS ${PC_FLINT_INCLUDE_DIRS} /opt/homebrew/include /usr/local/include)
find_library(GMP_LIBRARY NAMES gmp
  HINTS ${PC_FLINT_LIBRARY_DIRS} /opt/homebrew/lib /usr/local/lib)
find_library(MPFR_LIBRARY NAMES mpfr
  HINTS ${PC_FLINT_LIBRARY_DIRS} /opt/homebrew/lib /usr/local/lib)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(FLINT
  REQUIRED_VARS FLINT_LIBRARY FLINT_INCLUDE_DIR GMP_LIBRARY GMP_INCLUDE_DIR MPFR_LIBRARY
  VERSION_VAR PC_FLINT_VERSION)

if(FLINT_FOUND AND NOT TARGET FLINT::FLINT)
  add_library(FLINT::FLINT UNKNOWN IMPORTED)
  set_target_properties(FLINT::FLINT PROPERTIES
    IMPORTED_LOCATION "${FLINT_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FLINT_INCLUDE_DIR};${GMP_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "${MPFR_LIBRARY};${GMP_LIBRARY}")
endif()
