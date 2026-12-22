# Finds the single-precision FFTW3 library (fftw3f).
#
# Defines the imported target FFTW3f::fftw3f and the variables FFTW3f_FOUND,
# FFTW3f_INCLUDE_DIR and FFTW3f_LIBRARY. Set FFTW3f_ROOT to search a
# specific installation first.

find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(PC_FFTW3f QUIET fftw3f)
endif()

find_path(FFTW3f_INCLUDE_DIR
  NAMES fftw3.h
  HINTS ${PC_FFTW3f_INCLUDEDIR} ${PC_FFTW3f_INCLUDE_DIRS})

find_library(FFTW3f_LIBRARY
  NAMES fftw3f libfftw3f-3
  HINTS ${PC_FFTW3f_LIBDIR} ${PC_FFTW3f_LIBRARY_DIRS})

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(FFTW3f
  REQUIRED_VARS FFTW3f_LIBRARY FFTW3f_INCLUDE_DIR
  VERSION_VAR PC_FFTW3f_VERSION)

if(FFTW3f_FOUND AND NOT TARGET FFTW3f::fftw3f)
  add_library(FFTW3f::fftw3f UNKNOWN IMPORTED)
  set_target_properties(FFTW3f::fftw3f PROPERTIES
    IMPORTED_LOCATION "${FFTW3f_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FFTW3f_INCLUDE_DIR}")
endif()

mark_as_advanced(FFTW3f_INCLUDE_DIR FFTW3f_LIBRARY)
