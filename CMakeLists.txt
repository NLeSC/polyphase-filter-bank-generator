cmake_minimum_required(VERSION 3.21)

# The version lives in include/pfb/version.h, so code and build agree.
file(STRINGS include/pfb/version.h PFB_VERSION_LINES REGEX "#define PFB_VERSION_(MAJOR|MINOR|PATCH) ")
foreach(line IN LISTS PFB_VERSION_LINES)
  string(REGEX MATCH "PFB_VERSION_([A-Z]+) +([0-9]+)" _ "${line}")
  set(PFB_VERSION_${CMAKE_MATCH_1} ${CMAKE_MATCH_2})
endforeach()

project(pfb
  VERSION ${PFB_VERSION_MAJOR}.${PFB_VERSION_MINOR}.${PFB_VERSION_PATCH}
  DESCRIPTION "Polyphase filter bank generator"
  LANGUAGES CXX)

option(PFB_BUILD_TESTS "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(PFB_BUILD_DEMOS "Build the demo programs" ${PROJECT_IS_TOP_LEVEL})
option(PFB_BUILD_WEB_DEMO "Build the web demo (a small local web server)" OFF)
option(PFB_INSTALL "Install the library, headers and CMake package" ${PROJECT_IS_TOP_LEVEL})

include(GNUInstallDirs)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
find_package(FFTW3f REQUIRED)
find_package(Threads REQUIRED)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# ------------------------------------------------------------------ library

add_library(pfb
  src/FilterBank.cc
  src/FIR.cc
  src/PPF.cc
  src/OversampledPPF.cc
  src/InversePPF.cc
  src/FFT.cc
  src/FFTWPlannerLock.cc)
add_library(pfb::pfb ALIAS pfb)

target_include_directories(pfb
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE
    src)
target_compile_features(pfb PUBLIC cxx_std_20)
target_link_libraries(pfb PRIVATE FFTW3f::fftw3f PUBLIC Threads::Threads)
target_compile_options(pfb PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)

set_target_properties(pfb PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}  # 0.x: minor versions may break the ABI
  POSITION_INDEPENDENT_CODE ON)

# -------------------------------------------------------------- tests, demos

if(PFB_BUILD_TESTS)
  enable_testing()
  add_executable(run_tests tests/run_tests.cc)
  target_link_libraries(run_tests PRIVATE pfb::pfb FFTW3f::fftw3f)
  add_test(NAME pfb_tests COMMAND run_tests ${CMAKE_CURRENT_SOURCE_DIR}/tests/data)
endif()

if(PFB_BUILD_DEMOS)
  add_executable(polyphase-filter-bank-generator demo/Main.cc)
  target_link_libraries(polyphase-filter-bank-generator PRIVATE pfb::pfb)
  add_executable(reconstruction-demo demo/ReconstructionDemo.cc)
  target_link_libraries(reconstruction-demo PRIVATE pfb::pfb)
endif()

if(PFB_BUILD_WEB_DEMO)
  add_executable(pfb-web-demo web/server.cc)
  target_link_libraries(pfb-web-demo PRIVATE pfb::pfb FFTW3f::fftw3f Threads::Threads)
  target_include_directories(pfb-web-demo SYSTEM PRIVATE third_party/httplib)
  target_compile_definitions(pfb-web-demo PRIVATE PFB_WEB_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/web/static")
endif()

# ------------------------------------------------------------------ install

if(PFB_INSTALL)
  include(CMakePackageConfigHelpers)

  set(PFB_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/pfb)

  install(TARGETS pfb EXPORT pfbTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY include/pfb DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

  install(EXPORT pfbTargets NAMESPACE pfb:: DESTINATION ${PFB_CMAKE_DIR})
  configure_package_config_file(cmake/pfbConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/pfbConfig.cmake
    INSTALL_DESTINATION ${PFB_CMAKE_DIR})
  # Before 1.0, a minor version may change the interface.
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/pfbConfigVersion.cmake
    COMPATIBILITY SameMinorVersion)
  install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/pfbConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/pfbConfigVersion.cmake
    cmake/FindFFTW3f.cmake
    DESTINATION ${PFB_CMAKE_DIR})

  # pkg-config, for builds without CMake.
  if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
    set(PFB_PC_LIBDIR "${CMAKE_INSTALL_LIBDIR}")
  else()
    set(PFB_PC_LIBDIR "\${prefix}/${CMAKE_INSTALL_LIBDIR}")
  endif()
  if(IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
    set(PFB_PC_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
  else()
    set(PFB_PC_INCLUDEDIR "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
  endif()
  configure_file(cmake/pfb.pc.in ${CMAKE_CURRENT_BINARY_DIR}/pfb.pc @ONLY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/pfb.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
endif()
