cmake_minimum_required(VERSION 3.14)
project(MadVoro
  VERSION 1.0.0
  LANGUAGES CXX
  DESCRIPTION "Massively distributed construction of 3D Voronoi diagrams"
)

if(CMAKE_CXX_COMPILER_ID MATCHES "^(Intel|IntelLLVM)$")
  add_compile_options(-fp-model precise)
endif()

# Only set these as defaults when MadVoro is the top-level project.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
      Debug Release RelWithDebInfo MinSizeRel)
  endif()

  set(CMAKE_CXX_STANDARD 17 CACHE STRING "")
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)

  # --- Compiler flags (aligned with RICH/config/compiler_flags.cmake) ---

  set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG -g1" CACHE STRING "" FORCE)
  set(CMAKE_CXX_FLAGS_DEBUG   "-O0 -g3 -gdwarf-3 -D_GLIBCXX_ASSERTIONS" CACHE STRING "" FORCE)

  string(APPEND CMAKE_CXX_FLAGS " -fno-omit-frame-pointer")
  string(APPEND CMAKE_CXX_FLAGS " -fstrict-aliasing")
  string(APPEND CMAKE_CXX_FLAGS " -fno-common")
  string(APPEND CMAKE_CXX_FLAGS " -rdynamic")
endif()

# ---------- Options ----------
option(MADVORO_WITH_MPI   "Build with MPI support"   OFF)
option(MADVORO_WITH_HDF5  "Build with HDF5 support"  OFF)
option(MADVORO_WITH_VTK   "Build with VTK support"   OFF)
option(MADVORO_WITH_VCL   "Build with VCL (Vector Class Library) support" OFF)
option(MADVORO_BUILD_EXAMPLES "Build example programs" OFF)
option(MADVORO_BUILD_REGRESSION_TESTS "Build THUNDER regression test executables" OFF)
option(MADVORO_USE_EXACT_INTEGER_FALLBACK
  "Use exact integer fallback for uncertain 3D predicates" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# ---------- External dependencies directory ----------
# When building standalone, users run install_deps.sh to clone dependencies
# into deps/.  The directory is auto-detected; override with -DMADVORO_DEPS_DIR=...
if(NOT DEFINED MADVORO_DEPS_DIR)
  set(MADVORO_DEPS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/deps")
endif()
get_filename_component(_deps "${MADVORO_DEPS_DIR}" ABSOLUTE)
if(IS_DIRECTORY "${_deps}")
  message(STATUS "MadVoro deps: ${_deps}")
  include_directories("${_deps}")
else()
  message(STATUS "MadVoro deps directory not found: ${_deps} (standalone deps unavailable)")
endif()

if(NOT DEFINED MADVORO_MESH_DECOMPOSER_DIR)
  set(MADVORO_MESH_DECOMPOSER_DIR "${MADVORO_DEPS_DIR}/MeshDecomposer3D")
endif()
get_filename_component(_mesh_decomposer "${MADVORO_MESH_DECOMPOSER_DIR}" ABSOLUTE)
if(IS_DIRECTORY "${_mesh_decomposer}")
  set(_madvoro_dependency_includes "${CMAKE_BINARY_DIR}/madvoro_dependency_includes")
  file(MAKE_DIRECTORY "${_madvoro_dependency_includes}")
  set(_mesh_decomposer_alias "${_madvoro_dependency_includes}/MeshDecomposer3D")
  if(EXISTS "${_mesh_decomposer_alias}" OR IS_SYMLINK "${_mesh_decomposer_alias}")
    file(REMOVE "${_mesh_decomposer_alias}")
  endif()
  file(CREATE_LINK "${_mesh_decomposer}" "${_mesh_decomposer_alias}" SYMBOLIC)
  message(STATUS "MadVoro mesh decomposer: ${_mesh_decomposer}")
  include_directories("${_madvoro_dependency_includes}")
else()
  message(STATUS "MadVoro mesh decomposer directory not found: ${_mesh_decomposer}")
endif()

# ---------- Required dependencies ----------
find_package(Boost 1.74.0 REQUIRED)
find_package(OpenMP REQUIRED)

# ---------- Optional dependencies ----------
if(MADVORO_WITH_MPI)
  # Prefer the MPI wrapper selected by the caller's PATH so FindMPI does not
  # pick a vendor-specific wrapper (e.g. Intel MPI's mpiicpx) over OpenMPI.
  if(NOT MPI_CXX_COMPILER)
    find_program(_madvoro_mpi_cxx_wrapper NAMES mpicxx mpic++ mpiCC)
    if(_madvoro_mpi_cxx_wrapper)
      set(MPI_CXX_COMPILER "${_madvoro_mpi_cxx_wrapper}"
          CACHE FILEPATH "MPI C++ compiler wrapper" FORCE)
      get_filename_component(_madvoro_mpi_bin_dir
          "${_madvoro_mpi_cxx_wrapper}" DIRECTORY)
      find_program(_madvoro_mpi_launcher NAMES mpiexec mpirun
          HINTS "${_madvoro_mpi_bin_dir}" NO_DEFAULT_PATH)
      if(_madvoro_mpi_launcher AND NOT MPIEXEC_EXECUTABLE)
        set(MPIEXEC_EXECUTABLE "${_madvoro_mpi_launcher}"
            CACHE FILEPATH "MPI launcher matching the selected wrapper" FORCE)
      endif()
    endif()
  endif()
  find_package(MPI 2.0 REQUIRED COMPONENTS CXX)
endif()

if(MADVORO_WITH_HDF5)
  set(HDF5_PREFER_PARALLEL ${MADVORO_WITH_MPI})
  find_package(HDF5 1.8.0 REQUIRED COMPONENTS CXX HL)
endif()

if(MADVORO_WITH_VTK)
  find_package(VTK 9.3.0 REQUIRED
    COMPONENTS
      CommonCore CommonColor FiltersGeneral FiltersSources
      IOXML InteractionStyle
  )
  if(MADVORO_WITH_MPI)
    find_package(VTK REQUIRED COMPONENTS IOParallelXML ParallelMPI)
  endif()
endif()

if(MADVORO_WITH_VCL)
  find_package(VCL REQUIRED)
endif()

# ---------- Library sources ----------
set(MADVORO_SOURCES "")

set(MADVORO_IO_SOURCES "")
if(MADVORO_WITH_HDF5)
  list(APPEND MADVORO_IO_SOURCES
    io/hdf5/hdf5_utils.cpp
  )
endif()

list(APPEND MADVORO_SOURCES
  ${MADVORO_IO_SOURCES}
  exception/MadVoroException.cpp
  exception/InvalidArgumentException.cpp
  exception/SizeException.cpp
)

if(MADVORO_WITH_MPI AND EXISTS "${_deps}/mpi_utils/AmountManager.cpp")
  list(APPEND MADVORO_SOURCES
    "${_deps}/mpi_utils/AmountManager.cpp"
  )
endif()

add_library(madvoro ${MADVORO_SOURCES})
add_library(MadVoro::madvoro ALIAS madvoro)

target_include_directories(madvoro PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# range_finders sub-submodule
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/range/finders")
  target_include_directories(madvoro PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/range/finders>
  )
endif()
target_link_libraries(madvoro PUBLIC Boost::boost OpenMP::OpenMP_CXX)

# ---------- VOLT: the loops of the build and its geometry, serially, on the host's threads or on a GPU ----------
# Inside RICH, RICH adds VOLT first; standalone, install_deps.sh clones it into deps/VOLT (VOLT_WITH_KOKKOS selects
# the GPU backend). Where each loop runs is configured at run time (features madvoro.build and madvoro.geometry).
if(NOT TARGET VOLT::volt)
  if(EXISTS "${_deps}/VOLT/CMakeLists.txt")
    add_subdirectory("${_deps}/VOLT" "${CMAKE_BINARY_DIR}/deps/VOLT")
  else()
    find_package(VOLT CONFIG REQUIRED)
  endif()
endif()
target_link_libraries(madvoro PUBLIC VOLT::volt_host)

if(MADVORO_USE_EXACT_INTEGER_FALLBACK)
  target_compile_definitions(madvoro PUBLIC MADVORO_USE_EXACT_INTEGER_FALLBACK)
endif()

if(MADVORO_WITH_MPI)
  target_compile_definitions(madvoro PUBLIC MADVORO_WITH_MPI SPATIAL_DS_WITH_MPI RICH_MPI)
  target_compile_options(madvoro PUBLIC "-D__WITH_MPI")
  target_link_libraries(madvoro PUBLIC MPI::MPI_CXX)
endif()

if(MADVORO_WITH_HDF5)
  target_compile_definitions(madvoro PUBLIC MADVORO_WITH_HDF5)
  target_include_directories(madvoro PUBLIC ${HDF5_INCLUDE_DIRS})
  target_link_libraries(madvoro PUBLIC ${HDF5_LIBRARIES})
endif()

if(MADVORO_WITH_VTK)
  target_compile_definitions(madvoro PUBLIC MADVORO_WITH_VTK)
  target_link_libraries(madvoro PUBLIC ${VTK_LIBRARIES})
endif()

if(MADVORO_WITH_VCL)
  target_compile_definitions(madvoro PUBLIC USE_VCL_VECTORIZATION)
  target_include_directories(madvoro PUBLIC ${VCL_INCLUDE_DIR})
endif()

# The geometry stages (the Delaunay builder's, the clipping builder's and the face stage both share) are MadVoro's only
# VOLT loops: the only files that link VOLT::volt, so with a CUDA or HIP Kokkos the only ones Kokkos' compiler sees.
# They share madvoro's definitions and dependencies.
add_library(madvoro_geometry OBJECT geometry/Geometry.cpp geometry/FaceStage.cpp geometry/ClipExecutor.cpp)
set_target_properties(madvoro_geometry PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(madvoro_geometry PRIVATE $<TARGET_PROPERTY:madvoro,INTERFACE_INCLUDE_DIRECTORIES>)
target_compile_definitions(madvoro_geometry PRIVATE $<TARGET_PROPERTY:madvoro,INTERFACE_COMPILE_DEFINITIONS>)
target_compile_options(madvoro_geometry PRIVATE $<TARGET_PROPERTY:madvoro,INTERFACE_COMPILE_OPTIONS>)
target_link_libraries(madvoro_geometry PRIVATE VOLT::volt Boost::boost)
if(MADVORO_WITH_MPI)
  target_link_libraries(madvoro_geometry PRIVATE MPI::MPI_CXX)
endif()
# Bit-identical geometry on every backend: no fused multiply-adds in the device's kernels (VOLT leaves them on unless
# VOLT_STRICT_FP, which is for all of a build's loops; the host code is built with -ffp-contract=off for the same reason)
if(VOLT_HAS_KOKKOS)
  find_package(Kokkos CONFIG REQUIRED) # VOLT found it in its own directory: here for Kokkos_DEVICES
  if("CUDA" IN_LIST Kokkos_DEVICES)
    target_compile_options(madvoro_geometry PRIVATE --fmad=false -ffp-contract=off)
  else()
    target_compile_options(madvoro_geometry PRIVATE -ffp-contract=off)
  endif()
endif()
target_sources(madvoro PRIVATE $<TARGET_OBJECTS:madvoro_geometry>)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  if(MADVORO_BUILD_EXAMPLES OR MADVORO_BUILD_REGRESSION_TESTS)
    include(CTest)
  endif()
endif()

if(MADVORO_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(MADVORO_BUILD_REGRESSION_TESTS)
  add_subdirectory(regression_tests)
endif()

# ---------- Install & export (skip when embedded) ----------
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  include(GNUInstallDirs)
  include(CMakePackageConfigHelpers)

  set(_madvoro_install_targets madvoro)
  install(TARGETS ${_madvoro_install_targets}
    EXPORT MadVoroTargets
    LIBRARY  DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE  DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME  DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  )

  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/madvoro
    FILES_MATCHING PATTERN "*.hpp" PATTERN "*.h"
    PATTERN ".git" EXCLUDE
    PATTERN "examples" EXCLUDE
    PATTERN "cmake" EXCLUDE
  )

  install(EXPORT MadVoroTargets
    FILE MadVoroTargets.cmake
    NAMESPACE MadVoro::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/MadVoro
  )

  configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/MadVoroConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/MadVoroConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/MadVoro
  )

  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/MadVoroConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
  )

  install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/MadVoroConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/MadVoroConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/MadVoro
  )
endif()
