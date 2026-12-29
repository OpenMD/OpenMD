# Top level cmake script for OpenMD.
cmake_minimum_required(VERSION 3.20)

project(
  OpenMD
  VERSION 3.2.0
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
#set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
#set(CMAKE_MACOSX_RPATH TRUE)

if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -ffp-model=precise")
  set(CMAKE_CXX_FLAGS_DEBUG "-g -ffp-model=strict")
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules")

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

if(WIN32)
  add_definitions(/D_CRT_SECURE_NO_WARNINGS)
endif(WIN32)

include(FetchContent)

set(USE_SYSTEM_ANTLR4 OFF)
find_package(antlr4-runtime QUIET)

if(antlr4-runtime_FOUND)
    message(STATUS "Found system antlr4 runtime.  Checking
    locations.")
    find_library(ANTLR4_LIB
      NAMES antlr4-runtime
    )
    if(ANTLR4_INCLUDE_DIR AND ANTLR4_LIB)
        message(STATUS "Found antlr4: ${ANTLR4_LIB}")
	set(USE_SYSTEM_ANTLR4 ON)
	message(STATUS "Using system antlr4 runtime")
    endif()
endif()
if (NOT USE_SYSTEM_ANTLR4)
message(STATUS "antlr4-runtime not found, fetching...")
    # --- Fetch Antlr4 C++ Runtime ---
    set(ANTLR_BUILD_CPP_TESTS OFF CACHE BOOL "" FORCE)
    set(ANTLR4_INSTALL OFF CACHE BOOL "" FORCE)
    set(WITH_DEMO OFF CACHE BOOL "" FORCE)
    set(BUILD_TESTING OFF CACHE BOOL "" FORCE) 

   FetchContent_Declare(
	antlr4_cpp_runtime
	GIT_REPOSITORY https://github.com/antlr/antlr4
	GIT_TAG 4.13.2
    	SOURCE_SUBDIR runtime/Cpp
     )

     FetchContent_MakeAvailable(antlr4_cpp_runtime)
     set(ANTLR4_INCLUDE_DIR
         ${antlr4_cpp_runtime_SOURCE_DIR}/runtime/Cpp/runtime/src
	)
     set(ANTLR4_LIB
	 ${antlr4_cpp_runtime_BINARY_DIR}/runtime/libantlr4-runtime.a
	)
     endif()
include_directories(${ANTLR4_INCLUDE_DIR})
link_libraries(${ANTLR4_LIB})

find_package(RapidJSON)

if(RAPIDJSON_FOUND)
  include_directories(${RAPIDJSON_INCLUDE_DIRS})
  message(STATUS "Adding include for json to ${RAPIDJSON_INCLUDE_DIRS}")
  set(RAPID_JSON 1)
else()
  find_package(nlohmann_json)

  if(nlohmann_json_FOUND)
    set(NLOHMANN_JSON 1)
  else()
    set(RAPIDJSON_BUILD_DOC
        OFF
        CACHE BOOL "")
    set(RAPIDJSON_BUILD_EXAMPLES
        OFF
        CACHE BOOL "")
    set(RAPIDJSON_BUILD_TESTS
        OFF
        CACHE BOOL "")
    set(RAPIDJSON_BUILD_THIRDPARTY_GTEST
        OFF
        CACHE BOOL "")
    message(STATUS "Fetching RapidJSON")
    FetchContent_Declare(
      rapidjson
      GIT_REPOSITORY https://github.com/Tencent/rapidjson.git
      GIT_TAG master)
    FetchContent_MakeAvailable(rapidjson)
    include_directories(${rapidjson_SOURCE_DIR}/include)
    message(STATUS "Adding include for json to ${rapidjson_SOURCE_DIR}/include")
    set(RAPID_JSON 1)
  endif()
endif()

find_package(stl_reader REQUIRED)
if(NOT stl_reader_FOUND)
  FetchContent_Declare(
    stl_reader
    GIT_REPOSITORY https://github.com/sreiter/stl_reader.git
    GIT_TAG 6c7615759269a2e6958d04d4d6a4982b6b0da902)
  FetchContent_MakeAvailable(stl_reader)
  set(stl_reader_INCLUDE_DIR ${stl_reader_SOURCE_DIR})
endif()

message(STATUS "Adding include for stl_reader to ${stl_reader_INCLUDE_DIR}")
include_directories(${stl_reader_INCLUDE_DIR})

#find_package(nep_cpu REQUIRED)
#if(NOT nep_cpu_FOUND)
#  FetchContent_Declare(
#    nep_cpu
#    GIT_REPOSITORY https://github.com/brucefan1983/NEP_CPU.git
#    GIT_TAG 42634af93770d7c4efed1242f9caeb190fa89b02)
#  FetchContent_MakeAvailable(nep_cpu)
#  set(nep_cpu_INCLUDE_DIR ${nep_cpu_SOURCE_DIR}/src)
#endif()

#message(STATUS "Adding include for nep_cpu to ${nep_cpu_INCLUDE_DIR}")
#include_directories(${nep_cpu_INCLUDE_DIR})


if(NOT NO_PARALLEL)
  if(WIN32)
    # This is for finding MS-MPI.
    set(MSMPI_BIN $ENV{MSMPI_BIN})
    set(MSMPI_INC $ENV{MSMPI_INC})
    set(MSMPI_LIB32 $ENV{MSMPI_LIB32})
    set(MSMPI_LIB64 $ENV{MSMPI_LIB64})
    
    message(STATUS "MSMPI_BIN=${MSMPI_BIN}")
    message(STATUS "MSMPI_INC=${MSMPI_INC}")
    message(STATUS "MSMPI_LIB32=${MSMPI_LIB32}")
    message(STATUS "MSMPI_LIB64=${MSMPI_LIB64}")
    
    if("${MSMPI_BIN}" STREQUAL ""
       OR "${MSMPI_INC}" STREQUAL ""
       OR "${MSMPI_LIB32}" STREQUAL ""
       OR "${MSMPI_LIB64}" STREQUAL "")
      message(
        STATUS
          "Can not find MSMPI install. Please install MSMPI or check the ENV variable:
            MSMPI_INC, MSMPI_LIB32, MSMPI_LIB64, MSMPI_BIN")
    else ()
      set(MPIEXEC "${MSMPI_BIN}/mpiexec.exe")
      # For building MPI programs the selected Visual Studio compiler is used,
      # namely cl.exe. So there is no need to set a specific MPI compiler.
      # set(MPI_CXX_COMPILER "${CMAKE_CXX_COMPILER}")
      set(MPI_CXX_INCLUDE_PATH "${MSMPI_INC}")
      # Make sure the correct libraries (64-bit or 32-bit) are selected. Decide
      # between 32-bit and 64-bit libraries for Microsoft's MPI
      if("${CMAKE_SIZEOF_VOID_P}" EQUAL 8)
        set(MS_MPI_ARCH_LIB ${MSMPI_LIB64})
      else()
        set(MS_MPI_ARCH_LIB ${MSMPI_LIB32})
      endif()

      set(MPI_CXX_LIBRARIES "${MS_MPI_ARCH_LIB}/msmpi.lib")
      set(MPI_C_INCLUDE_PATH "${MPI_CXX_INCLUDE_PATH}")
      set(MPI_C_LIBRARIES "{${MPI_CXX_LIBRARIES}")
      set(MPIEXEC_NUMPROC_FLAG
          "-np"
          CACHE STRING
                "Flag used by MPI to specify the number of processes for MPIEXEC;
          the next option will be the number of processes.")
      set(MPI_CXX_FOUND ON)
      set(MPI_FOUND ON)
    endif()
  else()
    find_package(MPI)
  endif()
  
  if(NOT MPI_CXX_FOUND)
    message(STATUS "========== OpenMD Parallel Information ==========")
    message(STATUS)
    message(
      STATUS "No MPI compiler found. Perhaps you want to set one explicitly?")
    message(
      STATUS "To override the default compiler, set the environment variable")
    message(STATUS "     export CXX=/full/path/to/mpic++")
    message(STATUS "in bash or ksh or sh.  In csh or tcsh, use:")
    message(STATUS "     setenv CXX /full/path/to/mpic++")
    message(STATUS "before running the cmake command.")
    message(STATUS)
    message(STATUS "=================================================")
  endif()
  if(MPI_CXX_FOUND)
    include_directories(${MPI_CXX_INCLUDE_PATH})
    set(CMAKE_EXE_LINKER_FLAGS
        "${CMAKE_EXE_LINKER_FLAGS} ${MPI_EXE_LINKER_FLAGS}")
    if(DEFINED $ENV{CXX})
      message(
        STATUS
          "Found MPI compiler, but using the CXX compiler set in the CXX environment variable, $ENV{CXX}"
      )
    else()
      set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${MPI_CXX_FLAGS}")
    endif()
  endif()
endif()

include(CheckCXXCompilerFlag)
include(CheckIncludeFileCXX)
include(CheckCXXSymbolExists)

# OpenMD version number.
set(VERSION_MAJOR "3")
set(VERSION_MINOR "2")
set(VERSION_TINY "0")
option(SINGLE_PRECISION "Build Single precision (float) version" OFF)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  if(CMAKE_HOST_UNIX)
    set(CMAKE_INSTALL_PREFIX
        "${CMAKE_INSTALL_PREFIX}/openmd"
        CACHE PATH "Install path prefix, prepended onto install directories."
              FORCE)
  else(CMAKE_HOST_UNIX)
    GetDefaultWindowsPrefixBase(CMAKE_GENERIC_PROGRAM_FILES)
    set(CMAKE_INSTALL_PREFIX
        "${CMAKE_GENERIC_PROGRAM_FILES}/OpenMD"
        CACHE PATH "Install path prefix, prepended onto install directories."
              FORCE)
    set(CMAKE_GENERIC_PROGRAM_FILES)
  endif(CMAKE_HOST_UNIX)
endif(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)

add_definitions(-DFRC_PATH=${CMAKE_INSTALL_PREFIX}/forceFields)

# ---------- Setup output Directories -------------------------
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY
    ${PROJECT_BINARY_DIR}/lib
    CACHE PATH "Single directory for all shared libraries")
# --------- Setup the Executable output Directory -------------
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY
    ${PROJECT_BINARY_DIR}/bin
    CACHE PATH "Single directory for all Executables.")
# --------- Setup the static library directory -------------
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY
    ${PROJECT_BINARY_DIR}/lib
    CACHE PATH "Single directory for all static libraries.")

find_package(Git)
if(GIT_FOUND)
  include(GetGitRevisionDescription)
  get_git_head_revision(GIT_REFSPEC GIT_SHA1)
  if(${GIT_SHA1} MATCHES "GITDIR-NOTFOUND")
    set(GIT_SHA1 Release)
  endif()
  message(STATUS "Current revision is ${GIT_SHA1}")
  macro(make_release_tarball targetname releasename)
    add_custom_target(
      ${targetname}
      COMMAND ${GIT_EXECUTABLE} archive --prefix="${releasename}/" --format=tar
              HEAD --output "${releasename}.tar")
  endmacro()
  make_release_tarball("openmd_release"
                       "openmd-${VERSION_MAJOR}.${VERSION_MINOR}")
else()
  set(GIT_SHA1 Release)
endif()

add_definitions(
  -DCMDLINE_PARSER_VERSION="\(OpenMD\ ${VERSION_MAJOR}.${VERSION_MINOR}\ Revision\ ${GIT_SHA1}\)"
)

macro(LONG_TODAY RESULT)
  set(MONTHS ";Jan;Feb;Mar;Apr;May;Jun;Jul;Aug;Sep;Oct;Nov;Dec")
  set(DAYS_OF_WEEK "Sun;Mon;Tue;Wed;Thu;Fri;Sat")

  string(TIMESTAMP DOW "%w")
  list(GET DAYS_OF_WEEK "${DOW}" DOW)
  string(TIMESTAMP M "%m")
  list(GET MONTHS "${M}" MON)
  string(TIMESTAMP D "%d")
  string(TIMESTAMP TIME "%H:%M:%S")
  string(TIMESTAMP Y "%Y")
  set(${RESULT} "${DOW} ${MON} ${D} ${TIME} ${Y}")
endmacro()

long_today(BUILD_DATE)

check_include_file_cxx(conio.h HAVE_CONIO_H)
check_cxx_symbol_exists(strncasecmp "string.h" HAVE_STRNCASECMP)

# Give the user the option to format their code according to the OpenMD Style
option(FORMAT_OPENMD
       "Builds specified libraries while also formatting the code." OFF)

if(FORMAT_OPENMD AND NOT WIN32)
  find_program(formatter clang-format HINTS /opt/local/libexec/llvm-16/bin/)

  if(NOT formatter_NOTFOUND)
    message(STATUS "Formatting OpenMD")

    ## Run clang-format on all code except the files passed as arguments with the '-i' flag ##
    execute_process(
      COMMAND bash ../cmake/scripts/format-codebase.sh
                -f ${formatter}
                -i applications/thermalizer/thermalizerCmd.hpp
                -i applications/thermalizer/thermalizerCmd.cpp
                -i applications/simpleBuilder/simpleBuilderCmd.hpp
                -i applications/simpleBuilder/simpleBuilderCmd.cpp
                -i applications/dump2Xyz/Dump2XYZCmd.hpp
                -i applications/dump2Xyz/Dump2XYZCmd.cpp
                -i applications/sequentialProps/SequentialPropsCmd.cpp
                -i applications/sequentialProps/SequentialPropsCmd.hpp
                -i applications/randomBuilder/randomBuilderCmd.hpp
                -i applications/randomBuilder/randomBuilderCmd.cpp
                -i applications/hydrodynamics/HydroCmd.hpp
                -i applications/hydrodynamics/HydroCmd.cpp
                -i applications/staticProps/StaticPropsCmd.hpp
                -i applications/staticProps/StaticPropsCmd.cpp
                -i applications/omd2omd/omd2omdCmd.cpp
                -i applications/omd2omd/omd2omdCmd.hpp
                -i applications/openmd/openmd.cpp
                -i applications/nanoparticleBuilder/nanorodBuilderCmd.hpp
                -i applications/nanoparticleBuilder/nanorod_pentBuilderCmd.cpp
                -i applications/nanoparticleBuilder/icosahedralBuilderCmd.hpp
                -i applications/nanoparticleBuilder/nanoparticleBuilderCmd.hpp
                -i applications/nanoparticleBuilder/nanorodBuilderCmd.cpp
                -i applications/nanoparticleBuilder/nanorod_pentBuilderCmd.hpp
                -i applications/nanoparticleBuilder/nanoparticleBuilderCmd.cpp
                -i applications/nanoparticleBuilder/icosahedralBuilderCmd.cpp
                -i applications/recenter/recenterCmd.cpp
                -i applications/recenter/recenterCmd.hpp
                -i applications/dynamicProps/DynamicPropsCmd.hpp
                -i applications/dynamicProps/DynamicPropsCmd.cpp
                -i applications/eos/equationofstateCmd.cpp
                -i applications/eos/equationofstateCmd.hpp
                -i applications/elasticConstants/elasticConstantsCmd.hpp
                -i applications/elasticConstants/elasticConstantsCmd.cpp 
                -i omdParser/*
                -i utils/MemoryUtils.hpp
      WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/src
      OUTPUT_QUIET)
  endif()
endif()

# Optional libraries: If we can find these, we will build with them Look for
# OpenBabel libraries
find_package(OpenBabel3)
if(OPENBABEL3_FOUND)
  set(USE_OPENBABEL true)
  set(OPENBABEL_INCLUDE_DIR ${OPENBABEL3_INCLUDE_DIR})
  set(OPENBABEL_LIBRARIES ${OPENBABEL3_LIBRARIES})
  include_directories(${OPENBABEL_INCLUDE_DIR})
else(OPENBABEL3_FOUND)
  find_package(OpenBabel2)
  if(OPENBABEL2_FOUND)
    set(USE_OPENBABEL true)
    set(OPENBABEL_INCLUDE_DIR ${OPENBABEL2_INCLUDE_DIR})
    set(OPENBABEL_LIBRARIES ${OPENBABEL2_LIBRARIES})
    include_directories(${OPENBABEL_INCLUDE_DIR})
  else(OPENBABEL2_FOUND)
    set(USE_OPENBABEL false)
    message(STATUS "No OpenBabel found - will not build atom2omd")
  endif(OPENBABEL2_FOUND)
endif(OPENBABEL3_FOUND)

# Look for QHULL Libraries
find_package(Qhull)
if(QHULL_FOUND)
  set(HAVE_QHULL 1)
  include_directories(${QHULL_INCLUDE_DIR})
  link_libraries(${QHULL_LIBRARIES})
else(QHULL_FOUND)
  message(STATUS "No Qhull found - will be missing some features")
endif(QHULL_FOUND)

# zlib stuff
find_package(ZLIB)
if(ZLIB_FOUND)
  set(HAVE_LIBZ 1)
  add_definitions(-DHAVE_LIBZ)
  include_directories(${ZLIB_INCLUDE_DIR})
  link_libraries(${ZLIB_LIBRARIES})
else(ZLIB_FOUND)
  message(STATUS "No zlib found - will be missing compressed dump files")
endif(ZLIB_FOUND)

# FFTW3
if(SINGLE_PRECISION)
  find_package(FFTW3 COMPONENTS single)
else()
  find_package(FFTW3 COMPONENTS double)
endif(SINGLE_PRECISION)
if(FFTW3_FOUND)
  include_directories(${CMAKE_SOURCE_DIR} ${CMAKE_BINARY_DIR}
                      ${FFTW3_INCLUDE_DIR})
  set(HAVE_LIBFFTW 1)
  set(HAVE_FFTW3_H 1)
  include_directories(${FFTW3_INCLUDE_DIR})
  link_libraries(${FFTW3_LIBRARIES})
else(FFTW3_FOUND)
  message(STATUS "No fftw3 found - will be missing some analysis modules")
endif(FFTW3_FOUND)

# LAPACK + CBLAS
# On macOS  : Accelerate supplies both; prefer it via BLA_VENDOR.
# On Linux  : MKL (Intel) or OpenBLAS.  cmake's FindLAPACK/FindBLAS handle both.
# The BLA_VENDOR hint is advisory — if unset cmake picks whatever it finds.
# Developers can override with:  cmake -DBLA_VENDOR=Intel10_64lp  (MKL)
#                                 cmake -DBLA_VENDOR=OpenBLAS
#                                 cmake -DBLA_VENDOR=Apple         (Accelerate)
if(APPLE AND NOT BLA_VENDOR)
  set(BLA_VENDOR Apple)
endif()

find_package(LAPACK)
find_package(BLAS)

if(LAPACK_FOUND AND BLAS_FOUND)
  set(HAVE_LAPACK 1)
  message(STATUS "Found LAPACK: ${LAPACK_LIBRARIES}")
  message(STATUS "Found BLAS:   ${BLAS_LIBRARIES}")

  # Check for the CBLAS C header (needed for cblas_dgemm).
  # Accelerate and MKL bundle it; OpenBLAS installs it separately.
  find_path(CBLAS_INCLUDE_DIR cblas.h
    HINTS
      /usr/include/openblas          # Ubuntu: libopenblas-dev
      /opt/homebrew/opt/openblas/include  # Homebrew OpenBLAS
      /usr/local/opt/openblas/include
      ${MKL_ROOT}/include            # Intel MKL (if MKL_ROOT is set)
      /opt/intel/oneapi/mkl/latest/include
  )

  if(CBLAS_INCLUDE_DIR)
    set(HAVE_CBLAS 1)
    include_directories(${CBLAS_INCLUDE_DIR})
    message(STATUS "Found CBLAS header: ${CBLAS_INCLUDE_DIR}/cblas.h")
  else()
    # Accelerate provides cblas.h via the framework umbrella header;
    # no explicit include path needed on macOS.
    if(APPLE AND BLA_VENDOR STREQUAL "Apple")
      set(HAVE_CBLAS 1)
      message(STATUS "CBLAS provided by Accelerate framework (no extra include needed)")
    else()
      message(STATUS "cblas.h not found — dgemm optimisation disabled (LAPACK diagonalisation still active)")
    endif()
  endif()

  # Propagate defines the same way FFTW3 and zlib are handled
  add_definitions(-DHAVE_LAPACK)
  if(HAVE_CBLAS)
    add_definitions(-DHAVE_CBLAS)
  endif()

  # Link DynamicProps and StaticProps against LAPACK+BLAS.  Other targets don't need it.
  # We defer the actual target_link_libraries call until after DynamicProps
  # is defined (see below).
  set(LAPACK_BLAS_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
else()
  message(STATUS "LAPACK/BLAS not found — will use the JAMA eigensolver fallback")
endif()

if(APPLE)
  execute_process(COMMAND brew --prefix libomp
    OUTPUT_VARIABLE LIBOMP_PREFIX
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(LIBOMP_PREFIX)
    set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
  endif()
endif()

find_package(OpenMP)

# add a target to generate API documentation with Doxygen
find_package(Doxygen)
if(DOXYGEN_FOUND)
  configure_file("${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in"
                 "${CMAKE_CURRENT_BINARY_DIR}/docs/Doxyfile" @ONLY)
  add_custom_target(
    docs
    ${DOXYGEN_EXECUTABLE} "${CMAKE_CURRENT_BINARY_DIR}/docs/Doxyfile"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/docs"
    COMMENT "Generating API documentation with Doxygen"
    VERBATIM)
endif(DOXYGEN_FOUND)

set(Python3_FIND_STRATEGY LOCATION)
find_package(Python3 COMPONENTS Interpreter NumPy)
if(Python3_Interpreter_FOUND)
  set(PYTHON ${Python3_EXECUTABLE})
else(Python3_Interpreter_FOUND)
  message(STATUS "Failed to find python3 - some scripts will not be made")
endif(Python3_Interpreter_FOUND)

if(NOT Python3_NumPy_FOUND)
  message(STATUS "Failed to find NumPy - some scripts will not be made")
endif(NOT Python3_NumPy_FOUND)

find_package(SciPy)
if(NOT SCIPY_FOUND)
  message(STATUS "Failed to find SciPy - some scripts will not be made")
endif(NOT SCIPY_FOUND)

configure_file("${PROJECT_SOURCE_DIR}/src/config.h.cmake"
               "${PROJECT_BINARY_DIR}/config.h")
configure_file("${PROJECT_SOURCE_DIR}/src/utils/Revision.cpp.in"
               "${PROJECT_BINARY_DIR}/Revision.cpp")

include_directories("${PROJECT_BINARY_DIR}" "${PROJECT_SOURCE_DIR}/src")

configure_file("${PROJECT_SOURCE_DIR}/cmake/openmd.spec.in"
               "${PROJECT_SOURCE_DIR}/openmd.spec" @ONLY)

# Add executables for build
set(PROGRAMS
    openmd
    openmd_MPI
    Dump2XYZ
    StaticProps
    DynamicProps
    SequentialProps
    simpleBuilder
    randomBuilder
    nanoparticleBuilder
    nanorodBuilder
    nanorod_pentBuilder
    omd2omd
    equationofstate
    thermalizer
    recenter
    elasticConstants
    Hydro)

set(SOURCE
    "${PROJECT_BINARY_DIR}/Revision.cpp"
    src/brains/BlockSnapshotManager.cpp
    src/brains/DataStorage.cpp
    src/brains/ForceField.cpp
    src/brains/MoleculeCreator.cpp
    src/brains/PairList.cpp
    src/brains/Register.cpp
    src/brains/SimSnapshotManager.cpp
    src/brains/Snapshot.cpp
    src/brains/Stats.cpp
    src/hydrodynamics/AnalyticalModel.cpp
    src/hydrodynamics/ApproximateModel.cpp
    src/hydrodynamics/AtomicBeadModel.cpp
    src/hydrodynamics/BeadModel.cpp
    src/hydrodynamics/BoundaryElementModel.cpp
    src/hydrodynamics/CompositeShape.cpp
    src/hydrodynamics/Ellipsoid.cpp
    src/hydrodynamics/HydroIO.cpp
    src/hydrodynamics/HydroProp.cpp
    src/hydrodynamics/HydrodynamicsModel.cpp
    src/hydrodynamics/HydrodynamicsModelFactory.cpp
    src/hydrodynamics/RoughShell.cpp
    src/hydrodynamics/RPYMobility.cpp
    src/hydrodynamics/ShapeBuilder.cpp
    src/hydrodynamics/Sphere.cpp
    src/integrators/DLM.cpp
    src/flucq/FluctuatingChargeDamped.cpp
    src/flucq/FluctuatingChargeLangevin.cpp
    src/flucq/FluctuatingChargeParameters.cpp
    src/flucq/FluctuatingChargeNVE.cpp
    src/flucq/FluctuatingChargeNVT.cpp
    src/integrators/Integrator.cpp
    src/integrators/IntegratorFactory.cpp
    src/integrators/LangevinDynamics.cpp
    src/integrators/LDForceModifier.cpp
    src/integrators/NgammaT.cpp
    src/integrators/NPA.cpp
    src/integrators/NPAT.cpp
    src/integrators/NPrT.cpp
    src/integrators/NPT.cpp
    src/integrators/NPTf.cpp
    src/integrators/NPTi.cpp
    src/integrators/NPTsz.cpp
    src/integrators/NPTxyz.cpp
    src/integrators/NVE.cpp
    src/integrators/NVT.cpp
    src/integrators/LHDForceModifier.cpp
    src/integrators/VelocityVerletIntegrator.cpp
    src/io/AtomTypesSectionParser.cpp
    src/io/BaseAtomTypesSectionParser.cpp
    src/io/BendTypesSectionParser.cpp
    src/io/BondTypesSectionParser.cpp
    src/io/ChargeAtomTypesSectionParser.cpp
    src/io/DirectionalAtomTypesSectionParser.cpp
    src/io/EAMAtomTypesSectionParser.cpp
    src/io/FluctuatingChargeAtomTypesSectionParser.cpp
    src/io/ForceFieldOptions.cpp
    src/io/GayBerneAtomTypesSectionParser.cpp
    src/io/Globals.cpp
    src/io/InversionTypesSectionParser.cpp
    src/io/LennardJonesAtomTypesSectionParser.cpp
    src/io/MultipoleAtomTypesSectionParser.cpp
    src/io/NonBondedInteractionsSectionParser.cpp
    src/io/OptionSectionParser.cpp
    src/io/ParamConstraint.cpp
    src/io/PolarizableAtomTypesSectionParser.cpp
    src/io/SCAtomTypesSectionParser.cpp
    src/io/SectionParser.cpp
    src/io/SectionParserManager.cpp
    src/io/ShapeAtomTypesSectionParser.cpp
    src/io/StickyAtomTypesSectionParser.cpp
    src/io/StickyPowerAtomTypesSectionParser.cpp
    src/io/TorsionTypesSectionParser.cpp
    src/io/UFFAtomTypesSectionParser.cpp
    src/io/XYZFormat.cpp
    src/io/ZConsReader.cpp
    src/lattice/CubicLattice.cpp
    src/lattice/FCCLattice.cpp
    src/lattice/SCLattice.cpp
    src/lattice/BCCLattice.cpp
    src/lattice/Lattice.cpp
    src/lattice/LatticeFactory.cpp
    src/lattice/shapedLattice.cpp
    src/math/ChebyshevT.cpp
    src/math/ChebyshevU.cpp
    src/math/CubicSpline.cpp
    src/math/LegendrePolynomial.cpp
    src/math/RealSphericalHarmonic.cpp
    src/math/RMSD.cpp
    src/math/SphericalHarmonic.cpp
    src/math/Triangle.cpp
    src/math/Wigner3jm.cpp
    src/omdParser/FilenameObserver.cpp
    src/omdParser/OMDBaseListener.cpp
    src/omdParser/OMDBaseVisitor.cpp
    src/omdParser/OMDListener.cpp
    src/omdParser/OMDVisitor.cpp
    src/omdParser/OMDLexer.cpp
    src/omdParser/OMDParser.cpp
    src/optimization/OptimizationFactory.cpp
    src/optimization/Armijo.cpp
    src/optimization/BFGS.cpp
    src/optimization/BoxObjectiveFunction.cpp
    src/optimization/ConjugateGradient.cpp
    src/optimization/Constraint.cpp
    src/optimization/EndCriteria.cpp
    src/optimization/LineSearch.cpp
    src/optimization/LineSearchBasedMethod.cpp
    src/optimization/SteepestDescent.cpp
    src/optimization/MinimizerParameters.cpp
    src/optimization/Problem.cpp
    src/nonbonded/Buckingham.cpp
    src/nonbonded/EAM.cpp
    src/nonbonded/GB.cpp
    src/nonbonded/InteractionManager.cpp
    src/nonbonded/InversePowerSeries.cpp
    src/nonbonded/LJ.cpp
    src/nonbonded/MAW.cpp
    src/nonbonded/Morse.cpp
    src/nonbonded/RepulsivePower.cpp
    src/nonbonded/Mie.cpp
    src/nonbonded/SC.cpp
    src/nonbonded/Sticky.cpp
    src/nonbonded/SwitchingFunction.cpp
    src/perturbations/LightParameters.cpp
    src/perturbations/VelocityFieldParameters.cpp
    src/primitives/Atom.cpp
    src/primitives/Bend.cpp
    src/primitives/DirectionalAtom.cpp
    src/primitives/GhostBend.cpp
    src/primitives/GhostTorsion.cpp
    src/primitives/Inversion.cpp
    src/primitives/Molecule.cpp
    src/primitives/RigidBody.cpp
    src/primitives/SDKBend.cpp
    src/primitives/StuntDouble.cpp
    src/primitives/ShortRangeInteraction.cpp
    src/primitives/Torsion.cpp
    src/primitives/UreyBradleyBend.cpp
    src/restraints/MolecularRestraint.cpp
    src/restraints/ObjectRestraint.cpp
    src/restraints/Restraint.cpp
    src/selection/HullFinder.cpp
    src/selection/NameFinder.cpp
    src/selection/SelectionCompiler.cpp
    src/selection/SelectionEvaluator.cpp
    src/selection/SelectionToken.cpp
    src/selection/TokenMap.cpp
    src/types/AtomStamp.cpp
    src/types/AtomType.cpp
    src/types/BendStamp.cpp
    src/types/BendTypeParser.cpp
    src/types/BondStamp.cpp
    src/types/BondTypeParser.cpp
    src/types/CharmmTorsionType.cpp
    src/types/Component.cpp
    src/types/ConstraintStamp.cpp
    src/types/CutoffGroupStamp.cpp
    src/types/DirectionalAdapter.cpp
    src/types/EAMAdapter.cpp
    src/types/FixedChargeAdapter.cpp
    src/types/FluctuatingChargeAdapter.cpp
    src/types/FragmentStamp.cpp
    src/types/GayBerneAdapter.cpp
    src/types/ImproperCosineInversionType.cpp
    src/types/InversionStamp.cpp
    src/types/InversionTypeParser.cpp
    src/types/LennardJonesAdapter.cpp
    src/types/MoleculeStamp.cpp
    src/types/MultipoleAdapter.cpp
    src/types/NonBondedInteractionType.cpp
    src/types/NodesStamp.cpp
    src/types/PolarizableAdapter.cpp
    src/types/RestraintStamp.cpp
    src/types/RigidBodyStamp.cpp
    src/types/ShapeAtomType.cpp
    src/types/StickyAdapter.cpp
    src/types/SuttonChenAdapter.cpp
    src/types/TorsionStamp.cpp
    src/types/TorsionTypeParser.cpp
    src/types/UFFAdapter.cpp
    src/types/ZconsStamp.cpp
    src/utils/ElementsTable.cpp
    src/utils/MoLocator.cpp
    src/utils/PropertyMap.cpp
    src/utils/RandNumGen.cpp
    src/utils/StringTokenizer.cpp
    src/utils/StringUtils.cpp
    src/utils/Utility.cpp
    src/utils/wildcards.cpp
    src/visitors/AtomNameVisitor.cpp
    src/visitors/AtomVisitor.cpp
    src/visitors/CompositeVisitor.cpp
    src/visitors/LipidTransVisitor.cpp
    src/visitors/OtherVisitor.cpp
    src/visitors/ReplacementVisitor.cpp
    src/visitors/RigidBodyVisitor.cpp
    src/visitors/ZconsVisitor.cpp
    src/rnemd/RNEMDParameters.cpp
    src/clusters/Icosahedron.cpp
    src/clusters/Cuboctahedron.cpp
    src/clusters/Decahedron.cpp)
    #src/nonbonded/nep.cpp
    #src/NEP_CPU/src/nep.cpp)

set(PARALLEL_SOURCE
    src/brains/ForceManager.cpp
    src/brains/SimCreator.cpp
    src/brains/SimInfo.cpp
    src/brains/Thermo.cpp
    src/brains/Velocitizer.cpp
    src/constraints/ZconstraintForceModifier.cpp
    src/constraints/Rattle.cpp
    src/constraints/Shake.cpp
    src/flucq/FluctuatingChargeConstraints.cpp
    src/flucq/FluctuatingChargeObjectiveFunction.cpp
    src/flucq/FluctuatingChargeForces.cpp
    src/flucq/FluctuatingChargePropagator.cpp
    src/integrators/LangevinPiston.cpp
    src/rnemd/NIVS.cpp
    src/rnemd/RNEMD.cpp
    src/rnemd/SPF.cpp
    src/rnemd/SPFForceManager.cpp
    src/rnemd/Swap.cpp
    src/rnemd/VSS.cpp
    src/io/ConstraintWriter.cpp
    src/io/DumpReader.cpp
    src/io/DumpWriter.cpp
    src/io/RestReader.cpp
    src/io/RestWriter.cpp
    src/io/StatWriter.cpp
    src/io/ZConsWriter.cpp
    src/io/ifstrstream.cpp
    src/nonbonded/Electrostatic.cpp
    src/optimization/PotentialEnergyObjectiveFunction.cpp
    src/parallel/ForceDecomposition.cpp
    src/parallel/ForceMatrixDecomposition.cpp
    src/perturbations/Light.cpp
    src/perturbations/VelocityField.cpp
    src/perturbations/UniformField.cpp
    src/perturbations/MagneticField.cpp
    src/perturbations/UniformGradient.cpp
    src/restraints/RestraintForceModifier.cpp
    src/restraints/ThermoIntegrationForceModifier.cpp
    src/selection/DistanceFinder.cpp
    src/selection/IndexFinder.cpp
    src/selection/SelectionManager.cpp
    src/selection/SelectionSet.cpp
    src/utils/ProgressBar.cpp
    src/utils/RandNumGen.cpp
    src/utils/simError.cpp
    src/utils/OpenMDBitSet.cpp)

if(ZLIB_FOUND)
  set(ZLIB_SOURCE src/io/gzstream.cpp)
endif(ZLIB_FOUND)

if(QHULL_FOUND)
  set(QHULL_PARALLEL_SOURCE src/integrators/LangevinHullForceModifier.cpp
                            src/math/ConvexHull.cpp src/math/AlphaHull.cpp)
endif(QHULL_FOUND)

if(WIN32)
  set(GETOPT_SOURCE src/utils/wingetopt.cpp)
endif(WIN32)

add_library(openmd_core STATIC ${SOURCE} ${ZLIB_SOURCE})
add_library(openmd_single STATIC ${PARALLEL_SOURCE} ${QHULL_PARALLEL_SOURCE})

if(MPI_FOUND)
  add_library(openmd_parallel STATIC ${PARALLEL_SOURCE}
                                     ${QHULL_PARALLEL_SOURCE})
  set_target_properties(openmd_parallel PROPERTIES COMPILE_DEFINITIONS IS_MPI)
endif(MPI_FOUND)

if(LAPACK_FOUND AND BLAS_FOUND)
  # Accelerate deprecated the legacy CBLAS interface in macOS 13.3.
  # -DACCELERATE_NEW_LAPACK opts into the updated headers that replace it.
  if(APPLE AND BLA_VENDOR STREQUAL "Apple")
    target_compile_definitions(openmd_core PRIVATE ACCELERATE_NEW_LAPACK)
  endif()
endif()

add_executable(openmd src/applications/openmd/openmd.cpp)
target_link_libraries(openmd PRIVATE openmd_single openmd_core openmd_single openmd_core)
if(LAPACK_FOUND AND BLAS_FOUND)
  target_link_libraries(openmd PRIVATE ${LAPACK_BLAS_LIBRARIES})
endif()
		      
if(MPI_FOUND)
  add_executable(openmd_MPI src/applications/openmd/openmd.cpp)
  set_target_properties(openmd_MPI PROPERTIES COMPILE_DEFINITIONS IS_MPI)
  target_link_libraries(openmd_MPI PRIVATE openmd_parallel openmd_core openmd_parallel
                        openmd_core ${MPI_CXX_LIBRARIES})
  if(LAPACK_FOUND AND BLAS_FOUND)
    target_link_libraries(openmd_MPI PRIVATE ${LAPACK_BLAS_LIBRARIES})
  endif()
	
  install(
    TARGETS openmd_parallel openmd_MPI
    RUNTIME
      DESTINATION bin
      PERMISSIONS
        OWNER_READ
        OWNER_WRITE
        OWNER_EXECUTE
        GROUP_READ
        GROUP_EXECUTE
        WORLD_READ
        WORLD_EXECUTE
    LIBRARY DESTINATION lib PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ
                                        WORLD_READ
    ARCHIVE DESTINATION lib PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ
                                        WORLD_READ)
endif(MPI_FOUND)

set(DUMP2XYZSOURCE src/applications/dump2Xyz/Dump2XYZ.cpp
                   src/applications/dump2Xyz/Dump2XYZCmd.cpp)

set(OMD2OMDSOURCE src/applications/omd2omd/omd2omd.cpp
                  src/applications/omd2omd/omd2omdCmd.cpp)

set(EOSSOURCE src/applications/eos/equationofstate.cpp
              src/applications/eos/equationofstateCmd.cpp)
set(DYNAMICPROPSSOURCE
    src/applications/dynamicProps/ActionCorrFunc.cpp
    src/applications/dynamicProps/CollectiveDipoleDisplacement.cpp
    src/applications/dynamicProps/CurrentDensityAutoCorrFunc.cpp
    src/applications/dynamicProps/OnsagerCorrFunc.cpp
    src/applications/dynamicProps/DipoleCorrFunc.cpp
    src/applications/dynamicProps/DirectionalRCorrFunc.cpp
    src/applications/dynamicProps/Displacement.cpp
    src/applications/dynamicProps/DynamicProps.cpp
    src/applications/dynamicProps/FreqFlucCorrFunc.cpp
    src/applications/dynamicProps/HBondJump.cpp
    src/applications/dynamicProps/HBondPersistence.cpp
    src/applications/dynamicProps/LegendreCorrFunc.cpp
    src/applications/dynamicProps/LegendreCorrFuncZ.cpp
    src/applications/dynamicProps/cOHz.cpp
    src/applications/dynamicProps/MomAngMomCorrFunc.cpp
    src/applications/dynamicProps/ForTorCorrFunc.cpp
    src/applications/dynamicProps/ChargeKineticCorrFunc.cpp
    src/applications/dynamicProps/ChargeOrientationCorrFunc.cpp
    src/applications/dynamicProps/ForceAutoCorrFunc.cpp
    src/applications/dynamicProps/TorForCorrFunc.cpp
    src/applications/dynamicProps/TorqueAutoCorrFunc.cpp
    src/applications/dynamicProps/RCorrFunc.cpp
    src/applications/dynamicProps/MeanDisplacement.cpp
    src/applications/dynamicProps/RotAngleDisplacement.cpp
    src/applications/dynamicProps/SelectionCorrFunc.cpp
    src/applications/dynamicProps/StressCorrFunc.cpp
    src/applications/dynamicProps/SystemDipoleCorrFunc.cpp
    src/applications/dynamicProps/SFG.cpp
    src/applications/dynamicProps/ThetaCorrFunc.cpp
    src/applications/dynamicProps/TimeCorrFunc.cpp
    src/applications/dynamicProps/VCorrFunc.cpp
    src/applications/dynamicProps/VelocityAutoOutProductCorrFunc.cpp
    src/applications/dynamicProps/AngularVelocityAutoOutProductCorrFunc.cpp
    src/applications/dynamicProps/VelAngularVelOutProdCorrFunc.cpp
    src/applications/dynamicProps/AngularVelVelOutProdCorrFunc.cpp
    src/applications/dynamicProps/WCorrFunc.cpp
    src/applications/dynamicProps/BondCorrFunc.cpp
    src/applications/dynamicProps/DynamicPropsCmd.cpp)

set(HYDROSOURCE src/applications/hydrodynamics/Hydro.cpp
                src/applications/hydrodynamics/HydroCmd.cpp)

set(SEQUENTIALPROPSSOURCE
    src/applications/sequentialProps/CenterOfMass.cpp
    src/applications/sequentialProps/equipartitionTest.cpp
    src/applications/sequentialProps/CountDifference.cpp
    src/applications/sequentialProps/COMVel.cpp
    src/applications/sequentialProps/ContactAngle1.cpp
    src/applications/sequentialProps/ContactAngle2.cpp
    src/applications/sequentialProps/FluxOut.cpp
    src/applications/sequentialProps/GCNSeq.cpp
    src/applications/sequentialProps/SequentialAnalyzer.cpp
    src/applications/sequentialProps/SequentialProps.cpp
    src/applications/sequentialProps/SequentialPropsCmd.cpp
    src/applications/sequentialProps/Qsurf.cpp)

set(STATICPROPSSOURCE
    src/applications/staticProps/AngleR.cpp
    src/applications/staticProps/BondAngleDistribution.cpp
    src/applications/staticProps/BondOrderParameter.cpp
    src/applications/staticProps/BOPofR.cpp
    src/applications/staticProps/DensityPlot.cpp
    src/applications/staticProps/GofAngle2.cpp
    src/applications/staticProps/GofR.cpp
    src/applications/staticProps/GofRAngle.cpp
    src/applications/staticProps/GofRAngle2.cpp
    src/applications/staticProps/GofRZ.cpp
    src/applications/staticProps/GofXyz.cpp
    src/applications/staticProps/GofZ.cpp
    src/applications/staticProps/MultiComponentRDF.cpp
    src/applications/staticProps/KirkwoodBuff.cpp
    src/applications/staticProps/CoordinationNumber.cpp
    src/applications/staticProps/Hxy.cpp
    src/applications/staticProps/HBondGeometric.cpp
    src/applications/staticProps/HBondZ.cpp
    src/applications/staticProps/HBondZvol.cpp
    src/applications/staticProps/HBondR.cpp
    src/applications/staticProps/HBondRvol.cpp
    src/applications/staticProps/Kirkwood.cpp
    src/applications/staticProps/Field.cpp
    src/applications/staticProps/MassDensityR.cpp
    src/applications/staticProps/MassDensityZ.cpp
    src/applications/staticProps/MultipoleSum.cpp
    src/applications/staticProps/NanoLength.cpp
    src/applications/staticProps/NanoVolume.cpp
    src/applications/staticProps/NitrileFrequencyMap.cpp
    src/applications/staticProps/NumberR.cpp
    src/applications/staticProps/NumberZ.cpp
    src/applications/staticProps/OHFrequencyMap.cpp
    src/applications/staticProps/ObjectCount.cpp
    src/applications/staticProps/P2OrderParameter.cpp
    src/applications/staticProps/P2R.cpp
    src/applications/staticProps/PipeDensity.cpp
    src/applications/staticProps/PotDiff.cpp
    src/applications/staticProps/pAngle.cpp
    src/applications/staticProps/RadialDistrFunc.cpp
    src/applications/staticProps/RhoR.cpp
    src/applications/staticProps/RhoZ.cpp
    src/applications/staticProps/RippleOP.cpp
    src/applications/staticProps/RNEMDStats.cpp
    src/applications/staticProps/SCDOrderParameter.cpp
    src/applications/staticProps/SFGTimeAvg.cpp
    src/applications/staticProps/SpatialStatistics.cpp
    src/applications/staticProps/StaticAnalyser.cpp
    src/applications/staticProps/StaticProps.cpp
    src/applications/staticProps/SurfaceDiffusion.cpp
    src/applications/staticProps/TetrahedralityHBMatrix.cpp
    src/applications/staticProps/TetrahedralityParam.cpp
    src/applications/staticProps/TetrahedralityParamDens.cpp
    src/applications/staticProps/TetrahedralityParamR.cpp
    src/applications/staticProps/TetrahedralityParamRAngle.cpp
    src/applications/staticProps/TetrahedralityParamZ.cpp
    src/applications/staticProps/TetrahedralityParamXYZ.cpp
    src/applications/staticProps/TranslationalOrderParamZ.cpp
    src/applications/staticProps/TwoDGofR.cpp
    src/applications/staticProps/StaticPropsCmd.cpp
    src/applications/staticProps/VelocityZ.cpp
    src/applications/staticProps/DensityHistogram.cpp
    src/applications/staticProps/MomentumHistogram.cpp
    src/applications/staticProps/ChargeHistogram.cpp
    src/applications/staticProps/CurrentDensity.cpp
    src/applications/staticProps/ChargeR.cpp
    src/applications/staticProps/ChargeZ.cpp
    src/applications/staticProps/PositionZ.cpp
    src/applications/staticProps/DipoleOrientation.cpp
    src/applications/staticProps/ChargeDensityZ.cpp
    src/applications/staticProps/OrderParameterProbZ.cpp)

set(NANOPARTICLEBUILDERSOURCE
    src/applications/nanoparticleBuilder/nanoparticleBuilder.cpp
    src/applications/nanoparticleBuilder/shapedLatticeSpherical.cpp
    src/applications/nanoparticleBuilder/nanoparticleBuilderCmd.cpp)

set(NANORODBUILDERSOURCE
    src/applications/nanoparticleBuilder/nanorodBuilder.cpp
    src/applications/nanoparticleBuilder/shapedLatticeRod.cpp
    src/applications/nanoparticleBuilder/shapedLatticeEllipsoid.cpp
    src/applications/nanoparticleBuilder/nanorodBuilderCmd.cpp)

set(NANOROD_PENTBUILDERSOURCE
    src/applications/nanoparticleBuilder/nanorod_pentBuilder.cpp
    src/applications/nanoparticleBuilder/shapedLatticePentRod.cpp
    src/applications/nanoparticleBuilder/nanorod_pentBuilderCmd.cpp)

set(ICOSAHEDRALBUILDERSOURCE
    src/applications/nanoparticleBuilder/icosahedralBuilder.cpp
    src/applications/nanoparticleBuilder/icosahedralBuilderCmd.cpp)

set(RANDOMBUILDERSOURCE src/applications/randomBuilder/randomBuilder.cpp
                        src/applications/randomBuilder/randomBuilderCmd.cpp)

set(SIMPLEBUILDERSOURCE src/applications/simpleBuilder/simpleBuilder.cpp
                        src/applications/simpleBuilder/simpleBuilderCmd.cpp)

set(THERMALIZERSOURCE src/applications/thermalizer/thermalizer.cpp
                      src/applications/thermalizer/thermalizerCmd.cpp)

set(RECENTERSOURCE src/applications/recenter/recenter.cpp
                   src/applications/recenter/recenterCmd.cpp)

set(ELASTICCONSTANTSSOURCE
    src/applications/elasticConstants/elasticConstants.cpp
    src/applications/elasticConstants/elasticConstantsCmd.cpp)

add_executable(DynamicProps ${DYNAMICPROPSSOURCE} ${GETOPT_SOURCE})
target_link_libraries(DynamicProps PRIVATE openmd_single openmd_core openmd_single openmd_core)

if(OpenMP_CXX_FOUND)
    target_compile_definitions(DynamicProps PRIVATE HAVE_OPENMP)
    target_link_libraries(DynamicProps PRIVATE OpenMP::OpenMP_CXX)
endif()
if(LAPACK_FOUND AND BLAS_FOUND)
  # Accelerate deprecated the legacy CBLAS interface in macOS 13.3.
  # -DACCELERATE_NEW_LAPACK opts into the updated headers that replace it.
  if(APPLE AND BLA_VENDOR STREQUAL "Apple")
    target_compile_definitions(DynamicProps PRIVATE ACCELERATE_NEW_LAPACK)
  endif()
endif()

add_executable(Dump2XYZ ${DUMP2XYZSOURCE} ${GETOPT_SOURCE})
add_executable(Hydro ${HYDROSOURCE} ${GETOPT_SOURCE})
add_executable(SequentialProps ${SEQUENTIALPROPSSOURCE} ${GETOPT_SOURCE})
add_executable(StaticProps ${STATICPROPSSOURCE} ${GETOPT_SOURCE})
add_executable(elasticConstants ${ELASTICCONSTANTSSOURCE} ${GETOPT_SOURCE})
add_executable(equationofstate ${EOSSOURCE} ${GETOPT_SOURCE})
add_executable(icosahedralBuilder ${ICOSAHEDRALBUILDERSOURCE} ${GETOPT_SOURCE})
add_executable(nanoparticleBuilder ${NANOPARTICLEBUILDERSOURCE}  ${GETOPT_SOURCE})
add_executable(nanorodBuilder ${NANORODBUILDERSOURCE} ${GETOPT_SOURCE})
add_executable(nanorod_pentBuilder ${NANOROD_PENTBUILDERSOURCE}  ${GETOPT_SOURCE})
add_executable(omd2omd ${OMD2OMDSOURCE} ${GETOPT_SOURCE})
add_executable(randomBuilder ${RANDOMBUILDERSOURCE} ${GETOPT_SOURCE})
add_executable(recenter ${RECENTERSOURCE} ${GETOPT_SOURCE})
add_executable(simpleBuilder ${SIMPLEBUILDERSOURCE} ${GETOPT_SOURCE})
add_executable(thermalizer ${THERMALIZERSOURCE} ${GETOPT_SOURCE})

target_link_libraries(Dump2XYZ PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(Hydro PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(SequentialProps PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(StaticProps PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(elasticConstants PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(equationofstate PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(icosahedralBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(nanoparticleBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(nanorodBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(nanorod_pentBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(omd2omd PRIVATE openmd_single openmd_core openmd_single openmd_core)
target_link_libraries(randomBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(recenter PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(simpleBuilder PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)
target_link_libraries(thermalizer PRIVATE openmd_single openmd_core openmd_single openmd_core openmd_single)

if(LAPACK_FOUND AND BLAS_FOUND)
  target_link_libraries(Hydro PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(Dump2XYZ PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(DynamicProps PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(SequentialProps PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(StaticProps PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(elasticConstants PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(equationofstate PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(icosahedralBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(nanoparticleBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(nanorodBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(nanorod_pentBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(omd2omd PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(randomBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(recenter PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(simpleBuilder PRIVATE ${LAPACK_BLAS_LIBRARIES})
  target_link_libraries(thermalizer PRIVATE ${LAPACK_BLAS_LIBRARIES})
endif()

if(USE_OPENBABEL)
  set(ATOM2OMDSOURCE src/applications/atom2omd/atom2omd.cpp
                     src/applications/atom2omd/openmdformat.cpp)
  add_executable(atom2omd ${ATOM2OMDSOURCE} ${GETOPT_SOURCE})
  # This compile definition allows compilation (with warnings) in Xcode 15.  It
  # should be removed when openbabel is released without std::binary_function
  # calls.
  target_compile_definitions(
    atom2omd PUBLIC _LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION)
  target_link_libraries(atom2omd openmd_single openmd_core ${OPENBABEL_LIBRARIES})
  install(
    TARGETS atom2omd
    RUNTIME
      DESTINATION bin
      PERMISSIONS
        OWNER_READ
        OWNER_WRITE
        OWNER_EXECUTE
        GROUP_READ
        GROUP_EXECUTE
        WORLD_READ
        WORLD_EXECUTE)
endif(USE_OPENBABEL)

set(PYNONUMPY_FILES
    src/python/OMDLexer.py
    src/python/OMDListener.py
    src/python/OMDParser.py
    src/python/OMDVisitor.py
    src/python/OMDFileVisitor.py
    src/applications/utilities/affineScale
    src/applications/utilities/dumpConverter
    src/applications/utilities/funcflExtractor
    src/applications/utilities/omd-solvator
    src/applications/utilities/omdCombined
    src/applications/utilities/omdSplit
    src/applications/utilities/omdShrink
    src/applications/utilities/omdLast
    src/applications/utilities/omd2json
    src/applications/utilities/solvator
    src/applications/utilities/stat2dielectric
    src/applications/utilities/stat2tension
    src/applications/utilities/stat2thcond
    src/applications/utilities/stat2visco
    src/applications/utilities/stat2pcorr
    src/applications/hydrodynamics/hydroExplainer
    src/applications/utilities/waterBoxer
    src/applications/utilities/waterRotator
    src/applications/utilities/waterSphere
    src/applications/utilities/stat2dipolecorr
    samples/Madelung/dipoles/fieldValues)

set(PYNUMPY_FILES
    src/applications/utilities/hbtetAnalyzer
    src/applications/utilities/pack2omd
    src/applications/utilities/principalAxisCalculator
    src/applications/utilities/protonSampler
    src/applications/utilities/slabBuilder
    src/applications/utilities/tcf2sfg
    src/applications/utilities/vcorr2spectrum
    src/applications/utilities/waterReplacer
    src/applications/utilities/wcorr2spectrum
    samples/Madelung/dipoles/buildDipolarArray
    samples/Madelung/dipoles/changeCutoff
    samples/Madelung/quadrupoles/buildQuadrupolarArray)

set(PYSCIPY_FILES
    src/applications/utilities/lcorrzFit
    src/applications/utilities/slipLength
    src/applications/utilities/solLiqFricCalc)

if(SCIPY_FOUND)
  set(PY_FILES ${PYNONUMPY_FILES} ${PYNUMPY_FILES} ${PYSCIPY_FILES})
else(SCIPY_FOUND)
  if(Python3_NumPy_FOUND)
    set(PY_FILES ${PYNONUMPY_FILES} ${PYNUMPY_FILES})
  else(Python3_NumPy_FOUND)
    set(PY_FILES ${PYNONUMPY_FILES})
  endif(Python3_NumPy_FOUND)
endif(SCIPY_FOUND)

if(Python3_Interpreter_FOUND)
  if(WIN32)
    set(PYEXT ".py")
  else(WIN32)
    set(PYEXT "")
  endif(WIN32)

  foreach(PY_FILE ${PY_FILES})
    get_filename_component(filename "${PY_FILE}" NAME)
    get_filename_component(directory "${PY_FILE}" DIRECTORY)
    configure_file(
      ${PY_FILE} "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${filename}${PYEXT}" @ONLY)
      if(${PY_FILE} MATCHES "samples")
        install(
          FILES "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${filename}${PYEXT}"
          DESTINATION ${directory}
          PERMISSIONS
          OWNER_READ
          OWNER_WRITE
          OWNER_EXECUTE
          GROUP_READ
          GROUP_EXECUTE
          WORLD_READ
          WORLD_EXECUTE)
      else()
        install(
          FILES "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${filename}${PYEXT}"
          DESTINATION bin
          PERMISSIONS
          OWNER_READ
          OWNER_WRITE
          OWNER_EXECUTE
          GROUP_READ
          GROUP_EXECUTE
          WORLD_READ
          WORLD_EXECUTE)
      endif()
  endforeach(PY_FILE)
endif(Python3_Interpreter_FOUND)

install(
  FILES LICENSE README.md
  DESTINATION .
  PERMISSIONS OWNER_READ GROUP_READ WORLD_READ)
install(
  TARGETS openmd_core
          openmd_single
          openmd
          Dump2XYZ
          StaticProps
          DynamicProps
          SequentialProps
          simpleBuilder
          randomBuilder
          nanoparticleBuilder
          icosahedralBuilder
          nanorodBuilder
          nanorod_pentBuilder
          omd2omd
          equationofstate
          thermalizer
          recenter
          elasticConstants
          Hydro
  RUNTIME
    DESTINATION bin
    PERMISSIONS
      OWNER_READ
      OWNER_WRITE
      OWNER_EXECUTE
      GROUP_READ
      GROUP_EXECUTE
      WORLD_READ
      WORLD_EXECUTE
  LIBRARY DESTINATION lib PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ
                                      WORLD_READ
  ARCHIVE DESTINATION lib PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ
                                      WORLD_READ)

install(
  DIRECTORY forceFields/
  DESTINATION forceFields
  DIRECTORY_PERMISSIONS
    OWNER_READ
    OWNER_WRITE
    OWNER_EXECUTE
    GROUP_READ
    GROUP_EXECUTE
    WORLD_READ
    WORLD_EXECUTE
  PATTERN ".svn" EXCLUDE PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ WORLD_READ)

# maybe should be exluding *.xyz files also:
install(
  DIRECTORY samples/
  DESTINATION samples
  DIRECTORY_PERMISSIONS
    OWNER_READ
    OWNER_WRITE
    OWNER_EXECUTE
    GROUP_READ
    GROUP_EXECUTE
    WORLD_READ
    WORLD_EXECUTE
  PATTERN ".DS_STORE" EXCLUDE
  PATTERN ".svn" EXCLUDE
  PATTERN "*.avol" EXCLUDE
  PATTERN "*.boq" EXCLUDE
  PATTERN "*.bow" EXCLUDE
  PATTERN "*.Chargehist" EXCLUDE
  PATTERN "*.ChargeZ" EXCLUDE
  PATTERN "*.dump" EXCLUDE
  PATTERN "*.eor" EXCLUDE
  PATTERN "*.fz" EXCLUDE
  PATTERN "*.gofr" EXCLUDE
  PATTERN "*.lcorrZ" EXCLUDE
  PATTERN "*.Qz" EXCLUDE
  PATTERN "*.rcorr" EXCLUDE
  PATTERN "*.rcorrZ" EXCLUDE
  PATTERN "*.report" EXCLUDE
  PATTERN "*.rnemd" EXCLUDE
  PATTERN "*.stat" EXCLUDE
  PATTERN "buildDipolarArray" EXCLUDE
  PATTERN "buildQuadrupolarArray" EXCLUDE
  PATTERN "changeCutoff" EXCLUDE
  PATTERN "fieldValues" EXCLUDE 
  PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ WORLD_READ)

install(
  FILES "${CMAKE_CURRENT_SOURCE_DIR}/docs/OpenMDmanual.pdf"
        "${CMAKE_CURRENT_SOURCE_DIR}/docs/AUTHORS"
        "${CMAKE_CURRENT_SOURCE_DIR}/docs/INSTALL.md"
        "${CMAKE_CURRENT_SOURCE_DIR}/QUICK_START.md"
        "${CMAKE_CURRENT_SOURCE_DIR}/README.md"
  DESTINATION docs
  PERMISSIONS OWNER_READ OWNER_WRITE GROUP_READ WORLD_READ)

message(STATUS)
message(STATUS "========== OpenMD Build Information ==========")
message(STATUS "Current revision ........... = ${GIT_SHA1}")
message(STATUS "Current date/time .......... = ${BUILD_DATE}")
message(STATUS "CMAKE_SYSTEM ............... = ${CMAKE_SYSTEM}")
message(STATUS "==============================================")
message(STATUS "CMAKE_BUILD_TYPE ........... = ${CMAKE_BUILD_TYPE}")
message(STATUS "CMAKE_INSTALL_PREFIX ....... = ${CMAKE_INSTALL_PREFIX}")
message(STATUS "Build as SINGLE_PRECISION .. = ${SINGLE_PRECISION}")
message(STATUS "CMAKE_CXX_COMPILER ......... = ${CMAKE_CXX_COMPILER}")
# message( STATUS "MPI_CXX_COMPILER ........... = ${MPI_CXX_COMPILER}")
message(STATUS "MPI_CXX_INCLUDE_PATH ....... = ${MPI_CXX_INCLUDE_PATH}")
message(STATUS "MPI_CXX_LIBRARIES .......... = ${MPI_CXX_LIBRARIES}")
message(STATUS "OPENBABEL_DIR .............. = ${OPENBABEL_DIR}")
message(STATUS "OPENBABEL_INCLUDE_DIR ...... = ${OPENBABEL_INCLUDE_DIR}")
message(STATUS "OPENBABEL_LIBRARIES ........ = ${OPENBABEL_LIBRARIES}")
message(STATUS "NLOHMANN_JSON .............. = ${NLOHMANN_JSON}")
message(STATUS "RAPID_JSON ................. = ${RAPID_JSON}")
message(STATUS "stl_reader_INCLUDE_DIR ..... = ${stl_reader_INCLUDE_DIR}")
message(STATUS "ANTLR4_INCLUDE_DIR ......... = ${ANTLR4_INCLUDE_DIR}")
message(STATUS "ANTLR4_LIB ................. = ${ANTLR4_LIB}")
message(STATUS "QHULL_ROOT ................. = ${QHULL_ROOT}")
message(STATUS "QHULL_INCLUDE_DIR .......... = ${QHULL_INCLUDE_DIR}")
message(STATUS "QHULL_LIBRARIES ............ = ${QHULL_LIBRARIES}")
message(STATUS "ZLIB_ROOT .................. = ${ZLIB_ROOT}")
message(STATUS "ZLIB_INCLUDE_DIR ........... = ${ZLIB_INCLUDE_DIR}")
message(STATUS "ZLIB_LIBRARIES ............. = ${ZLIB_LIBRARIES}")
message(STATUS "FFTW3_ROOT ................. = ${FFTW3_ROOT}")
message(STATUS "FFTW3_INCLUDE_DIR .......... = ${FFTW3_INCLUDE_DIR}")
message(STATUS "FFTW3_LIBRARIES ............ = ${FFTW3_LIBRARIES}")
message(STATUS "LAPACK_LIBRARIES ........... = ${LAPACK_LIBRARIES}")
message(STATUS "BLAS_LIBRARIES ............. = ${BLAS_LIBRARIES}")
message(STATUS "CBLAS_INCLUDE_DIR .......... = ${CBLAS_INCLUDE_DIR}")
message(STATUS "Python3_EXECUTABLE ......... = ${Python3_EXECUTABLE}")
message(STATUS "DOXYGEN_EXECUTABLE ......... = ${DOXYGEN_EXECUTABLE}")
message(STATUS)
message(
  STATUS
    "To override these options, add -D{OPTION_NAME}=... to the cmake command")
message(STATUS "Particularly useful defines are for:")
message(STATUS)
message(
  STATUS
    "  -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX} (where OpenMD will be installed)"
)
message(STATUS "         -DOPENBABEL_DIR=/path/to/openbabel")
message(STATUS "            -DQHULL_ROOT=/path/to/qhull")
message(STATUS "            -DFFTW3_ROOT=/path/to/fftw3")
message(STATUS)
if(WIN32)
  message(STATUS "To build and install OpenMD, enter: ")
  message(
    STATUS "  msbuild /m ALL_BUILD.vcxproj /p:Configuration=${CMAKE_BUILD_TYPE}"
  )
  message(STATUS "followed by:")
  message(
    STATUS "  msbuild /m INSTALL.vcxproj /p:Configuration=${CMAKE_BUILD_TYPE}")
else(WIN32)
  message(
    STATUS "To build and install OpenMD, enter \"make\" and \"make install\"")
endif(WIN32)
message(STATUS)

# build a CPack driven installer package
if(NOT DEFINED CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS_NO_WARNINGS)
  set(CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS_NO_WARNINGS ON)
endif()
include(InstallRequiredSystemLibraries)
set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE")
set(CPACK_PACKAGE_VERSION_MAJOR "${VERSION_MAJOR}")
set(CPACK_PACKAGE_VERSION_MINOR "${VERSION_MINOR}")
include(CPack)
