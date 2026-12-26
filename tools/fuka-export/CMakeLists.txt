# Build fuka-export against a built FUKA (HOME_KADATH: its root; see the guide, "Importing FUKA data").
#
# FUKA 3.0 (github.com/FUKA-ID/fuka, release/v3.0.0 at c428d62): the library build records itself in
# $HOME_KADATH/lib/cmake/Kadath, and this file loads it with find_package(Kadath), which brings the library, every
# dependency in link order, the include directories and the compile definitions (WITH_GRHAYL_EOS with GRHayL,
# DEFAULT_KAD_MEM for the exporter-only library). The exporter-only library is enough and needs no MPI, ScaLAPACK
# or MUMPS (FFTW3, GSL, LAPACK/BLAS, Boost headers; GRHayL for stellarcollapse tables):
#
#   export HOME_KADATH=/path/to/fuka3-export        # a checkout of its own: the solvers need the normal library
#   cd $HOME_KADATH/build_release && . compile -DKADATH_EXPORTER_ONLY=ON   # with tables: -DGRHAYL_EOS=ON as well
#   cd tools/fuka-export && mkdir build && cd build && cmake .. && make
#
# GRHayL follows the library (a contradicting -DGRHAYL_EOS stops cmake). A normal (MPI) 3.0 library works as well.
#
# FUKA 2.4.5 (bitbucket.org/fukaws/fuka, 34513e8; no lib/cmake/Kadath): FUKA's own Cmake/CMakeExec.cmake, as its
# readers (codes/reader_test/CMakeLists.txt): cmake -DCMAKE_BUILD_TYPE=Release -DPAR_VERSION=ON .. (with GRHayL:
# -DGRHAYL_EOS=ON, GRHAYL_ROOT set, as for FUKA itself). The source finds the version from the headers.
cmake_minimum_required(VERSION 3.12)
project(fuka_export CXX)

if("$ENV{HOME_KADATH}" STREQUAL "")
    message(FATAL_ERROR "HOME_KADATH is not set: the root of a built FUKA tree")
endif()
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
find_package(OpenMP)

if(EXISTS "$ENV{HOME_KADATH}/lib/cmake/Kadath/KadathConfig.cmake")
    # FUKA 3.0
    cmake_minimum_required(VERSION 3.16)
    find_package(Kadath CONFIG REQUIRED PATHS $ENV{HOME_KADATH}/lib/cmake NO_DEFAULT_PATH)
    set(CMAKE_CXX_STANDARD 17)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    add_executable(fuka-export fuka_export.cpp single_hole.cpp)
    target_link_libraries(fuka-export PRIVATE Kadath::kadath)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(fuka-export PRIVATE OpenMP::OpenMP_CXX)
    endif()
    if(Kadath_EXPORTER_ONLY)
        message(STATUS "fuka-export: FUKA 3.0, exporter-only library")
    else()
        message(STATUS "fuka-export: FUKA 3.0, parallel library")
    endif()
    message(STATUS "fuka-export: GRHayL ${GRHAYL_EOS}")
else()
    # FUKA 2.x
    include($ENV{HOME_KADATH}/Cmake/CMakeExec.cmake)
    if(OpenMP_FOUND)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    endif()
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    add_executable(fuka-export fuka_export.cpp single_hole.cpp)
    target_link_libraries(fuka-export ${LIB_KADATH} ${PGPLOT_LIBRARIES} ${GSL_LIBRARIES} ${FFTW_LIBRARIES} ${LAPACK_LIBRARIES} ${SCALAPACK_LIBRARIES} ${BLACS_LIBRARIES} ${GRHAYL_LIBRARIES})
    message(STATUS "fuka-export: FUKA 2.x")
endif()
