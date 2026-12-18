# Build fuka-export against a built FUKA (HOME_KADATH: its root, with lib/libkadath.a; see the guide, "Importing
# FUKA data"). As FUKA's own readers (codes/reader_test/CMakeLists.txt):
#
#   export HOME_KADATH=/path/to/fuka
#   mkdir build && cd build && cmake -DCMAKE_BUILD_TYPE=Release .. && make
#   (with GRHayL: cmake -DGRHAYL_EOS=ON ..., GRHAYL_ROOT set, as for FUKA itself)
cmake_minimum_required(VERSION 3.12)
project(fuka_export CXX)

include ($ENV{HOME_KADATH}/Cmake/CMakeExec.cmake)
find_package(OpenMP)
if (OpenMP_FOUND)
    set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
add_executable(fuka-export fuka_export.cpp)
target_link_libraries(fuka-export ${LIB_KADATH} ${PGPLOT_LIBRARIES} ${GSL_LIBRARIES} ${FFTW_LIBRARIES} ${LAPACK_LIBRARIES} ${SCALAPACK_LIBRARIES} ${BLACS_LIBRARIES} ${GRHAYL_LIBRARIES})
