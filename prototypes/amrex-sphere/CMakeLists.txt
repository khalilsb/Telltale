# Spike for issue #19: AMReX on potential flow past a sphere.
# Built on its own, never by the root project or CI:
#   cmake -S prototypes/amrex-sphere -B build/amrex/sphere -DAMReX_DIR=<install>/lib/cmake/AMReX
cmake_minimum_required(VERSION 3.24)
project(amrex_sphere LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
# Works with a serial or an MPI build of AMReX; OpenMP does not compile with MSVC.
find_package(AMReX 26.12 REQUIRED COMPONENTS 3D EB LSOLVERS)
add_executable(amrex-sphere main.cpp)
target_link_libraries(amrex-sphere PRIVATE AMReX::amrex)
if (WIN32)
  target_link_libraries(amrex-sphere PRIVATE psapi)
endif()
