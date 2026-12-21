cmake_minimum_required(VERSION 3.22)
project(cudaParticles LANGUAGES CXX)

set(ENV{WM_LINKFLAGS} "")
set(ENV{FOAM_LINKFLAGS} "")
set(ENV{LINK_LIBS} "")
set(ENV{FOAM_LIBS} "")
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Kokkos REQUIRED)
find_package(MPI REQUIRED COMPONENTS CXX)

add_library(NeoN::NeoN SHARED IMPORTED GLOBAL)
set_target_properties(NeoN::NeoN PROPERTIES
    IMPORTED_LOCATION "${NEON_ROOT}/lib/libNeoN.so"
    INTERFACE_INCLUDE_DIRECTORIES "${NEON_ROOT}/include;${NEON_ROOT}/include/kokkos"
    INTERFACE_COMPILE_DEFINITIONS "FMT_HEADER_ONLY=1;NN_WITH_KOKKOS=1;NEON_ENABLE_CUDA=1;NEON_ENABLE_THREADS=1;NF_WITH_UMPIRE=1;NF_WITH_GINKGO=1;NN_WITH_SUNDIALS=0;NF_WITH_SPDLOG=0;NF_WITH_PETSC=0;NeoN_DP_SCALAR=1;NF_WITH_MPI_SUPPORT=1;NF_REQUIRE_MPI_THREAD_SUPPORT=1"
    INTERFACE_LINK_LIBRARIES "Kokkos::kokkos;MPI::MPI_CXX"
)

set(FOAM_DIR "$ENV{WM_PROJECT_DIR}")
set(FOAM_LIB "$ENV{FOAM_LIBBIN}")

add_subdirectory(particles)
add_subdirectory(coupling)
add_subdirectory(solver)

get_target_property(_all_libs neoPimpleFoam_particles LINK_LIBRARIES)
if(_all_libs)
    set(_clean_libs "")
    foreach(_lib IN LISTS _all_libs)
        if(NOT _lib MATCHES "LINKER:" AND NOT _lib MATCHES "--as-needed" AND NOT _lib MATCHES "-Wl,")
            list(APPEND _clean_libs "${_lib}")
        endif()
    endforeach()
    set_target_properties(neoPimpleFoam_particles PROPERTIES LINK_LIBRARIES "${_clean_libs}")
    message(STATUS "Filtered link libraries: ${_clean_libs}")
endif()


target_compile_options(neoPimpleFoam_particles PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:-diag-suppress=611,997>
    $<$<COMPILE_LANGUAGE:CXX>:-Wno-overloaded-virtual>
)