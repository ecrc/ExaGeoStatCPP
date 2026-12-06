# Use the current upstream exported package, including its transitive runtime,
# STARS-H, HCORE and GPU dependencies. Do not silently find an old pkg-config
# installation or auto-build the obsolete hicma-x-dev branch.
# The application's legacy FindLAPACKE provides variables; current DPLASMA
# exports a dependency on the namespaced target.
if(NOT TARGET LAPACKE::LAPACKE)
    find_package(LAPACKE REQUIRED)
    add_library(LAPACKE::LAPACKE INTERFACE IMPORTED)
    set_target_properties(LAPACKE::LAPACKE PROPERTIES
        INTERFACE_LINK_LIBRARIES "${LAPACKE_LIBRARIES}"
        INTERFACE_INCLUDE_DIRECTORIES "${LAPACKE_INCLUDE_DIRS}")
endif()
find_package(HICMAParsec CONFIG REQUIRED)
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_LIBRARIES HICMAParsec::hicma_parsec)
check_cxx_source_compiles("
#include <hicma_parsec.h>
#undef str
int main() {
    hicma_parsec_params_t p{};
    (void)p.mx_format_name;
    (void)p.gemm_sp_arg;
    (void)p.operand_cache;
    return 0;
}" EXAGEOSTAT_HICMA_HAS_SIX_MP_OPTIONS)
unset(CMAKE_REQUIRED_LIBRARIES)
if(NOT EXAGEOSTAT_HICMA_HAS_SIX_MP_OPTIONS)
    message(FATAL_ERROR "HiCMA-X is too old: install ecrc/hicma-x commit e1f791fc987bf4f37f9b0e8494d8b54d6359686a or a compatible newer version and set HICMAParsec_DIR.")
endif()
find_program(EXAGEOSTAT_PARSEC_PTGPP parsec-ptgpp
    HINTS "${HICMA_PARSEC_LIBRARY_DIR}/../bin" REQUIRED)
list(APPEND LIBS HICMAParsec::hicma_parsec)
