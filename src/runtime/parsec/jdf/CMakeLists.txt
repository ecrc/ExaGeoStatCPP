
# Copyright (c) 2017-2024 King Abdullah University of Science and Technology,
# All rights reserved.
# ExaGeoStat is a software package, provided by King Abdullah University of Science and Technology (KAUST).

# @file CMakeLists.txt
# @version 1.1.0
# @brief CMake build script for jdf directory
# @author Mahmoud ElKarargy
# @date 2024-10-17

# Add .jdf files
set(JDF_FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/ReadCSVTimeSlot.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ReadCSVComplex.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ReadCSVToComplex.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ReadCSVToComplexTimeSlot.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ReadCSV.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ForwardSHT.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/MeanSquaredError.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DifferenceDouble.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/ForwardSHTReshape.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/GetMatrixNorm.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/InverseSHT.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/MatrixCompress.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DMatrixDet.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DMatrixGeneration.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DMatrixSetDiagonal.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DMatrixSum.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DZGeneration.jdf
        ${CMAKE_CURRENT_SOURCE_DIR}/DZSum.jdf
)

# Output directory for generated sources
set(JDF_OUTPUT_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated_jdf")

# Make sure the output directory exists
file(MAKE_DIRECTORY ${JDF_OUTPUT_DIR})

foreach (jdf_file ${JDF_FILES})
    get_filename_component(jdf_name ${jdf_file} NAME_WE)
    execute_process(
            COMMAND "${EXAGEOSTAT_PARSEC_PTGPP}" -E -i "${jdf_file}" -o "${jdf_name}"
            WORKING_DIRECTORY "${JDF_OUTPUT_DIR}"
            RESULT_VARIABLE jdf_result
            ERROR_VARIABLE jdf_error
    )
    if(NOT jdf_result EQUAL 0)
        message(FATAL_ERROR "PaRSEC generation failed for ${jdf_name}: ${jdf_error}")
    endif()
    list(APPEND JDF_GENERATED_SOURCES ${JDF_OUTPUT_DIR}/${jdf_name}.c)
endforeach ()

set(JDF_GENERATED_SOURCES
        ${JDF_GENERATED_SOURCES}
        PARENT_SCOPE
)
