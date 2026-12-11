
# Copyright (c) 2017-2024 King Abdullah University of Science and Technology,
# All rights reserved.
# ExaGeoStat is a software package, provided by King Abdullah University of Science and Technology (KAUST).

# @file CMakeLists.txt
# @version 1.1.0
# @author Mahmoud ElKarargy
# @date 2023-01-31

set(EXAGEOSTAT_TESTFILES

        ${CMAKE_CURRENT_SOURCE_DIR}/TestConfigurations.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/TestOptimizerStopping.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/TestHiCMAMixedPrecision.cpp

        ${EXAGEOSTAT_TESTFILES}
        PARENT_SCOPE
        )
