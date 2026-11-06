cmake_minimum_required(VERSION 3.30)

project(research-tools LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(base STATIC)
target_compile_features(base PUBLIC cxx_std_20)
target_sources(base
    PUBLIC
        FILE_SET CXX_MODULES
        BASE_DIRS src
        FILES
            src/base/result.cppm
            src/base/text.cppm
            src/base/geometry.cppm
            src/base/units.cppm
            src/base/element.cppm
)

add_library(format STATIC)
target_compile_features(format PUBLIC cxx_std_20)
target_link_libraries(format PUBLIC base)
target_sources(format
    PUBLIC
        FILE_SET CXX_MODULES
        BASE_DIRS src
        FILES
            src/format/xyz.cppm
            src/format/engrad.cppm
            src/format/pdb.cppm
            src/format/dcd.cppm
            src/format/amber.cppm
    PRIVATE
        src/format/dcd.cpp
        src/format/amber.cpp
)
