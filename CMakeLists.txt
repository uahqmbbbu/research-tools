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
            src/format/orca.cppm
            src/format/pdb.cppm
            src/format/dcd.cppm
            src/format/amber.cppm
    PRIVATE
        src/format/xyz.cpp
        src/format/orca.cpp
        src/format/dcd.cpp
        src/format/amber.cpp
)

add_library(fragment STATIC)
target_compile_features(fragment PUBLIC cxx_std_20)
target_link_libraries(fragment PUBLIC format)
target_sources(fragment
    PUBLIC
        FILE_SET CXX_MODULES
        BASE_DIRS src
        FILES
            src/fragment/nucleic.cppm
    PRIVATE
        src/fragment/nucleic.cpp
)

add_executable(orca-engrad2xyz app/orca-engrad2xyz.cpp)
target_include_directories(orca-engrad2xyz PRIVATE src)
target_link_libraries(orca-engrad2xyz PRIVATE format)

add_executable(orca-engrad2mace app/orca-engrad2mace.cpp)
target_include_directories(orca-engrad2mace PRIVATE src)
target_link_libraries(orca-engrad2mace PRIVATE format)

add_executable(orca-engrad2mace-NoD4 app/orca-engrad2mace-NoD4.cpp)
target_include_directories(orca-engrad2mace-NoD4 PRIVATE src)
target_link_libraries(orca-engrad2mace-NoD4 PRIVATE format)

add_executable(pdb2xyz app/pdb2xyz.cpp)
target_include_directories(pdb2xyz PRIVATE src)
target_link_libraries(pdb2xyz PRIVATE format)

add_executable(update-pdb-coord app/update-pdb-coord.cpp)
target_include_directories(update-pdb-coord PRIVATE src)
target_link_libraries(update-pdb-coord PRIVATE format)

add_executable(xyz2dcd app/xyz2dcd.cpp)
target_include_directories(xyz2dcd PRIVATE src)
target_link_libraries(xyz2dcd PRIVATE format)

add_executable(extract-xyz app/extract-xyz.cpp)
target_include_directories(extract-xyz PRIVATE src)
target_link_libraries(extract-xyz PRIVATE format)

add_executable(eegmfcc-frag-xyz app/eegmfcc-frag-xyz.cpp)
target_include_directories(eegmfcc-frag-xyz PRIVATE src)
target_link_libraries(eegmfcc-frag-xyz PRIVATE fragment)

add_executable(xyz2orca-input app/xyz2orca-input.cpp)
target_include_directories(xyz2orca-input PRIVATE src)
target_link_libraries(xyz2orca-input PRIVATE format)

add_library(nonbonded STATIC)
target_compile_features(nonbonded PUBLIC cxx_std_20)
target_link_libraries(nonbonded PUBLIC base)
target_sources(nonbonded
    PUBLIC
        FILE_SET CXX_MODULES
        BASE_DIRS src
        FILES
            src/nonbonded/nonbonded.cppm
)

add_executable(atom-interaction app/atom-interaction.cpp)
target_include_directories(atom-interaction PRIVATE src)
target_link_libraries(atom-interaction PRIVATE format nonbonded)
