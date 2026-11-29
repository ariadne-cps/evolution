cmake_minimum_required(VERSION 3.15)
project(AriadneEvolution VERSION 3.0)
option(WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(BUILD_PYTHON_BINDINGS "Build Python bindings" ON)

if(NOT TARGET ariadne-build)
    find_package(Git REQUIRED)
    # Keep the initial Build checkout output in English.
    execute_process(
        COMMAND "${CMAKE_COMMAND}" -E env "LC_ALL=C"
                "${GIT_EXECUTABLE}" -C "${CMAKE_CURRENT_SOURCE_DIR}"
                submodule update --init -- ss/bui
        RESULT_VARIABLE _result)
    if(_result)
        message(FATAL_ERROR "Cannot initialize build submodule")
    endif()
    include("${CMAKE_CURRENT_SOURCE_DIR}/ss/bui/cmake/ProjectOptions.cmake")
endif()


require_same_dependency_commit(Build CHAINS
    "build" "tree|build" "integration|build" "system|build" "neural-set|build" "expression-set|build" "equation-solving|build" "drawing|build")
require_same_dependency_commit(Function CHAINS
    "integration|function"
    "system|hybrid|symbolic|function"
    "expression-set|symbolic|function"
    "equation-solving|function")
require_same_dependency_commit(Logging CHAINS
    "tree|threading|logging"
    "integration|logging"
    "neural-set|ann|threading|logging"
    "equation-solving|logging"
    "benchmarking|logging")
require_same_dependency_commit(Set CHAINS
    "drawing|set" "expression-set|set" "neural-set|set")
require_same_dependency_commit(Ann CHAINS
    "neural-set|ann" "system|ann")
require_same_dependency_commit(Threading CHAINS
    "drawing|threading" "neural-set|ann|threading" "system|ann|threading")

ariadne_setup_module(evolution)
