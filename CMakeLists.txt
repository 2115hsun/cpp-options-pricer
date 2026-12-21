cmake_minimum_required(VERSION 3.20)
project(pricer VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)

# Library code: headers in include/pricer/, sources in src/ (added from Phase 2).
add_library(pricer_core INTERFACE)
target_include_directories(pricer_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# The Python extension module: `import pricer`.
pybind11_add_module(pricer bindings/module.cpp)
target_link_libraries(pricer PRIVATE pricer_core)

if(MSVC)
    target_compile_options(pricer PRIVATE /W4 /permissive-)
else()
    target_compile_options(pricer PRIVATE -Wall -Wextra -Wpedantic)
endif()

install(TARGETS pricer LIBRARY DESTINATION .)
