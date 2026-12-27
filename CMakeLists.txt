cmake_minimum_required(VERSION 3.20)
project(pricer VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)

# The C++ library: everything lives in cpp/, each .hpp next to its .cpp.
# Add each new .cpp file to this list.
add_library(pricer_core STATIC
    cpp/engines/analytic.cpp
    cpp/engines/monte_carlo.cpp
    cpp/engines/crank_nicolson.cpp
    cpp/engines/drawdown.cpp
)
target_include_directories(pricer_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/cpp)

# The Python extension module: `import pricer`.
pybind11_add_module(pricer cpp/python_bindings.cpp)
target_link_libraries(pricer PRIVATE pricer_core)

foreach(t pricer_core pricer)
    if(MSVC)
        target_compile_options(${t} PRIVATE /W4 /permissive-)
    else()
        target_compile_options(${t} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()

install(TARGETS pricer LIBRARY DESTINATION .)
