cmake_minimum_required(VERSION 3.10)
project(tenso_structures)

# Set the C++ standard to C++17
#set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native -flto" )

# ---------------------------------------------------------------------------
# External dependencies (override on the command line with -D<VAR>=<path>)
# ---------------------------------------------------------------------------
# Dear ImGui source tree (https://github.com/ocornut/imgui)
set(IMGUI_DIR "$ENV{HOME}/imgui" CACHE PATH "Path to the Dear ImGui source tree")

# TracingFieldLib, expected as a sibling checkout by default
set(TRACEFIELD_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../TracingFieldLib" CACHE PATH "Path to the TracingFieldLib checkout")
set(TRACEFIELD_DIR "${TRACEFIELD_ROOT}/include")
set(EIGENPATH "${TRACEFIELD_ROOT}/external_lib/eigen-3.4.0/")
set(IGLLIB "${TRACEFIELD_ROOT}/external_lib/libigl/include/")

# Gurobi (commercial, needs a license): the headers are required to compile.
# Found automatically in /Library/gurobi<version>/macos_universal2 (the most
# recent version); override with -DGUROBI_HOME=<path> or $GUROBI_HOME.
if(NOT GUROBI_HOME AND DEFINED ENV{GUROBI_HOME})
    set(GUROBI_HOME "$ENV{GUROBI_HOME}")
endif()
if(NOT GUROBI_HOME)
    file(GLOB _gurobi_dirs "/Library/gurobi*/macos_universal2")
    if(_gurobi_dirs)
        if(CMAKE_VERSION VERSION_LESS 3.18)
            list(SORT _gurobi_dirs)
        else()
            list(SORT _gurobi_dirs COMPARE NATURAL)
        endif()
        list(REVERSE _gurobi_dirs)
        list(GET _gurobi_dirs 0 GUROBI_HOME)
    else()
        message(FATAL_ERROR "Gurobi not found in /Library/gurobi*/macos_universal2. Pass -DGUROBI_HOME=<path> (see README.md).")
    endif()
endif()
set(GUROBI_HOME "${GUROBI_HOME}" CACHE PATH "Path to the Gurobi installation (contains include/gurobi_c++.h)")
set(GUROBI_PATH "${GUROBI_HOME}")

foreach(_dir IMGUI_DIR TRACEFIELD_ROOT GUROBI_HOME)
    if(NOT EXISTS "${${_dir}}")
        message(FATAL_ERROR "${_dir} not found: '${${_dir}}'. Pass -D${_dir}=<path> (see README.md).")
    endif()
endforeach()

# Address / undefined behaviour sanitizers for Debug builds (off by default)
option(ENABLE_SANITIZERS "Enable ASan/UBSan in Debug builds" OFF)
if(ENABLE_SANITIZERS)
    set(SANITIZE_FLAGS "-fsanitize=address -fsanitize=undefined")
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${SANITIZE_FLAGS} -g -O1")
    set(CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} ${SANITIZE_FLAGS}")
endif()

# TracingFieldLib's quadrangulation look-up table (read at runtime by LoadLUT())
add_definitions(-DLUT_PATH="${TRACEFIELD_DIR}/Lut.txt")

include_directories(${TRACEFIELD_DIR})
include_directories(${IMGUI_DIR})
include_directories(${IMGUI_DIR}/backends)
include_directories(/opt/homebrew/include)
include_directories(${EIGENPATH})
include_directories(${GUROBI_PATH})
include_directories(${GUROBI_PATH}/include)
include_directories(${IGLLIB})

# Find GLEW (installed via Homebrew)
find_library(GLEW_LIB NAMES GLEW glew PATHS /opt/homebrew/lib /usr/local/lib)
find_path(GLEW_INCLUDE_DIR GL/glew.h PATHS /opt/homebrew/include /usr/local/include)
if(NOT GLEW_LIB OR NOT GLEW_INCLUDE_DIR)
    message(FATAL_ERROR "GLEW not found")
endif()

add_executable(${PROJECT_NAME} main.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/tenso_structures/adjacency.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/tenso_structures/PBD.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/external/Clipper/clipper.cpp
        ${IMGUI_DIR}/imgui.cpp
        ${IMGUI_DIR}/imgui_demo.cpp
        ${IMGUI_DIR}/imgui_draw.cpp
        ${IMGUI_DIR}/imgui_tables.cpp
        ${IMGUI_DIR}/imgui_widgets.cpp
        ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
        ${IMGUI_DIR}/backends/imgui_impl_opengl2.cpp
)

target_include_directories(${PROJECT_NAME} PRIVATE ${GLEW_INCLUDE_DIR})


target_link_libraries(${PROJECT_NAME}
        ${GLEW_LIB}
        "-framework OpenGL"
        "-framework Cocoa"
        "-framework IOKit"
        "-framework CoreVideo"
        "-L/opt/homebrew/lib"
        "-lglfw"
)

target_link_libraries(${PROJECT_NAME}
        "/Library/gurobi1200/macos_universal2/lib/libgurobi_c++.a"
        "/Library/gurobi1200/macos_universal2/lib/libgurobi120.dylib"
)