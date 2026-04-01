# =============================================================================
# HackRF Waterfall - CMake Build Configuration
# =============================================================================

cmake_minimum_required(VERSION 3.10)
project(violator C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(PkgConfig REQUIRED)

pkg_check_modules(HACKRF REQUIRED libhackrf)
pkg_check_modules(FFTW3F REQUIRED fftw3f)
find_package(OpenGL REQUIRED)

if(APPLE)
    pkg_check_modules(GLUT QUIET freeglut)
    
    if(NOT GLUT_FOUND)
        find_library(GLUT_LIBRARY NAMES GLUT freeglut
            PATHS /System/Library/Frameworks /Library/Frameworks /usr/local/lib /opt/homebrew/lib
        )
        find_path(GLUT_INCLUDE_DIR NAMES GL/glut.h GLUT/glut.h
            PATHS /System/Library/Frameworks /Library/Frameworks /usr/local/include /opt/homebrew/include
        )
        if(GLUT_INCLUDE_DIR AND GLUT_LIBRARY)
            set(GLUT_FOUND TRUE)
            set(GLUT_LIBRARIES ${GLUT_LIBRARY})
        endif()
    endif()
else()
    find_package(GLUT REQUIRED)
endif()

include_directories(
    ${CMAKE_SOURCE_DIR}/include
    ${HACKRF_INCLUDE_DIRS}
    ${FFTW3F_INCLUDE_DIRS}
    ${OPENGL_INCLUDE_DIR}
)

if(GLUT_INCLUDE_DIR AND NOT GLUT_INCLUDE_DIRS)
    include_directories(${GLUT_INCLUDE_DIR})
endif()

set(SOURCES src/main.c)
set(HEADERS include/viridis.h)

add_executable(violator ${SOURCES} ${HEADERS})

target_link_libraries(violator
    ${HACKRF_LIBRARIES}
    ${FFTW3F_LIBRARIES}
    ${OPENGL_LIBRARIES}
    m
)

if(GLUT_LIBRARIES)
    target_link_libraries(violator ${GLUT_LIBRARIES})
endif()

# macOS frameworks - FIXED: Added CoreFoundation
if(APPLE)
    target_link_libraries(violator
        "-framework OpenGL"
        "-framework AudioToolbox"
        "-framework CoreFoundation"
    )
    
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64")
        target_link_directories(violator PRIVATE /opt/homebrew/lib)
    else()
        target_link_directories(violator PRIVATE /usr/local/lib)
    endif()
endif()

target_link_directories(violator PRIVATE
    ${HACKRF_LIBRARY_DIRS}
    ${FFTW3F_LIBRARY_DIRS}
)

target_compile_options(violator PRIVATE
    -Wall
    -Wextra
    -Wpedantic
    -Wno-strict-prototypes
)

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(violator PRIVATE -O3 -ffast-math)
endif()

install(TARGETS violator RUNTIME DESTINATION bin)

message(STATUS "")
message(STATUS "=== HackRF Waterfall Configuration ===")
message(STATUS "Build Type:        ${CMAKE_BUILD_TYPE}")
message(STATUS "System:            ${CMAKE_SYSTEM_NAME} ${CMAKE_SYSTEM_PROCESSOR}")
message(STATUS "HackRF:            ${HACKRF_FOUND}")
message(STATUS "FFTW3F:            ${FFTW3F_FOUND}")
message(STATUS "OpenGL:            ${OPENGL_FOUND}")
message(STATUS "=======================================")
message(STATUS "")
