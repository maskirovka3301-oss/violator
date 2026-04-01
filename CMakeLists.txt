cmake_minimum_required(VERSION 3.10)
project(violator C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Find required packages
find_package(PkgConfig REQUIRED)

# Find HackRF
pkg_check_modules(HACKRF REQUIRED libhackrf)

# Find FFTW3 (float version)
pkg_check_modules(FFTW3F REQUIRED fftw3f)

# Find OpenGL
find_package(OpenGL REQUIRED)

# macOS specific GLUT handling
if(APPLE)
    # Try pkg-config first
    pkg_check_modules(GLUT QUIET freeglut)
    
    if(GLUT_FOUND)
        message(STATUS "Found freeglut via pkg-config")
    else()
        # Manually specify paths for Apple Silicon
        message(STATUS "Searching for freeglut manually...")
        
        find_path(GLUT_INCLUDE_DIR 
            NAMES GL/glut.h
            PATHS 
                /opt/homebrew/include
                /opt/homebrew/Cellar/freeglut/*/include
                /usr/local/include
                /usr/local/Cellar/freeglut/*/include
        )
        
        find_library(GLUT_LIBRARY 
            NAMES glut freeglut
            PATHS 
                /opt/homebrew/lib
                /opt/homebrew/Cellar/freeglut/*/lib
                /usr/local/lib
                /usr/local/Cellar/freeglut/*/lib
        )
        
        if(GLUT_INCLUDE_DIR AND GLUT_LIBRARY)
            set(GLUT_FOUND TRUE)
            set(GLUT_LIBRARIES ${GLUT_LIBRARY})
            message(STATUS "Found GLUT: ${GLUT_LIBRARY}")
        else()
            message(FATAL_ERROR "Could not find GLUT headers or library")
        endif()
    endif()
else()
    # Linux
    find_package(GLUT REQUIRED)
endif()

# Include directories
include_directories(
    ${CMAKE_SOURCE_DIR}/include
    ${HACKRF_INCLUDE_DIRS}
    ${FFTW3F_INCLUDE_DIRS}
    ${OPENGL_INCLUDE_DIR}
)

# Add GLUT include if found
if(GLUT_INCLUDE_DIR)
    include_directories(${GLUT_INCLUDE_DIR})
    message(STATUS "GLUT Include Dir: ${GLUT_INCLUDE_DIR}")
endif()

# Source files
set(SOURCES
    src/main.c
)

# Create executable
add_executable(violator ${SOURCES})

# Link libraries
target_link_libraries(violator
    ${HACKRF_LIBRARIES}
    ${FFTW3F_LIBRARIES}
    ${OPENGL_LIBRARIES}
)

# Add GLUT library
if(GLUT_LIBRARIES)
    target_link_libraries(violator ${GLUT_LIBRARIES})
endif()

# Link directories
target_link_directories(violator PRIVATE
    ${HACKRF_LIBRARY_DIRS}
    ${FFTW3F_LIBRARY_DIRS}
    /opt/homebrew/lib
    /usr/local/lib
)

# macOS specific frameworks
if(APPLE)
    target_link_libraries(violator
        "-framework OpenGL"
    )
endif()

# Compiler flags
target_compile_options(violator PRIVATE
    -Wall
    -Wextra
    -O2
)

# Install target
install(TARGETS violator DESTINATION bin)
