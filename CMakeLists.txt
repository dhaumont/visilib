# Visilib, an open source library for exact visibility computation.
# Copyright(C) 2021 by Denis Haumont
#
# This file is part of Visilib.
#
# Visilib is free software : you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Visilib is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Visilib. If not, see <http://www.gnu.org/licenses/>


# top-level CMakeLists.txt
# !! To be run from 'cmakeout' subdirectory !!

cmake_minimum_required (VERSION 3.24.2 FATAL_ERROR)

set( VISILIB_LIB_NAME "visilib" )
set( VISILIB_DEMO_NAME "visilibDemo" )

set( VERSION_MAJOR 1 )
set( VERSION_MINOR 0 )
set( VERSION_REVISION 0 )

project( ${VISILIB_LIB_NAME} )
project( ${VISILIB_DEMO_NAME} )

if(WIN32)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/modules/win64")
else()
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/modules/")
endif()

#USE_EMBREE: fast ray casts with the Intel Embree 4 library (VisibilityExactQueryConfiguration::useEmbree), when it is
#found through its CMake package (Linux: the libembree-dev package). Without it, the library is built without Embree.
option (USE_EMBREE "Fast ray casts with Intel Embree 4" ON)

#VISILIB_COMPILED_LIBRARY: compile the solver once, in the static library visilib, rather than in every file that includes
#visilib.h. OFF: the header only mode, where the library is empty and visilib.h brings the whole solver.
option (VISILIB_COMPILED_LIBRARY "Compile the solver once in the visilib library" ON)

#VISILIB_ARITHMETICS: the arithmetics the solver is compiled for, a list among VISILIB_ALL_ARITHMETICS. Each one left out
#is quicker to build; a query asking for it fails, and its tests are skipped (see
#VisibilityExactQueryConfiguration::isAvailable). DOUBLE, the default of a query, is always needed.
set (VISILIB_ALL_ARITHMETICS FLOAT DOUBLE LEDA_REAL GMP_FLOAT GMP_RATIONAL MPFR LAZY_RATIONAL LAZY_GMP_FLOAT LAZY_MPFR)
set (VISILIB_ARITHMETICS "DOUBLE;GMP_RATIONAL;LAZY_RATIONAL" CACHE STRING "The arithmetics the solver is compiled for")
foreach (arithmetic ${VISILIB_ARITHMETICS})
    if (NOT arithmetic IN_LIST VISILIB_ALL_ARITHMETICS)
        message(FATAL_ERROR "VISILIB_ARITHMETICS: unknown arithmetic ${arithmetic} (among ${VISILIB_ALL_ARITHMETICS})")
    endif()
endforeach()
if (NOT DOUBLE IN_LIST VISILIB_ARITHMETICS)
    message(FATAL_ERROR "VISILIB_ARITHMETICS: DOUBLE is missing, the default arithmetic of a query")
endif()
foreach (arithmetic ${VISILIB_ALL_ARITHMETICS})
    if (NOT arithmetic IN_LIST VISILIB_ARITHMETICS)
        add_definitions(-DVISILIB_NO_${arithmetic})
    endif()
endforeach()
message(STATUS "Arithmetics of the solver: ${VISILIB_ARITHMETICS}")

#Set USE_LEDA flag to True to enable exact arithmetic computation with LEDA library (default:false)
set (USE_LEDA True)
set (USE_GMP True)
set (USE_MPFR True)

#The lazy numbers (LAZY_RATIONAL, LAZY_GMP_FLOAT, LAZY_MPFR) keep their intervals in double only: a comparison these do not
#decide is decided by the values of the arithmetic. Set USE_MPFI to ON to add, between the two, MPFI intervals of 256 bits,
#when MPFI is found (default: OFF). The answers of LAZY_RATIONAL are the same, only its cost differs.
option (USE_MPFI "Filter the lazy numbers with MPFI intervals after the double ones" OFF)

if (USE_GMP)
   add_definitions(-DENABLE_GMP)
endif()
if (USE_MPFR)
  add_definitions(-DENABLE_MPFR)
endif()
if (USE_MPFI)
  find_path(MPFI_INCLUDE_DIR mpfi.h)
  find_library(MPFI_LIBRARY mpfi)
  if (MPFI_INCLUDE_DIR AND MPFI_LIBRARY AND USE_GMP AND USE_MPFR)
    message(STATUS "MPFI found: ${MPFI_LIBRARY}")
    include_directories(${MPFI_INCLUDE_DIR})
    add_definitions(-DENABLE_MPFI)
  else()
    message(STATUS "MPFI not found (or GMP/MPFR disabled): LAZY_RATIONAL is built without its MPFI stage")
    set (USE_MPFI False)
  endif()
endif()
#The tests only: compare the initial cells (SolverHullCddlibTest) and the splits (SolverSplitCddlibTest) with the exact ones of cddlib, which needs GMP
#(Linux: the libcdd-dev package). The library itself never uses it.
option (USE_CDDLIB "Check the initial cells and the splits against cddlib in the tests" OFF)
if (USE_CDDLIB)
  find_path(CDDLIB_INCLUDE_DIR cddlib/cdd.h)
  find_library(CDDLIB_GMP_LIBRARY cddgmp)
  if (CDDLIB_INCLUDE_DIR AND CDDLIB_GMP_LIBRARY AND USE_GMP)
    message(STATUS "cddlib found: ${CDDLIB_GMP_LIBRARY}")
  else()
    message(STATUS "cddlib not found (or GMP disabled): SolverHullCddlibTest and SolverSplitCddlibTest are skipped (Linux: install libcdd-dev)")
    set (USE_CDDLIB False)
  endif()
endif()
#Comment the following line to disable the sanity integrity checks performed during computations in debug mode (default: checks are activated)
add_definitions(-DINTEGRITY_CHECK)

#Uncomment the following line to perform full validity checks during computations in debug mode (default: checks are not activated)
#add_definitions(-DFULL_VALIDITY_CHECK)

#uncomment the following line to output log information into a debug file during computation (debug and release mode) (default: output is not activated)
#add_definitions(-DOUTPUT_DEBUG_FILE)

#GLUT library (used for the demo part only)
find_package(GLUT)
if (GLUT_FOUND)
    add_definitions(-DUSE_GLUT)
    include_directories(${GLUT_INCLUDE_DIRS})
    link_directories(${GLUT_LIBRARY_DIRS})
    add_definitions(${GLUT_DEFINITIONS})
    set (LIBS ${GLUT_LIBRARIES})
else()
    message(ERROR " GLUT not found!")
endif()

#optional usage of LEDA`` library
if (USE_LEDA)
    find_package(LEDA REQUIRED)
    if (LEDA_FOUND)
        message("Found LEDA")
        INCLUDE_DIRECTORIES(${LEDA_INCLUDE_DIR})
        set(LIBS ${LIBS} ${LEDA_LIBRARY})
        add_definitions(-DENABLE_LEDA)
        add_definitions(-DLEDA_DLL)
    else()
        message(FATAL_ERROR "LEDA not found")
    endif()

endif()

# optional usage of EMBREE library
if (USE_EMBREE)
    find_package(embree 4 CONFIG QUIET)
    if (embree_FOUND)
        message(STATUS "Embree found: ${embree_VERSION}")
        set(LIBS ${LIBS} embree)
        add_definitions(-DEMBREE)
    else()
        message(STATUS "Embree 4 not found (Linux: install libembree-dev): built without Embree")
        set (USE_EMBREE False)
    endif()
endif()

if(NOT WIN32)
    find_package(OpenGL COMPONENTS OpenGL)
    include_directories(${OpenGL_INCLUDE_DIRS})
    link_directories(${OpenGL_LIBRARY_DIRS})
    add_definitions(${OpenGL_DEFINITIONS})


    set(LIBS ${LIBS} ${OPENGL_LIBRARIES})
    if(NOT OPENGL_FOUND)
        message(ERROR " OPENGL not found!")
    endif(NOT OPENGL_FOUND)

endif(NOT WIN32)

set(CMAKE_CXX_STANDARD 17 CACHE STRING "The C++ standard to use")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

ENABLE_TESTING()


add_subdirectory(visilib)
add_subdirectory(demo)
add_subdirectory(bench)
add_subdirectory(test)

