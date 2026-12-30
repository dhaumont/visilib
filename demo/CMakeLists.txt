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

set(Src
   demo_debug_visualisation_gl.h
   demo_debug_visualisation_gl.cpp
   demo_helper.h
   demo_helper.cpp
   demo_occluders_scene.h
   demo_occluders_scene.cpp
   demo_scene_cameras.h
   demo_scene_cameras.cpp
   demo_image_file.h
   demo_image_file.cpp
   demo_gltf_reader.h
   demo_gltf_reader.cpp
   demo_main.cpp
   demo_ray_caster.h
   demo_ray_caster.cpp
   demo_raytracer.h
   demo_raytracer.cpp
   demo_scene_receivers.h
   demo_scene_receivers.cpp
   demo_bake_file.h
   demo_bake_file.cpp
   demo_scene_baker.h
   demo_scene_baker.cpp
   demo_scene_setup.h
   demo_scene_setup.cpp
   demo_monster_case.h
   demo_monster_case.cpp
   demo_viewer_glut.h
   demo_camera.h
   demo_file_browser.h
   demo_file_browser.cpp

   external/imgui/imgui_demo.cpp
   external/imgui/imgui.cpp
   external/imgui/misc/cpp/imgui_stdlib.cpp
   external/imgui/imgui_tables.cpp
   external/imgui/backends/imgui_impl_null.cpp
   external/imgui/backends/imgui_impl_opengl2.cpp
   external/imgui/backends/imgui_impl_glut.cpp
   external/imgui/imgui_draw.cpp
   external/imgui/imgui_widgets.cpp
   )

# The demo stores the test cases the interface writes into this folder, and reads them
# back from it. It is passed as a macro because the demo is usually started from a scratch
# directory rather than from the repository.
set(TEST_CASES_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../test/test_cases)
file(MAKE_DIRECTORY ${TEST_CASES_DIR})
add_definitions(-DTEST_CASES_DIR="${TEST_CASES_DIR}")
add_definitions(-DDEMO_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

include_directories( external/freeglut/include/ )
include_directories( ../visilib/ )
include_directories( external/imgui )

add_executable( ${VISILIB_DEMO_NAME}  ${Src})
# before the libraries it uses: the order counts for a static library
target_link_libraries(${VISILIB_DEMO_NAME} ${VISILIB_LIB_NAME} ${LIBS} )
find_package(Threads REQUIRED)
target_link_libraries(${VISILIB_DEMO_NAME} Threads::Threads)

if (USE_MPFI)
  target_link_libraries (${VISILIB_DEMO_NAME} ${MPFI_LIBRARY})
endif()

if (USE_MPFR)
  target_link_libraries (${VISILIB_DEMO_NAME} mpfr)
endif()

if (USE_GMP)
  target_link_libraries (${VISILIB_DEMO_NAME} gmp)
endif()
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")
set(CMAKE_C_FLAGS_DEBUG "-g -O0")

target_compile_options(${VISILIB_DEMO_NAME} PRIVATE -g -rdynamic -fno-omit-frame-pointer)

