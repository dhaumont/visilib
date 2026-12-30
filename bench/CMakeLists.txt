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

# The benchmark program (see scripts/benchmark.py): the bakes and the images of the scene rendering mode of the demo, without
# its window. GLU stays, for the view rays of the ray tracer.
set(Src
   bench_main.cpp
   ../demo/demo_helper.cpp
   ../demo/demo_occluders_scene.cpp
   ../demo/demo_scene_cameras.cpp
   ../demo/demo_image_file.cpp
   ../demo/demo_gltf_reader.cpp
   ../demo/demo_ray_caster.cpp
   ../demo/demo_raytracer.cpp
   ../demo/demo_scene_receivers.cpp
   ../demo/demo_bake_file.cpp
   ../demo/demo_scene_baker.cpp
   ../demo/demo_scene_setup.cpp
   )

add_definitions(-DTEST_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../test/test_cases")
add_definitions(-DDEMO_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../demo/data")

include_directories( ../visilib/ )

add_executable(visilibBench ${Src})
# before the libraries it uses: the order counts for a static library
target_link_libraries(visilibBench ${VISILIB_LIB_NAME} ${LIBS})
find_package(Threads REQUIRED)
target_link_libraries(visilibBench Threads::Threads)

if (USE_MPFI)
  target_link_libraries (visilibBench ${MPFI_LIBRARY})
endif()

if (USE_MPFR)
  target_link_libraries (visilibBench mpfr)
endif()

if (USE_GMP)
  target_link_libraries (visilibBench gmp)
endif()
