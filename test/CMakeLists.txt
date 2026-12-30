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

set(KIT visilibTest)

# ${KIT}CxxTests.cpp

set(Tests
    ./src/test_full.cpp
    ./src/test_math.cpp
    ./src/test_visibility.cpp
    ./src/test_solvers.cpp
    ./src/test_shadow.cpp
    ./src/test_image.cpp
    ./src/test_scene.cpp
    ./src/test_lazy.cpp
    ./src/test_soft_shadow_volume.cpp
    ./src/test_assets.cpp
    ./src/test_image_file.cpp
    ./src/test_trace_log.cpp
    ./src/test_monster_case.cpp
    ./src/test_gltf_reader.cpp
    ./src/test_helper_mesh.cpp
    ./src/test_camera.cpp
    ../demo/demo_helper.cpp
    ../demo/demo_occluders_scene.cpp
    ../demo/demo_scene_cameras.cpp
    ../demo/demo_image_file.cpp
    ../demo/demo_gltf_reader.cpp
    ../demo/demo_asset_generator.cpp
    ../demo/demo_scene_receivers.cpp
    ../demo/demo_bake_file.cpp
    ../demo/demo_scene_baker.cpp
    ../demo/demo_ray_caster.cpp
    ../demo/demo_raytracer.cpp
    ../demo/demo_scene_setup.cpp
    ../demo/demo_monster_case.cpp
)

if (USE_CDDLIB)
  list(APPEND Tests ./src/cddlib_polyhedron.cpp)
  # its rational version, chosen by a macro of its headers
  set_source_files_properties(./src/cddlib_polyhedron.cpp PROPERTIES COMPILE_DEFINITIONS GMPRATIONAL)
endif()

include_directories( ../visilib/ )

add_definitions(-DTEST_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/test_cases")
add_definitions(-DDEMO_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../demo/data")

add_executable(visilibTest ${Tests})

# before the libraries it uses: the order counts for a static library
target_link_libraries(visilibTest ${VISILIB_LIB_NAME} ${LIBS})
find_package(Threads REQUIRED)
target_link_libraries(visilibTest Threads::Threads)

if (USE_MPFI)
  target_link_libraries (visilibTest ${MPFI_LIBRARY})
endif()

if (USE_MPFR)
  target_link_libraries (visilibTest mpfr)
endif()

if (USE_CDDLIB)
  target_compile_definitions (visilibTest PRIVATE ENABLE_CDDLIB)
  target_include_directories (visilibTest PRIVATE ${CDDLIB_INCLUDE_DIR})
  target_link_libraries (visilibTest ${CDDLIB_GMP_LIBRARY})
endif()

if (USE_GMP)
  target_link_libraries (visilibTest gmp)
endif()
#add_test(NAME stc_test_math COMMAND ${KIT}CxxTests stc_test_math})
add_test(NAME visilibTest COMMAND visilibTest)

# visilibTest is a single binary running the whole suite (see src/test_full.cpp):
# there is no per file executable, so no per file ADD_TEST is registered here.
# Run a subset by restricting the case tables in the test sources, and use
# CTest's -R visilibTest to select the suite.
