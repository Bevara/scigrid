cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

# Hidden symbols: the HDF5 library and the stand-ins of sci_stubs.c are for this
# module only, not for the others of the page.
add_definitions(-fpic -fvisibility=hidden)

SET(SCIGRID_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dec_scigrid.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_grid.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_nc3.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_hdf5.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_stubs.c
)

# HDF5, read-only use, and libaec for its szip compression. zlib is
# emscripten's.
SET(SCIGRID_LIBS
        ${CMAKE_CURRENT_SOURCE_DIR}/lib/libhdf5.a
        ${CMAKE_CURRENT_SOURCE_DIR}/lib/libaec.a
)

SET(SCIGRID_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/include/hdf5
)

# It defines functions the compiler knows, some by calling one another.
set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/sci_stubs.c PROPERTIES
        COMPILE_OPTIONS "-fno-builtin")

add_filter(scigrid
        "${SCIGRID_SRC}"
        "${SCIGRID_LIBS}"
        []
        ""
        "${SCIGRID_INC}"
        "-s USE_ZLIB=1 -lz"
        "1")
