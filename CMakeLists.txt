cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

add_definitions(-fpic -fvisibility=hidden)

SET(SCIGRID_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dec_scigrid.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_draw.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_nc3.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_select.c
        ${CMAKE_CURRENT_SOURCE_DIR}/sci_picture.c
)

SET(SCIGRID_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(scigrid
        "${SCIGRID_SRC}"
        ""
        []
        ""
        "${SCIGRID_INC}"
        ""
        "1")
