# This file is included by DuckDB's build system. It specifies which extension to load
set(EXTENSION_VERSION "v2.1.0")
# Astro Extension - Astronomical calculations and coordinate transformations
duckdb_extension_load(astro
    SOURCE_DIR ${CMAKE_CURRENT_LIST_DIR}
    INCLUDE_DIR ${CMAKE_CURRENT_LIST_DIR}/src/include
    SOURCES ${CMAKE_CURRENT_LIST_DIR}/src/astro.cpp
          ${CMAKE_CURRENT_LIST_DIR}/src/fits_read.cpp
          ${CMAKE_CURRENT_LIST_DIR}/src/flrw.cpp
)

# Any extra extensions that should be built
# e.g.: duckdb_extension_load(json)