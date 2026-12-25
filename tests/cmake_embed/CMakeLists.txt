# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 Susi Lehtola
#
# Embeds libwignernj with add_subdirectory() in a parent project whose
# option, cache-variable, and target names would clash with libwignernj's
# if those were not prefixed.  Configure with
# -DWIGNERNJ_BUILD_TESTS=ON -DWIGNERNJ_BUILD_EXAMPLES=ON
# -DWIGNERNJ_BUILD_CXX_TESTS=ON to check the test and example targets too.
cmake_minimum_required(VERSION 3.16)
project(wignernj_embed_test LANGUAGES C)
enable_testing()

option(BUILD_TESTS    "The parent's own option" ON)
option(BUILD_EXAMPLES "The parent's own option" ON)
option(BUILD_PYTHON   "The parent's own option" OFF)

# Lookups that libwignernj must neither use nor overwrite.
foreach(_lib MPFR GMP FLINT)
    set(${_lib}_LIB "/nonexistent/${_lib}" CACHE FILEPATH "The parent's own entry")
    set(${_lib}_INC "/nonexistent/${_lib}" CACHE PATH     "The parent's own entry")
endforeach()

foreach(_target test_3j test_cpp example_c)
    add_custom_target(${_target})
endforeach()

# Global settings that must come back unchanged, set or not.
set(_globals CMAKE_BUILD_TYPE BUILD_SHARED_LIBS)
foreach(_var IN LISTS _globals)
    set(_before_${_var} "${${_var}}")
endforeach()

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../.. libwignernj)

foreach(_var IN LISTS _globals)
    if(NOT "${${_var}}" STREQUAL "${_before_${_var}}")
        message(FATAL_ERROR "libwignernj changed ${_var} from "
            "\"${_before_${_var}}\" to \"${${_var}}\"")
    endif()
endforeach()
if(TARGET wignernj_f03 AND NOT TARGET wignernj::wignernj_f03)
    message(FATAL_ERROR "wignernj::wignernj_f03 is missing")
endif()

foreach(_lib MPFR GMP FLINT)
    if(NOT "${${_lib}_LIB}" STREQUAL "/nonexistent/${_lib}")
        message(FATAL_ERROR "libwignernj overwrote ${_lib}_LIB")
    endif()
endforeach()

add_executable(embed_consumer ../cmake_downstream/test_c.c)
target_link_libraries(embed_consumer PRIVATE wignernj::wignernj)
if(NOT WIN32)
    target_link_libraries(embed_consumer PRIVATE m)
endif()
add_test(NAME embed_consumer COMMAND embed_consumer)
