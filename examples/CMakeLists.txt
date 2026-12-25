# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 Susi Lehtola
#
# Build language-binding examples and register them as ctest tests.
# Each `all_symbols.{c,cpp,f90,py}` exercises every public symbol family
# in libwignernj (wigner3j/6j/9j, clebsch_gordan, racah_w, fano_x, gaunt,
# gaunt_real, real_ylm_in_complex_ylm) and exits non-zero on any tolerance
# violation.  The `real_basis_lz.*` examples are focused demos of the
# real-basis l_z construction via the real/complex Y_lm change of basis.

if(WIN32)
    set(LIBM_LINK)
else()
    set(LIBM_LINK m)
endif()

# ── C examples ───────────────────────────────────────────────────────────
# Targets are global across a CMake project, so they carry a wignernj_
# prefix; the binaries and the ctest tests keep the short names.
add_executable(wignernj_example_c c/all_symbols.c)
set_target_properties(wignernj_example_c PROPERTIES OUTPUT_NAME example_c)
target_link_libraries(wignernj_example_c PRIVATE wignernj ${LIBM_LINK})
target_include_directories(wignernj_example_c PRIVATE
    ${PROJECT_SOURCE_DIR}/include)
add_test(NAME example_c COMMAND wignernj_example_c)

# Real-basis l_z built from the real <-> complex change of basis.
add_executable(wignernj_example_real_basis_lz c/real_basis_lz.c)
set_target_properties(wignernj_example_real_basis_lz PROPERTIES OUTPUT_NAME example_real_basis_lz)
target_link_libraries(wignernj_example_real_basis_lz PRIVATE wignernj ${LIBM_LINK})
target_include_directories(wignernj_example_real_basis_lz PRIVATE
    ${PROJECT_SOURCE_DIR}/include)
add_test(NAME example_real_basis_lz COMMAND wignernj_example_real_basis_lz)

# __float128 / libquadmath demo (requires WIGNERNJ_BUILD_QUADMATH=ON).
if(WIGNERNJ_BUILD_QUADMATH)
    add_executable(wignernj_example_quadmath_c c/quadmath.c)
    set_target_properties(wignernj_example_quadmath_c PROPERTIES OUTPUT_NAME example_quadmath_c)
    target_link_libraries(wignernj_example_quadmath_c PRIVATE wignernj ${LIBM_LINK})
    target_include_directories(wignernj_example_quadmath_c PRIVATE
        ${PROJECT_SOURCE_DIR}/include)
    add_test(NAME example_quadmath_c COMMAND wignernj_example_quadmath_c)
endif()

# ── C++ example ──────────────────────────────────────────────────────────
# Enable CXX if it isn't already.  tests/CMakeLists.txt enables it under
# WIGNERNJ_BUILD_CXX_TESTS only when an actual CXX compiler is present, so we
# repeat the same probe here -- WIGNERNJ_BUILD_EXAMPLES=ON without WIGNERNJ_BUILD_TESTS is
# a valid configuration on machines that only have a C compiler.
if(WIGNERNJ_BUILD_CXX_TESTS)
    include(CheckLanguage)
    check_language(CXX)
    if(CMAKE_CXX_COMPILER)
        # enable_language is idempotent; tests/CMakeLists.txt may have
        # called it already (when WIGNERNJ_BUILD_TESTS is also on), in which case
        # this is a no-op.  Calling it unconditionally is safer than
        # querying ENABLED_LANGUAGES, which has been observed to lag
        # the actual state when subdirectories run in some orders.
        enable_language(CXX)
        add_executable(wignernj_example_cpp cpp/all_symbols.cpp)
        set_target_properties(wignernj_example_cpp PROPERTIES OUTPUT_NAME example_cpp)
        set_target_properties(wignernj_example_cpp PROPERTIES
            CXX_STANDARD          11
            CXX_STANDARD_REQUIRED ON
            CXX_EXTENSIONS        OFF)
        target_link_libraries(wignernj_example_cpp PRIVATE wignernj ${LIBM_LINK})
        target_include_directories(wignernj_example_cpp PRIVATE
            ${PROJECT_SOURCE_DIR}/include)
        add_test(NAME example_cpp COMMAND wignernj_example_cpp)

        # Real-basis l_z C++ parallel.
        add_executable(wignernj_example_real_basis_lz_cpp cpp/real_basis_lz.cpp)
        set_target_properties(wignernj_example_real_basis_lz_cpp PROPERTIES OUTPUT_NAME example_real_basis_lz_cpp)
        set_target_properties(wignernj_example_real_basis_lz_cpp PROPERTIES
            CXX_STANDARD          11
            CXX_STANDARD_REQUIRED ON
            CXX_EXTENSIONS        OFF)
        target_link_libraries(wignernj_example_real_basis_lz_cpp
            PRIVATE wignernj ${LIBM_LINK})
        target_include_directories(wignernj_example_real_basis_lz_cpp PRIVATE
            ${PROJECT_SOURCE_DIR}/include)
        add_test(NAME example_real_basis_lz_cpp
            COMMAND wignernj_example_real_basis_lz_cpp)

        # __float128 / libquadmath C++ demo (requires WIGNERNJ_BUILD_QUADMATH=ON).
        # CXX_EXTENSIONS stays ON here: __float128 itself is a GCC
        # extension, and <quadmath.h> macros (FLT128_EPSILON, ...) expand
        # to `Q`-suffixed literals that strict -std=c++11 rejects.
        if(WIGNERNJ_BUILD_QUADMATH)
            add_executable(wignernj_example_quadmath_cpp cpp/quadmath.cpp)
            set_target_properties(wignernj_example_quadmath_cpp PROPERTIES OUTPUT_NAME example_quadmath_cpp)
            set_target_properties(wignernj_example_quadmath_cpp PROPERTIES
                CXX_STANDARD          11
                CXX_STANDARD_REQUIRED ON
                CXX_EXTENSIONS        ON)
            target_link_libraries(wignernj_example_quadmath_cpp
                PRIVATE wignernj ${LIBM_LINK})
            target_include_directories(wignernj_example_quadmath_cpp PRIVATE
                ${PROJECT_SOURCE_DIR}/include)
            add_test(NAME example_quadmath_cpp COMMAND wignernj_example_quadmath_cpp)
        endif()
    else()
        message(STATUS "C++ compiler not found -- skipping example_cpp")
    endif()
endif()

# ── Fortran example ──────────────────────────────────────────────────────
# WIGNERNJ_BUILD_FORTRAN defaults to ON even without a Fortran compiler,
# so test for the library target as well.
if(WIGNERNJ_BUILD_FORTRAN AND TARGET wignernj_f03)
    add_executable(wignernj_example_fortran fortran/all_symbols.f90)
    set_target_properties(wignernj_example_fortran PROPERTIES OUTPUT_NAME example_fortran)
    target_link_libraries(wignernj_example_fortran
        PRIVATE wignernj_f03 wignernj ${LIBM_LINK})
    add_test(NAME example_fortran COMMAND wignernj_example_fortran)

    # Real-basis l_z Fortran parallel.
    add_executable(wignernj_example_real_basis_lz_fortran fortran/real_basis_lz.f90)
    set_target_properties(wignernj_example_real_basis_lz_fortran PROPERTIES OUTPUT_NAME example_real_basis_lz_fortran)
    target_link_libraries(wignernj_example_real_basis_lz_fortran
        PRIVATE wignernj_f03 wignernj ${LIBM_LINK})
    add_test(NAME example_real_basis_lz_fortran
        COMMAND wignernj_example_real_basis_lz_fortran)

    # __float128 / libquadmath Fortran demo (requires WIGNERNJ_BUILD_QUADMATH=ON).
    # The .F90 source preprocesses on WIGNERNJ_HAVE_QUADMATH so a build
    # without the macro compiles to a no-op program instead of failing.
    if(WIGNERNJ_BUILD_QUADMATH)
        add_executable(wignernj_example_quadmath_fortran fortran/quadmath.F90)
        set_target_properties(wignernj_example_quadmath_fortran PROPERTIES OUTPUT_NAME example_quadmath_fortran)
        target_link_libraries(wignernj_example_quadmath_fortran
            PRIVATE wignernj_f03 wignernj ${LIBM_LINK})
        target_compile_definitions(wignernj_example_quadmath_fortran
            PRIVATE WIGNERNJ_HAVE_QUADMATH)
        add_test(NAME example_quadmath_fortran
            COMMAND wignernj_example_quadmath_fortran)
    endif()
endif()

# ── Python example ───────────────────────────────────────────────────────
# Run only when the Python extension is built in-tree (WIGNERNJ_BUILD_PYTHON=ON);
# point PYTHONPATH at the build directory so `import wignernj` finds
# the freshly compiled _wignernj module without needing an editable
# install.  When WIGNERNJ_BUILD_PYTHON is off the Python example still ships in
# the source tree but is not exercised by ctest.
if(WIGNERNJ_BUILD_PYTHON AND TARGET _wignernj)
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME example_python
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/python/all_symbols.py)
        # The top-level CMakeLists.txt puts both the compiled extension
        # and a copy of __init__.py in <build>/wignernj, so the build
        # directory is the only path `import wignernj` needs.
        set_tests_properties(example_python PROPERTIES
            ENVIRONMENT "PYTHONPATH=${PROJECT_BINARY_DIR}")

        # Real-basis l_z Python parallel.
        add_test(NAME example_real_basis_lz_python
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/python/real_basis_lz.py)
        set_tests_properties(example_real_basis_lz_python PROPERTIES
            ENVIRONMENT "PYTHONPATH=${PROJECT_BINARY_DIR}")
    endif()
endif()
