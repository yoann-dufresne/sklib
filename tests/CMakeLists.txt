
file(GLOB_RECURSE TEST_SOURCES "*.cpp")
list(FILTER TEST_SOURCES EXCLUDE REGEX "/subproject/") # a separate project, see sklib:subproject below
# add_library(${SKLIB_LIB} ${SKLIB_SOURCES})
add_executable(sklib-tests ${TEST_SOURCES})

target_link_libraries(sklib-tests PUBLIC gtest gtest_main zlib kseqpp pthread sklib)

# Inject the absolute path to the fixtures so the suite finds tests/data from any working directory
# (used via test_data() in tests/km/test_data.hpp), instead of a build-dir-relative "../tests/data".
target_compile_definitions(sklib-tests PRIVATE SKLIB_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data")

if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9.0.0)
    target_link_libraries(sklib-tests PUBLIC stdc++fs)
endif()

# Release only: sklib carries INTERPROCEDURAL_OPTIMIZATION_RELEASE, so libsk.a is an LTO-bitcode
# archive in Release and must be linked through the LTO plugin — i.e. its consumers need IPO too,
# or the link fails with "file format not recognized". Match it here. Debug stays LTO-free.
if (ipo_supported)
  set_property(TARGET sklib-tests PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
endif()


add_test(
    NAME sklib:all
    COMMAND sklib-tests
)

if (WITH_APP)
  add_test(
      NAME sskm:cli
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/cli.sh $<TARGET_FILE:sskm>
  )
endif()

# A project that uses sklib through add_subdirectory must configure, build and run.
include(FetchContent)
FetchContent_GetProperties(zlib) # zlib_SOURCE_DIR: reuse the sources already downloaded
add_test(
    NAME sklib:subproject
    COMMAND ${CMAKE_CTEST_COMMAND}
        --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/subproject ${PROJECT_BINARY_DIR}/subproject
        --build-generator ${CMAKE_GENERATOR}
        --build-options
            -DSKLIB_DIR=${PROJECT_SOURCE_DIR}
            -DCMAKE_BUILD_TYPE=Release
            -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
            -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
            -DGIT_SUBMODULE=OFF
            -DFETCHCONTENT_SOURCE_DIR_ZLIB=${zlib_SOURCE_DIR}
        --test-command consumer ${PROJECT_SOURCE_DIR}/tests/data/fasta1.fa
)

# TODO: Why this is not working ?
# set_property(
#   TEST sklib:all
#   PROPERTY ENVIRONMENT "SKLIB_TEST_DATA=${CMAKE_SOURCE_DIR}/tests/data"
# )


file(GLOB TEST_SCRIPTS "${PROJECT_SOURCE_DIR}/tests/*.sh")

foreach(script ${TEST_SCRIPTS})
    configure_file(${script} ${PROJECT_BINARY_DIR} COPYONLY)
endforeach()
