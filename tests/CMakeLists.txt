
file(GLOB_RECURSE TEST_SOURCES "*.cpp")
# add_library(${SKLIB_LIB} ${SKLIB_SOURCES})
add_executable(sklib-tests ${TEST_SOURCES})

target_link_libraries(sklib-tests PUBLIC gtest gtest_main zlib kseqpp pthread sklib)

# Inject the absolute path to the fixtures so the suite finds tests/data from any working directory
# (used via test_data() in tests/km/test_data.hpp), instead of a build-dir-relative "../tests/data".
target_compile_definitions(sklib-tests PRIVATE SKLIB_TEST_DATA_DIR="${CMAKE_SOURCE_DIR}/tests/data")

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

add_test(
    NAME sskm:cli
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/cli.sh $<TARGET_FILE:sskm>
)

# TODO: Why this is not working ?
# set_property(
#   TEST sklib:all
#   PROPERTY ENVIRONMENT "SKLIB_TEST_DATA=${CMAKE_SOURCE_DIR}/tests/data"
# )


file(GLOB TEST_SCRIPTS "${CMAKE_SOURCE_DIR}/tests/*.sh")

foreach(script ${TEST_SCRIPTS})
    configure_file(${script} ${CMAKE_BINARY_DIR} COPYONLY)
endforeach()
