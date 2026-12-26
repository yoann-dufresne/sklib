# Smallest project that uses sklib as a subdirectory (built by the test sklib:subproject).
cmake_minimum_required(VERSION 3.22)
project(consumer LANGUAGES C CXX)

add_subdirectory(${SKLIB_DIR} sklib)

add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE sklib::sklib)
