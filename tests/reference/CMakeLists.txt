cmake_minimum_required(VERSION 3.18...4.4)
project(strip_packing_repro LANGUAGES CXX)

find_package(Python 3.12 COMPONENTS Interpreter Development.Module REQUIRED)
execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_VARIABLE nanobind_ROOT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)
find_package(nanobind CONFIG REQUIRED)

foreach(kernel IN ITEMS polygon raster)
    nanobind_add_module(_${kernel} NB_STATIC cpp/${kernel}.cpp)
    target_compile_features(_${kernel} PRIVATE cxx_std_17)
    if(MSVC)
        target_compile_options(_${kernel} PRIVATE /O2 /W4)
    else()
        target_compile_options(_${kernel} PRIVATE -O3 -Wall -Wextra)
    endif()
    install(TARGETS _${kernel} LIBRARY DESTINATION strip_packing)
endforeach()
