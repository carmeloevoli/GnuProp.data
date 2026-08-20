# A standalone project, deliberately knowing nothing about the GnuProp.data
# source tree: it finds the installed package the way BRAVE or GnuProp would.
cmake_minimum_required(VERSION 3.16)
project(gnuprop_consumer LANGUAGES CXX)

find_package(GnuPropData REQUIRED)

add_executable(gnuprop_consumer main.cpp)
target_link_libraries(gnuprop_consumer PRIVATE GnuProp::data)
