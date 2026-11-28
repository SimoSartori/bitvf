# Checks that files of two directories are equal, byte for byte.
#
#   cmake -DFIRST=<directory> -DSECOND=<directory> -DFILES=<name>,<name>,...
#         -P compare_files.cmake

cmake_minimum_required(VERSION 3.16)

foreach (variable FIRST SECOND FILES)
  if (NOT DEFINED ${variable})
    message(FATAL_ERROR "compare_files.cmake: ${variable} is not set")
  endif()
endforeach()

string(REPLACE "," ";" names "${FILES}")
foreach (name IN LISTS names)
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${FIRST}/${name} ${SECOND}/${name}
                  RESULT_VARIABLE status OUTPUT_QUIET ERROR_QUIET)
  if (NOT status EQUAL 0)
    message(FATAL_ERROR "${name} differs between ${FIRST} and ${SECOND}, or is missing")
  endif()
endforeach()
