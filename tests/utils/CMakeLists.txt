# CompFunction calls MPI, which the test runner does not initialize
if(NOT ENABLE_MPI)
  target_sources(mrcpp-tests PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/comp_function.cpp
      ${CMAKE_CURRENT_SOURCE_DIR}/scratch.cpp
      )

  add_Catch_test(NAME comp_function LABELS "comp_function;short")

  # The scratch tests check that the per-run directories are gone (see tests/expect_cleanup.cmake)
  add_test(NAME scratch
    COMMAND ${CMAKE_COMMAND} -DPARENTS=scratch_test_shared,scratch_test_local -P ${PROJECT_SOURCE_DIR}/tests/expect_cleanup.cmake --
            ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR}/mrcpp-tests "[scratch]"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  add_test(NAME scratch_exit
    COMMAND ${CMAKE_COMMAND} -DPARENTS=scratch_test_shared,scratch_test_local -P ${PROJECT_SOURCE_DIR}/tests/expect_cleanup.cmake --
            ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR}/mrcpp-tests "[.scratch_exit]"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(scratch scratch_exit PROPERTIES LABELS "scratch;short" RESOURCE_LOCK scratch_test_dirs)
endif()
