target_sources(mrcpp-tests PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/band_width.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/bounding_box.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/function_tree.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/function_tree_constructors.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/mw_tree.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/node_box.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/node_index.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/tree_compact_io.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/tree_io.cpp
    )

add_Catch_test(NAME band_width                 LABELS "band_width;short")
add_Catch_test(NAME bounding_box               LABELS "bounding_box;short")
add_Catch_test(NAME function_tree              LABELS "function_tree;short")
add_Catch_test(NAME mw_tree                    LABELS "mw_tree;short")
add_Catch_test(NAME node_box                   LABELS "node_box;short")
add_Catch_test(NAME node_index                 LABELS "node_index;short")
add_Catch_test(NAME tree_io                    LABELS "tree_io;short")
add_Catch_test(NAME function_tree_constructors LABELS "function_tree_constructors;short")
add_Catch_test(NAME tree_compact_io            LABELS "tree_compact_io;short")

set(_compact_abort_truncated "compact_abort_truncated.cmp: truncated")
set(_compact_abort_order "order 5, expected 7")
set(_compact_abort_type "type tag 0, expected 1")
# Hidden cases that must end in MSG_ABORT (see tests/expect_abort.cmake)
foreach(_case truncated order type)
  add_test(NAME tree_compact_io_abort_${_case}
    COMMAND ${CMAKE_COMMAND} "-DEXPECTED=${_compact_abort_${_case}}" -DCLEANUP=compact_abort_${_case}.cmp
            -P ${PROJECT_SOURCE_DIR}/tests/expect_abort.cmake --
            ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR}/mrcpp-tests "[.compact_abort_${_case}]"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(tree_compact_io_abort_${_case} PROPERTIES LABELS "tree_compact_io;short")
endforeach()
