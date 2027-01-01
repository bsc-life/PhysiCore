# GridFormat is an implementation detail, so the objects are embedded in the
# libraries that use them (see physicore_use_vtk_writer). This way, nothing has
# to be installed or exported.
find_package(gridformat CONFIG REQUIRED)

add_library(common.vtk_writer OBJECT vtk_writer.cpp)
target_include_directories(common.vtk_writer PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(common.vtk_writer PUBLIC common
                      PRIVATE gridformat::gridformat)
set_target_properties(
  common.vtk_writer
  PROPERTIES CXX_VISIBILITY_PRESET hidden
             VISIBILITY_INLINES_HIDDEN ON
             POSITION_INDEPENDENT_CODE ON)

function(physicore_use_vtk_writer target)
  target_sources(${target} PRIVATE $<TARGET_OBJECTS:common.vtk_writer>)
  target_include_directories(
    ${target}
    PRIVATE
      $<TARGET_PROPERTY:common.vtk_writer,INTERFACE_INCLUDE_DIRECTORIES>)
endfunction()

if(PHYSICORE_BUILD_TESTS)
  add_library(common.vtk_reader STATIC tests/vtk_reader.cpp)
  target_include_directories(common.vtk_reader
                             PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(common.vtk_reader PUBLIC common
                        PRIVATE gridformat::gridformat)
endif()
