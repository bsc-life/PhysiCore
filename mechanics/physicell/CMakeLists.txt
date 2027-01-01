add_library(mechanics.physicell)
add_library(mechanics::physicell ALIAS mechanics.physicell)
add_library(mechanics.physicell_internal_iface INTERFACE)
add_library(mechanics.physicell_iface INTERFACE)

include(GenerateExportHeader)
generate_export_header(
  mechanics.physicell BASE_NAME physicell EXPORT_FILE_NAME
  ${CMAKE_CURRENT_BINARY_DIR}/include/physicell/physicell_export.h)

if(${BUILD_SHARED_LIBS})
  set_target_properties(
    mechanics.physicell
    PROPERTIES CXX_VISIBILITY_PRESET hidden
               VISIBILITY_INLINES_HIDDEN ON
               POSITION_INDEPENDENT_CODE ON
               INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()

file(GLOB PUBLIC_INC "include/physicell/*.h")
target_sources(
  mechanics.physicell
  PRIVATE src/environment.cpp
          src/environment_builder.cpp
          src/config_reader.cpp
          src/mechanical_agent_data.cpp
          src/mechanical_agent.cpp
          src/vtk_serializer_base.cpp
          src/vtk_agents_serializer.cpp
          src/solver_registry.cpp
  PUBLIC
    FILE_SET
    HEADERS
    BASE_DIRS
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_BINARY_DIR}/include"
    FILES
    ${PUBLIC_INC}
    "${CMAKE_CURRENT_BINARY_DIR}/include/physicell/physicell_export.h"
    BASE_DIRS
    "${CMAKE_SOURCE_DIR}/reactions-diffusion/include"
    FILES
    ${CMAKE_SOURCE_DIR}/reactions-diffusion/include/reactions_diffusion/reactions_diffusion_interface.h
)

target_include_directories(
  mechanics.physicell_internal_iface
  INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/physicell>)

target_sources(
  mechanics.physicell_iface
  INTERFACE FILE_SET HEADERS BASE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/include"
            "${CMAKE_CURRENT_BINARY_DIR}/include")

if(NOT BUILD_SHARED_LIBS)
  target_compile_definitions(mechanics.physicell_iface
                             INTERFACE PHYSICELL_STATIC_DEFINE)
endif()

target_link_libraries(mechanics.physicell_internal_iface
                      INTERFACE common reactions-diffusion.interface)

target_link_libraries(mechanics.physicell_iface
                      INTERFACE common reactions-diffusion.interface)

find_package(pugixml CONFIG REQUIRED)

target_link_libraries(mechanics.physicell_internal_iface
                      INTERFACE pugixml::pugixml)

target_link_libraries(
  mechanics.physicell
  PRIVATE mechanics.physicell_internal_iface
  PUBLIC common)

physicore_use_vtk_writer(mechanics.physicell)

if(NOT BUILD_SHARED_LIBS)
  target_compile_definitions(mechanics.physicell PUBLIC PHYSICELL_STATIC_DEFINE)
endif()

add_subdirectory(kernels/openmp_solver)

if(PHYSICORE_BUILD_EXAMPLES AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/examples")
  add_subdirectory(examples)
endif()

if(PHYSICORE_BUILD_TESTS)
  add_subdirectory(tests)
endif()

install(
  TARGETS mechanics.physicell mechanics.physicell_internal_iface
  EXPORT PhysiCellTargets
  FILE_SET HEADERS)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/PhysiCellConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion)

configure_package_config_file(
  cmake/PhysiCellConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/PhysiCellConfig.cmake"
  INSTALL_DESTINATION lib/cmake/PhysiCell)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/PhysiCellConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/PhysiCellConfigVersion.cmake"
        DESTINATION lib/cmake/PhysiCell)

install(
  EXPORT PhysiCellTargets
  NAMESPACE PhysiCore::
  FILE PhysiCellTargets.cmake
  DESTINATION lib/cmake/PhysiCell)
