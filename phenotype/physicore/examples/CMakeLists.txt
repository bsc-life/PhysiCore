set(ALL_EXAMPLES connector)

get_target_property(HAS_CUDA reactions-diffusion::biofvm INTERFACE_HAS_CUDA)
if(HAS_CUDA)
  enable_language(CUDA)
endif()

foreach(example ${ALL_EXAMPLES})
  add_executable(physicore.${example} ${example}.cpp)

  target_link_libraries(
    physicore.${example} PRIVATE mechanics::physicell
                                 reactions-diffusion::biofvm)
endforeach()
