# LunarUns : single-fluid (H+) Hall-MHD of the Moon with a resistive interior on the unstructured signed cell complex.
# Lunar-specific code only (see docs/Lunar.md); flux, CT, UCT EMF, implicit Hall/resistive solve, boundaries and IO come from Common/.
add_library(lunar_core STATIC
    physics/Conductivity.cpp
    physics/CrustalField.cpp
    physics/UpstreamWave.cpp
    driver/LunarSolver.cpp)
uns_target_defaults(lunar_core)
target_include_directories(lunar_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(lunar_core PUBLIC mhd_common)

add_executable(LunarUns main.cpp)
uns_target_defaults(LunarUns)
target_link_libraries(LunarUns PRIVATE lunar_core)

add_executable(lunar_induction_sphere tools/induction_sphere.cpp)
uns_target_defaults(lunar_induction_sphere)
target_link_libraries(lunar_induction_sphere PRIVATE lunar_core uns_partition uns_generate)

if(UNS_BUILD_TESTS)
  foreach(n 1 6)
    foreach(resolution 4 8)
      add_test(NAME test_resistive_sphere_n${resolution}_np${n}
               COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${n}
                       ${MPIEXEC_PREFLAGS} $<TARGET_FILE:lunar_induction_sphere> ${MPIEXEC_POSTFLAGS}
                       ${resolution} 22.5 1 0.2 0.002)
      set_tests_properties(test_resistive_sphere_n${resolution}_np${n} PROPERTIES PROCESSORS ${n})
    endforeach()
  endforeach()
  add_executable(test_lunar tests/test_lunar.cpp)
  uns_target_defaults(test_lunar)
  target_include_directories(test_lunar PRIVATE ${PROJECT_SOURCE_DIR}/tests)
  target_link_libraries(test_lunar PRIVATE lunar_core uns_partition uns_generate)
  foreach(n 1 4)
    add_test(NAME test_lunar_np${n}
             COMMAND ${MPIEXEC_EXECUTABLE} --allow-run-as-root --oversubscribe ${MPIEXEC_NUMPROC_FLAG} ${n} $<TARGET_FILE:test_lunar>)
  endforeach()
endif()
