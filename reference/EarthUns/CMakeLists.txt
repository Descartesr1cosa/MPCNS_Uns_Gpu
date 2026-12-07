# Single-fluid ideal MHD. No Hall, chemistry or PETSc dependency.
add_library(earth_core STATIC driver/EarthSolver.cpp io/Restart.cpp)
uns_target_defaults(earth_core)
target_include_directories(earth_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(earth_core PUBLIC mhd_common)
add_executable(EarthUns main.cpp)
uns_target_defaults(EarthUns)
target_link_libraries(EarthUns PRIVATE earth_core)
if(UNS_BUILD_TESTS)
  add_executable(test_earth_nonconformal_positivity tests/test_earth_nonconformal_positivity.cpp)
  uns_target_defaults(test_earth_nonconformal_positivity)
  target_include_directories(test_earth_nonconformal_positivity PRIVATE ${PROJECT_SOURCE_DIR}/tests)
  target_link_libraries(test_earth_nonconformal_positivity PRIVATE earth_core uns_partition uns_generate uns_refine)
  foreach(n 1 2)
    add_test(NAME test_earth_nonconformal_positivity_np${n}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${n}
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_earth_nonconformal_positivity> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(test_earth_nonconformal_positivity_np${n} PROPERTIES PROCESSORS ${n} TIMEOUT 120 RUN_SERIAL TRUE)
  endforeach()
  add_executable(test_earth_restart tests/test_restart.cpp)
  uns_target_defaults(test_earth_restart)
  target_include_directories(test_earth_restart PRIVATE ${PROJECT_SOURCE_DIR}/tests)
  target_link_libraries(test_earth_restart PRIVATE earth_core earth_checkpoint_transfer uns_partition uns_generate)
  add_executable(test_earth tests/test_earth.cpp)
  uns_target_defaults(test_earth)
  target_include_directories(test_earth PRIVATE ${PROJECT_SOURCE_DIR}/tests)
  target_link_libraries(test_earth PRIVATE earth_core uns_partition uns_generate uns_refine)
  foreach(n 1 2)
    add_test(NAME test_earth_restart_np${n}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${n}
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_earth_restart> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(test_earth_restart_np${n} PROPERTIES PROCESSORS ${n} TIMEOUT 120 RUN_SERIAL TRUE)
    add_test(NAME test_earth_np${n}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${n}
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_earth> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(test_earth_np${n} PROPERTIES PROCESSORS ${n} TIMEOUT 120 RUN_SERIAL TRUE)
    add_test(NAME test_earth_startup_np${n}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${n}
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_earth> --startup ${MPIEXEC_POSTFLAGS})
    set_tests_properties(test_earth_startup_np${n} PROPERTIES PROCESSORS ${n} TIMEOUT 120 RUN_SERIAL TRUE)
  endforeach()
endif()
