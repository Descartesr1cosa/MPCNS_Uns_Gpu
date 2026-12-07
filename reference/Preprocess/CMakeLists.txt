# mpcns_pre : generic cell-complex generation / partitioning tool
# Earth checkpoint remapping is serial and has no MPI/solver dependency.
add_library(earth_checkpoint_transfer STATIC ../EarthUns/io/RefineCheckpoint.cpp)
uns_target_defaults(earth_checkpoint_transfer)
target_link_libraries(earth_checkpoint_transfer PUBLIC uns_refine uns_io)
add_executable(mpcns_pre main.cpp Pipeline.cpp)
uns_target_defaults(mpcns_pre)
target_link_libraries(mpcns_pre PRIVATE earth_checkpoint_transfer uns_refine uns_io uns_partition uns_parallel uns_generate uns_geometry uns_complex uns_core)
