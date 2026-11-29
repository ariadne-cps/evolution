include(CTest)
set(UNIT_TESTS
    test_orbit_collections
    test_hybrid_set
    test_hybrid_set_interface
    test_hybrid_primitives
    test_hybrid_constraints
    test_hybrid_box_set
    test_hybrid_validated_constrained_image_header
    test_hybrid_concrete_header_boundaries
    test_scalings
    test_hybrid_time
    test_located_projection
    test_hybrid_enclosure
    test_enclosure_recorded_draw
    test_hybrid_evolver
    test_hybrid_graphics_configuration
    test_hybrid_drawing_adapters
    test_hybrid_evolution_backend
    test_hybrid_evolution_tree
    test_hybrid_step_contracts
    test_hybrid_provider_integration
    test_hybrid_simulator
    test_first_order_pde
    test_first_order_pde_evolution_header
    test_flowtube_header
    test_orbit_evolution_header
    test_differential_inclusion_evolver
    test_enclosure
    test_enclosure_operations
    test_enclosure_recombination
    test_enclosure_precision
    test_iterated_map_evolver
    test_vector_field_evolver
    test_vector_field_evolver_header
    test_vector_field_simulator
    test_domain_bisection_sampling
    test_simulator_sampling_contract
    test_evolution_dependency_boundary
)
foreach(TEST IN LISTS UNIT_TESTS)
    add_executable(${TEST} ${TEST}.cpp)
    target_link_libraries(${TEST} PRIVATE ariadne-evolution evolution ariadne-testing)
    add_test(NAME ${TEST} COMMAND $<TARGET_FILE:${TEST}> --concise --logtonull)
    set_property(TEST ${TEST} PROPERTY LABELS "evolution")
endforeach()

# Full hybrid and vector-field evolution suites are unusually expensive with
# MSVC's unoptimized Debug runtime. Keep their complete test coverage while
# allowing more time than the workflow's default 240-second CTest timeout.
if(WIN32 AND CMAKE_BUILD_TYPE STREQUAL "Debug")
    set_tests_properties(test_hybrid_evolver test_vector_field_evolver
        PROPERTIES TIMEOUT 600)
endif()

add_custom_target(tests)
add_dependencies(tests ${UNIT_TESTS})

# Sampling stays an Evolution-private implementation with no paving dependency.
target_include_directories(test_domain_bisection_sampling PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_include_directories(test_simulator_sampling_contract PRIVATE "${PROJECT_SOURCE_DIR}/src")

# test_hybrid_graphics.cpp remains unregistered: it writes image files without assertions.
