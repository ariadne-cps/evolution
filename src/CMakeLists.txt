add_library(EVOLUTION_SRC OBJECT
    enclosure.cpp
    enclosure_recombiner.cpp
    orbit.cpp
    differential_inclusion_evolver.cpp
    iterated_map_evolver.cpp
    vector_field_evolver.cpp
    vector_field_simulator.cpp
    domain_bisection_sampling.cpp
    simulator_sampling.cpp
    first_order_pde.cpp
    hybrid_orbit.cpp
    hybrid_enclosure.cpp
    hybrid_simulator.cpp
    hybrid_evolution_backend.cpp
    hybrid_evolution_tree.cpp
    hybrid_evolver.cpp
    hybrid_graphics.cpp
    hybrid_set.cpp
    hybrid_set_adapters.cpp
    hybrid_bounded_constraint_set.cpp
    hybrid_constraint_set.cpp
)
target_include_directories(EVOLUTION_SRC PRIVATE "${PROJECT_SOURCE_DIR}/include/evolution")
