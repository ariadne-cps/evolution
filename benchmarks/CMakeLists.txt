# Benchmarking registers the aggregate benchmarks target for standalone builds.
# Production Evolution does not link the Benchmarking framework.
add_executable(benchmark_watertank benchmark_watertank.cpp)
target_link_libraries(benchmark_watertank PRIVATE
    ariadne-evolution evolution ariadne-benchmarking)
add_dependencies(benchmarks benchmark_watertank)

add_executable(benchmark_recombination benchmark_recombination.cpp)
target_link_libraries(benchmark_recombination PRIVATE
    ariadne-evolution evolution ariadne-benchmarking)
add_dependencies(benchmarks benchmark_recombination)

add_executable(benchmark_genealogy benchmark_genealogy.cpp)
target_link_libraries(benchmark_genealogy PRIVATE
    ariadne-evolution evolution ariadne-benchmarking)
add_dependencies(benchmarks benchmark_genealogy)
