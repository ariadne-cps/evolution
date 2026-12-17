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

add_executable(benchmark_spre22 benchmark_spre22.cpp)
target_link_libraries(benchmark_spre22 PRIVATE
    ariadne-evolution evolution ariadne-benchmarking)
add_dependencies(benchmarks benchmark_spre22)

add_executable(benchmark_cvdp23 benchmark_cvdp23.cpp)
target_link_libraries(benchmark_cvdp23 PRIVATE
    ariadne-evolution evolution ariadne-benchmarking)
add_dependencies(benchmarks benchmark_cvdp23)
