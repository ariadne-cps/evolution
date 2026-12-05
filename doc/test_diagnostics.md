# Evolution test diagnostics

## Test reporter versus Ariadne Logger

The two output channels are independent. CTest passes `--concise` to all
Evolution C++ test executables, as in `threading`, `integration`, `system`
and `constraint-solving`. The flag controls **only** the Ariadne Testing
reporter; running a test executable directly without it uses the full
reporter. No CI-specific CMake switch is needed.

The Ariadne Logger output is separately redirected to `/dev/null` on POSIX
or `NUL` on Windows for every test run, including `--full`. This matches
the logging redirect in the `constraint-solving` test suite. **Verbosity is
never changed by the test runner.** Logging expressions at enabled levels
still execute (including explicit high-verbosity fixture variants); only the
terminal output is discarded, preserving logging-code coverage.

```bash
cmake --build build-release --target test_hybrid_continuous_time_evolver
ctest --test-dir build-release -R '^test_hybrid_continuous_time_evolver$' --output-on-failure
./build-release/tests/test_hybrid_continuous_time_evolver --concise
./build-release/tests/test_hybrid_continuous_time_evolver --full
```

The three header-only compilation tests do not use the testing framework and
continue to ignore their arguments.
