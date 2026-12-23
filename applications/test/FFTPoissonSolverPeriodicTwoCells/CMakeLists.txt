# Define executable
add_executable(FFTPoissonSolverPeriodicTwoCells Test-FFTPoissonSolverPeriodicTwoCells.C)

# Dependencies
target_link_libraries(FFTPoissonSolverPeriodicTwoCells PRIVATE briscolaFiniteVolume FFTW3)

# Add to tests target
add_dependencies(tests FFTPoissonSolverPeriodicTwoCells)

# Add test
add_test(NAME FFTPoissonSolverPeriodicTwoCells
    COMMAND $<TARGET_FILE:FFTPoissonSolverPeriodicTwoCells>
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)
