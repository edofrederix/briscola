# Define executable
add_executable(FFTPoissonSolverFlatInterface Test-FFTPoissonSolverFlatInterface.C)

# Dependencies
target_link_libraries(FFTPoissonSolverFlatInterface PRIVATE briscolaFiniteVolume FFTW3)

# Add to tests target
add_dependencies(tests FFTPoissonSolverFlatInterface)

# Add test
add_test(NAME FFTPoissonSolverFlatInterface
    COMMAND
        ${MPIEXEC_EXECUTABLE}
        ${MPIEXEC_NUMPROC_FLAG} 4 --oversubscribe
        $<TARGET_FILE:FFTPoissonSolverFlatInterface> -parallel
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)

set_tests_properties(FFTPoissonSolverFlatInterface PROPERTIES PROCESSORS 4)
