# Define library
add_library(briscolaFiniteVolume SHARED)

# Define sources
target_sources(briscolaFiniteVolume PRIVATE
    boundaryConditions/boundaryCondition/boundaryConditionsColocated.C
    boundaryConditions/boundaryCondition/boundaryConditionsStaggered.C
    boundaryConditions/boundaryCondition/boundaryConditionBaseTypes.C

    boundaryConditions/DirichletBoundaryCondition/DirichletBoundaryConditionsColocated.C
    boundaryConditions/DirichletBoundaryCondition/DirichletBoundaryConditionsStaggered.C
    boundaryConditions/NeumannBoundaryCondition/NeumannBoundaryConditionsColocated.C
    boundaryConditions/NeumannBoundaryCondition/NeumannBoundaryConditionsStaggered.C
    boundaryConditions/mappedBoundaryCondition/mappedBoundaryConditionsColocated.C
    boundaryConditions/mappedBoundaryCondition/mappedBoundaryConditionsStaggered.C
    boundaryConditions/emptyBoundaryCondition/emptyBoundaryConditionsColocated.C
    boundaryConditions/emptyBoundaryCondition/emptyBoundaryConditionsStaggered.C
    boundaryConditions/dummyBoundaryCondition/dummyBoundaryConditionsColocated.C
    boundaryConditions/dummyBoundaryCondition/dummyBoundaryConditionsStaggered.C
    boundaryConditions/parallelBoundaryCondition/parallelBoundaryConditionsColocated.C
    boundaryConditions/parallelBoundaryCondition/parallelBoundaryConditionsStaggered.C
    boundaryConditions/periodicBoundaryCondition/periodicBoundaryConditionsColocated.C
    boundaryConditions/periodicBoundaryCondition/periodicBoundaryConditionsStaggered.C
    boundaryConditions/noSlipBoundaryCondition/noSlipBoundaryConditionsColocated.C
    boundaryConditions/noSlipBoundaryCondition/noSlipBoundaryConditionsStaggered.C
    boundaryConditions/slipBoundaryCondition/slipBoundaryConditionsColocated.C
    boundaryConditions/slipBoundaryCondition/slipBoundaryConditionsStaggered.C
    boundaryConditions/outflowBoundaryCondition/outflowBoundaryConditionsColocated.C
    boundaryConditions/outflowBoundaryCondition/outflowBoundaryConditionsStaggered.C

    fields/meshTypes/colocated.C
    fields/meshTypes/staggered.C

    fields/colocatedDirections/colocatedDirections.C
    fields/staggeredDirections/staggeredDirections.C

    fields/colocatedLevels/colocatedLevels.C
    fields/staggeredLevels/staggeredLevels.C

    fields/colocatedFields/colocatedFields.C
    fields/staggeredFields/staggeredFields.C

    functionObjects/example/example.C
    functionObjects/sample/sample.C
    functionObjects/sample/sampleTemplates.C
    functionObjects/lineSample/lineSample.C
    functionObjects/averagedLineSample/averagedLineSample.C
    functionObjects/timeAverage/timeAverage.C
    functionObjects/budgetPrimitivesStaggered/budgetPrimitivesStaggered.C
    functionObjects/colocatedReconstruction/colocatedReconstruction.C

    immersedBoundaryConditions/immersedBoundary/immersedBoundary.C

    immersedBoundaryConditions/immersedBoundaryConditions/immersedBoundaryCondition/immersedBoundaryConditionsColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/immersedBoundaryCondition/immersedBoundaryConditionsStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/FadlunDirichletImmersedBoundaryCondition/FadlunDirichletImmersedBoundaryConditionColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/FadlunDirichletImmersedBoundaryCondition/FadlunDirichletImmersedBoundaryConditionStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/MittalImmersedBoundaryCondition/MittalDirichletImmersedBoundaryCondition/MittalDirichletImmersedBoundaryConditionColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/MittalImmersedBoundaryCondition/MittalDirichletImmersedBoundaryCondition/MittalDirichletImmersedBoundaryConditionStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/MittalImmersedBoundaryCondition/MittalNeumannImmersedBoundaryCondition/MittalNeumannImmersedBoundaryConditionColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/MittalImmersedBoundaryCondition/MittalNeumannImmersedBoundaryCondition/MittalNeumannImmersedBoundaryConditionStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/VremanDirichletImmersedBoundaryCondition/VremanDirichletImmersedBoundaryConditionColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/VremanDirichletImmersedBoundaryCondition/VremanDirichletImmersedBoundaryConditionStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/emptyImmersedBoundaryCondition/emptyImmersedBoundaryConditionsColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/emptyImmersedBoundaryCondition/emptyImmersedBoundaryConditionsStaggered.C
    immersedBoundaryConditions/immersedBoundaryConditions/penalizationDirichletImmersedBoundaryCondition/penalizationDirichletImmersedBoundaryConditionColocated.C
    immersedBoundaryConditions/immersedBoundaryConditions/penalizationDirichletImmersedBoundaryCondition/penalizationDirichletImmersedBoundaryConditionStaggered.C

    immersedBoundaryConditions/immersedBoundaryShapes/immersedBoundaryShape/immersedBoundaryShapes.C
    immersedBoundaryConditions/immersedBoundaryConditions/immersedBoundaryCondition/immersedBoundaryConditionStaggeredMassSource.C

    immersedBoundaryConditions/functionObjects/immersedBoundaryForce/immersedBoundaryForce.C

    IO/IO.C
    IO/IOReadTemplates.C
    IO/IOWriteTemplates.C

    linearSystems/colocatedScalarDiagSystem.C
    linearSystems/colocatedScalarSystem.C
    linearSystems/colocatedVectorDiagSystem.C
    linearSystems/colocatedVectorSystem.C
    linearSystems/staggeredScalarDiagSystem.C
    linearSystems/staggeredScalarSystem.C
    linearSystems/staggeredVectorDiagSystem.C
    linearSystems/staggeredVectorSystem.C

    parallel/linearSystemAggregation/linearSystemAggregation.C
    parallel/linearSystemAggregation/PstreamSplit.C

    parallel/pointInterpolators/pointInterpolator/pointInterpolator.C
    parallel/pointInterpolators/linearPointInterpolator/linearPointInterpolator.C
    parallel/pointInterpolators/nearestPointInterpolator/nearestPointInterpolator.C

    parallel/dataExchange/dataExchange/dataExchange.C
    parallel/dataExchange/cellDataExchange/cellDataExchange.C
    parallel/dataExchange/pointDataExchange/pointDataExchange.C
    parallel/dataExchange/boundaryExchange/boundaryExchange.C

    schemes/scheme.C

    schemes/ddtSchemes/ddtScheme/ddtSchemes.C
    schemes/divergenceSchemes/divergenceScheme/divergenceSchemes.C
    schemes/faceFluxSchemes/faceFluxScheme/faceFluxSchemes.C
    schemes/faceGradientSchemes/faceGradientScheme/faceGradientSchemes.C
    schemes/gradientSchemes/gradientScheme/gradientSchemes.C
    schemes/faceDotGradientSchemes/faceDotGradientScheme/faceDotGradientSchemes.C
    schemes/interpolationSchemes/interpolationScheme/interpolationSchemes.C
    schemes/laplacianSchemes/laplacianScheme/laplacianSchemes.C
    schemes/limiterSchemes/limiterScheme/limiterSchemes.C
    schemes/prolongationSchemes/prolongationScheme/prolongationSchemes.C
    schemes/restrictionSchemes/restrictionScheme/restrictionSchemes.C
    schemes/restrictionSchemes/faceRestrictionScheme/faceRestrictionSchemes.C

    schemes/RungeKuttaSchemes/RungeKuttaScheme/RungeKuttaScheme.C
    schemes/RungeKuttaSchemes/RungeKuttaScheme/RungeKuttaSchemes.C

    solvers/smoothers/diagonalSmoother/diagonalSmoothers.C
    solvers/smoothers/jacSmoother/jacSmoothers.C
    solvers/smoothers/lexgsSmoother/lexgsSmoothers.C
    solvers/smoothers/rbgsSmoother/rbgsSmoothers.C

    solvers/solver/solvers.C
    solvers/diagonal/diagonalSolvers.C
    solvers/iterative/iterativeSolvers.C
    solvers/Krylov/KrylovSolvers.C
    solvers/MG/MGSolvers.C
    solvers/MG/MGEnums.C

    solvers/externalSolvers/APLU/APLUs.C
    solvers/externalSolvers/Eigen/Eigens.C
    solvers/externalSolvers/PETSc/PETScs.C

    solvers/externalSolvers/Eigen/EigenSolvers/EigenSolver/EigenSolvers.C
    solvers/externalSolvers/PETSc/PETScSolvers/PETScSolver/PETScSolvers.C

    solvers/PoissonSolvers/PoissonSolver/PoissonSolvers.C

    solvers/PoissonSolvers/defaultPoissonSolver/defaultPoissonSolvers.C
    solvers/PoissonSolvers/splitPoissonSolver/splitPoissonSolvers.C

    solvers/PoissonSolvers/FFTPoissonSolver/FFTPoissonSolver.C
    solvers/PoissonSolvers/flatInterfaceFFTPoissonSolver/flatInterfaceFFTPoissonSolver.C
    solvers/PoissonSolvers/FFTPoissonSolver/planner/planner.C
    solvers/PoissonSolvers/FFTPoissonSolver/pencilDecomposer/pencilDecomposer.C
    solvers/PoissonSolvers/FFTPoissonSolver/processorOverlap/processorOverlap.C
    solvers/PoissonSolvers/FFTPoissonSolver/FourierTransforms/FourierTransforms.C
    solvers/PoissonSolvers/FFTPoissonSolver/tridiagonalSolver/tridiagonalSolver.C

    fvMesh.C
    fvMeshMetrics.C
)

# Generate the lnInclude directory to provide wmake-like behavior
add_lnInclude_target(briscolaFiniteVolume)

# Dependencies
target_link_libraries(briscolaFiniteVolume PUBLIC briscolaMesh PRIVATE FFTW3)

# Optional private dependencies

if(EIGEN3_FOUND)
    target_link_libraries(briscolaFiniteVolume PRIVATE Eigen3)
endif()

if(PETSC_FOUND)
    target_link_libraries(briscolaFiniteVolume PRIVATE PETSc)
endif()

# Add local includes
target_include_directories(briscolaFiniteVolume PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/lnInclude
)

# Install
install(TARGETS briscolaFiniteVolume LIBRARY DESTINATION lib)

# Add to libraries target
add_dependencies(libraries briscolaFiniteVolume)
