cmake_minimum_required(VERSION 3.15)
project(FEPKinematics VERSION 0.1.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(Eigen3 3.3 CONFIG REQUIRED)

add_library(FEPKinematics src/FEPKinematics.cpp src/ExtractParameters.cpp src/AnalyticalIK.cpp
    src/PathIK.cpp src/BoundedPathIK.cpp src/TrajectoryRefinement.cpp src/ShoulderStepBounds.cpp
    src/LineIK.cpp src/LineDifferential.cpp src/FixedWristIK.cpp src/WristReach.cpp)
add_library(FEPKinematics::FEPKinematics ALIAS FEPKinematics)
target_compile_features(FEPKinematics PUBLIC cxx_std_17)
target_link_libraries(FEPKinematics PUBLIC Eigen3::Eigen)
target_include_directories(FEPKinematics PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
set_target_properties(FEPKinematics PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)

set(package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/FEPKinematics")
configure_package_config_file(cmake/FEPKinematicsConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/FEPKinematicsConfig.cmake" INSTALL_DESTINATION "${package_dir}")
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/FEPKinematicsConfigVersion.cmake"
    COMPATIBILITY SameMinorVersion)
install(TARGETS FEPKinematics EXPORT FEPKinematicsTargets)
install(DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT FEPKinematicsTargets NAMESPACE FEPKinematics:: DESTINATION "${package_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/FEPKinematicsConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/FEPKinematicsConfigVersion.cmake" DESTINATION "${package_dir}")

option(FEP_BUILD_URDF_TOOL "Build the URDF parameter extraction command" ON)
option(FEP_BUILD_IK_TOOL "Build the JSON inverse kinematics command" ON)
if(FEP_BUILD_URDF_TOOL OR FEP_BUILD_IK_TOOL)
    find_package(jsoncpp CONFIG REQUIRED)
    add_library(FEPModelIO STATIC tools/ModelJson.cpp)
    add_library(FEPKinematics::ModelIO ALIAS FEPModelIO)
    set_target_properties(FEPModelIO PROPERTIES EXPORT_NAME ModelIO POSITION_INDEPENDENT_CODE ON)
    target_link_libraries(FEPModelIO PUBLIC FEPKinematics PRIVATE JsonCpp::JsonCpp)
    install(TARGETS FEPModelIO EXPORT FEPModelIOTargets)
    install(EXPORT FEPModelIOTargets NAMESPACE FEPKinematics:: DESTINATION "${package_dir}")
endif()

if(FEP_BUILD_URDF_TOOL)
    find_package(urdfdom CONFIG REQUIRED)
    add_executable(fep_from_urdf tools/FEPFromURDF.cpp)
    if(TARGET urdfdom::urdfdom_model)
        target_link_libraries(fep_from_urdf PRIVATE urdfdom::urdfdom_model)
    else()
        target_link_libraries(fep_from_urdf PRIVATE urdfdom::urdfdom)
    endif()
    list(APPEND fep_commands fep_from_urdf)
endif()
if(FEP_BUILD_IK_TOOL)
    add_executable(fep_ik tools/FEPIK.cpp)
    list(APPEND fep_commands fep_ik)
endif()
foreach(command IN LISTS fep_commands)
    target_link_libraries(${command} PRIVATE FEPModelIO JsonCpp::JsonCpp)
    if(UNIX)
        file(RELATIVE_PATH lib_path "${CMAKE_INSTALL_FULL_BINDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
        if(APPLE)
            set(loader_path "@loader_path")
        else()
            set(loader_path "$ORIGIN")
        endif()
        set_target_properties(${command} PROPERTIES INSTALL_RPATH "${loader_path}/${lib_path}")
    endif()
    install(TARGETS ${command} RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
endforeach()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    include(CTest)
    if(BUILD_TESTING)
        add_executable(fep_regression tests/FEPKinematicsTest.cpp)
        target_link_libraries(fep_regression PRIVATE FEPKinematics)
        add_test(NAME fep_regression COMMAND fep_regression)
        if(FEP_BUILD_URDF_TOOL AND FEP_BUILD_IK_TOOL)
            add_executable(fep_benchmark EXCLUDE_FROM_ALL tests/BenchmarkIK.cpp)
            target_link_libraries(fep_benchmark PRIVATE FEPKinematics::ModelIO)
            find_package(Python3 REQUIRED COMPONENTS Interpreter)
            add_test(NAME fep_urdf_to_ik COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/ToolRoundTrip.py"
                "$<TARGET_FILE:fep_from_urdf>" "$<TARGET_FILE:fep_ik>")
            add_test(NAME fep_dexforce_analytical COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/DexforceAnalytical.py"
                "$<TARGET_FILE:fep_from_urdf>" "$<TARGET_FILE:fep_ik>")
        endif()
    endif()
endif()
