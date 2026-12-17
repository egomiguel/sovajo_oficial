cmake_minimum_required(VERSION 3.0.0)
project(SPINE_REGISTRATION_DRR VERSION 1.0.1 LANGUAGES CXX)
include(GenerateExportHeader)
include(CMakePackageConfigHelpers)
#find_package(ITK COMPONENTS ITKTransform REQUIRED)
find_package(ITK REQUIRED)
include(${ITK_USE_FILE})
find_package(OpenCV REQUIRED)
include_directories(${OpenCV_INCLUDE_DIRS})
#include_directories(eigen3 eigen3/unsupported)
find_package(VTK REQUIRED)
include(${VTK_USE_FILE})
set(Boost_COMPILER "-vc142")
#find_package(PCL 1.10 REQUIRED COMPONENTS io filters)
#find_package(PCL 1.10 REQUIRED COMPONENTS commom io visualization filters)
#find_package(PCL 1.10 REQUIRED COMPONENTS commom io filters)
#include_directories(${PCL_INCLUDE_DIRS})
#link_directories(${PCL_LIBRARY_DIRS})
#add_definitions(${PCL_DEFINITIONS})
file(GLOB_RECURSE _HDRS "*.hpp" "*.h" "*.hxx")
set(_SRCS
    BiplanarRegistration.cpp
    HybridRefinement.cpp
    CMAESOptimizer.cpp)
set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
add_library(SPINE_REGISTRATION_DRR SHARED ${_HDRS} ${_SRCS})
#target_link_libraries(SPINE_REGISTRATION_DRR PRIVATE ${ITK_LIBRARIES} ${OpenCV_LIBS} ${VTK_LIBRARIES} ${PCL_LIBRARIES})
target_link_libraries(SPINE_REGISTRATION_DRR PRIVATE ${ITK_LIBRARIES} ${OpenCV_LIBS} ${VTK_LIBRARIES})

generate_export_header(SPINE_REGISTRATION_DRR)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    option(SOVAJO_BUILD_TESTS "Build the biplanar registration tests" OFF)
endif()
if(SOVAJO_BUILD_TESTS)
    enable_testing()
    add_executable(BiplanarDicomTest tests/BiplanarDicomTest.cpp)
    target_link_libraries(BiplanarDicomTest PRIVATE SPINE_REGISTRATION_DRR ${ITK_LIBRARIES})
    add_test(NAME BiplanarDicomTest COMMAND BiplanarDicomTest)
    add_test(NAME Biplanar_regression COMMAND BiplanarDicomTest --self-test)
    foreach(mode classic hybrid compare)
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${mode}")
        add_test(NAME Biplanar_${mode} COMMAND BiplanarDicomTest --method ${mode})
        set_tests_properties(Biplanar_${mode} PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${mode}")
    endforeach()
endif()
target_include_directories(${PROJECT_NAME} PUBLIC 
							"$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>" 
							"$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>" )
install(TARGETS SPINE_REGISTRATION_DRR
	EXPORT SPINE_REGISTRATION_DRRTargets
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	INCLUDES DESTINATION include)
install(FILES ${_HDRS} DESTINATION include)
install(FILES ${PROJECT_BINARY_DIR}/spine_registration_drr_export.h DESTINATION include)
install(EXPORT SPINE_REGISTRATION_DRRTargets
        FILE SPINE_REGISTRATION_DRRTargets.cmake
        DESTINATION lib/cmake/SPINE_REGISTRATION_DRR)
configure_package_config_file(${CMAKE_CURRENT_SOURCE_DIR}/SPINE_REGISTRATION_DRRConfig.cmake.in
	"${CMAKE_CURRENT_BINARY_DIR}/SPINE_REGISTRATION_DRRConfig.cmake"
	INSTALL_DESTINATION lib/cmake/SPINE_REGISTRATION_DRR)
install(FILES
	"${CMAKE_CURRENT_BINARY_DIR}/SPINE_REGISTRATION_DRRConfig.cmake"
	DESTINATION lib/cmake/SPINE_REGISTRATION_DRR)
set(CPACK_GENERATOR NSIS)
set(CPACK_PACKAGE_FILE_NAME "${CMAKE_PROJECT_NAME}")
set(CPACK_PACKAGE_VENDOR "CMake.org")
set(CPACK_PACKAGE_VERSION "1.0.1")
set(CPACK_PACKAGE_VERSION_MAJOR "1")
set(CPACK_PACKAGE_VERSION_MINOR "0")
set(CPACK_PACKAGE_VERSION_PATCH "1")
set(CPACK_PACKAGE_INSTALL_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
set(CPACK_GENERATOR "ZIP")
SET(CPACK_NSIS_MODIFY_PATH ON)
INCLUDE(CPack)
