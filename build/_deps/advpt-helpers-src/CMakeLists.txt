cmake_minimum_required( VERSION 3.31 )
project( advpt-helpers LANGUAGES CXX )

set( CMAKE_CXX_STANDARD 23 )
set( CMAKE_CXX_STANDARD_REQUIRED )
set( CMAKE_COMPILE_WARNING_AS_ERROR ON )
add_compile_options(-Wall -Wextra -Wconversion)

#   Testing Utilities
add_library( advpt_testing INTERFACE )
add_library( advpt::testing ALIAS advpt_testing )
target_include_directories( advpt_testing INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include )

option( ADVPT_ENABLE_HTGFILE "Enable the HtgFile helper library" OFF )

add_library( advpt_mdspan INTERFACE )
add_library( advpt::mdspan ALIAS advpt_mdspan )

target_include_directories( advpt_mdspan INTERFACE SYSTEM  ${CMAKE_CURRENT_SOURCE_DIR}/extern/mdspan/include )

if( ADVPT_ENABLE_HTGFILE )
  #   HyperTreeGrid file utilities
  enable_language( C )
  find_package( HighFive REQUIRED )

  add_library( advpt_htgfile )
  add_library( advpt::htgfile ALIAS advpt_htgfile )

  target_include_directories( advpt_htgfile PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include )
  target_link_libraries( advpt_htgfile PUBLIC advpt_mdspan HighFive )
endif()

add_subdirectory( src )

if( EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests )
  include( CTest )
  add_subdirectory( tests )
endif()
