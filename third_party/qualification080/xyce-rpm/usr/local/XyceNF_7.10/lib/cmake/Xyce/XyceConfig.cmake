
####### Expanded from @PACKAGE_INIT@ by configure_package_config_file() #######
####### Any changes to this file will be overwritten by the next CMake run ####
####### The input file was XyceConfig.cmake.in                            ########

get_filename_component(PACKAGE_PREFIX_DIR "${CMAKE_CURRENT_LIST_DIR}/../../" ABSOLUTE)

macro(set_and_check _var _file)
  set(${_var} "${_file}")
  if(NOT EXISTS "${_file}")
    message(FATAL_ERROR "File or directory ${_file} referenced by variable ${_var} does not exist !")
  endif()
endmacro()

macro(check_required_components _NAME)
  foreach(comp ${${_NAME}_FIND_COMPONENTS})
    if(NOT ${_NAME}_${comp}_FOUND)
      if(${_NAME}_FIND_REQUIRED_${comp})
        set(${_NAME}_FOUND FALSE)
      endif()
    endif()
  endforeach()
endmacro()

####################################################################################
include(CMakeFindDependencyMacro)

find_dependency(Trilinos REQUIRED PATHS ${Trilinos_DIR} )
#include("${Xyce_Trilinos_DIR}/TrilinosConfig.cmake" )
set(Xyce_CXX_COMPILER ${Trilinos_CXX_COMPILER} )
set(Xyce_CXX_COMPILER_FLAGS ${Trilinos_CXX_COMPILER_FLAGS} )
set(Xyce_C_COMPILER ${Trilinos_C_COMPILER} )
set(Xyce_C_COMPILER_FLAGS ${Trilinos_C_COMPILER_FLAGS} )
set(Xyce_Fortran_COMPILER ${Trilinos_Fortran_COMPILER} )
set(Xyce_Fortran_COMPILER_FLAGS ${Trilinos_Fortran_COMPILER_FLAGS} )

include("${CMAKE_CURRENT_LIST_DIR}/XyceTargets.cmake") 

check_required_components(XyceLib)
