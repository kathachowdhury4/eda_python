#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "Xyce::XyceLib" for configuration "Release"
set_property(TARGET Xyce::XyceLib APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(Xyce::XyceLib PROPERTIES
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libxyce.so"
  IMPORTED_SONAME_RELEASE "libxyce.so"
  )

list(APPEND _cmake_import_check_targets Xyce::XyceLib )
list(APPEND _cmake_import_check_files_for_Xyce::XyceLib "${_IMPORT_PREFIX}/lib/libxyce.so" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
