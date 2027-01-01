# The latest release (0.5.0) lacks the escaping of array names and fails to link when its headers are included from more
# than one translation unit.
vcpkg_from_git(
  OUT_SOURCE_PATH SOURCE_PATH URL https://github.com/dglaeser/gridformat.git REF
  7bb08fc4bcf6cf5075add4ac712ee90864b63a4b
  PATCHES
  # Supports the standard library of GCC 11, which is used for the release artifacts.
  gcc-11.patch
  # Images with less than 3 dimensions had a singular direction matrix, so VTK could not locate positions in them.
  image-direction.patch
  # The reader computes file positions from the sizes of the read data, which fails on Windows if the streams translate
  # line endings.
  binary-streams.patch)

# The optional dependencies are picked up whenever they are installed on the system.
vcpkg_cmake_configure(
  SOURCE_PATH
  "${SOURCE_PATH}"
  OPTIONS
  -DGRIDFORMAT_BUILD_HIGH_FIVE=OFF
  -DCMAKE_DISABLE_FIND_PACKAGE_ZLIB=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_LZ4=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_LZMA=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_MPI=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_HDF5=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_HighFive=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_dune-localfunctions=ON)

vcpkg_cmake_install()

vcpkg_cmake_config_fixup(CONFIG_PATH share/gridformat/cmake)

# The config file expects the modules at their original location.
file(MAKE_DIRECTORY "${CURRENT_PACKAGES_DIR}/share/gridformat/cmake")
file(RENAME "${CURRENT_PACKAGES_DIR}/share/gridformat/modules"
     "${CURRENT_PACKAGES_DIR}/share/gridformat/cmake/modules")

file(REMOVE_RECURSE "${CURRENT_PACKAGES_DIR}/debug")

vcpkg_install_copyright(FILE_LIST "${SOURCE_PATH}/LICENSE.txt")
