# TBB instrumented with ThreadSanitizer. TBB synchronizes through std::atomic, which
# TSAN only sees if TBB itself is instrumented. Otherwise it reports false races.
#
# This is an overlay port rather than a triplet so that the other dependencies keep their
# x64-linux binary cache entries.
#
# The build is the upstream port's, plus one patch. Keep vcpkg.json in sync with
# vcpkg/ports/tbb when updating vcpkg, otherwise the source hash check fails.

# TBB_SANITIZE=thread adds -Wno-tsan, which Clang rejects, so pass the flag directly.
list(APPEND VCPKG_CMAKE_CONFIGURE_OPTIONS "-DCMAKE_C_COMPILER=clang"
     "-DCMAKE_CXX_COMPILER=clang++")
string(APPEND VCPKG_C_FLAGS " -fsanitize=thread")
string(APPEND VCPKG_CXX_FLAGS " -fsanitize=thread")

# TSAN takes a lock that prefers readers on every acquire load. On machines with many cores,
# idle TBB workers polling a counter can hold it forever, and the threads that want to update
# the counter hang (https://github.com/llvm/llvm-project/issues/177529). The upstream portfile
# has no place for extra patches, so add ours to its download call.
macro(vcpkg_from_github)
    _vcpkg_from_github(${ARGN} PATCHES idle-worker-starvation.patch)
endmacro()

include("${VCPKG_ROOT_DIR}/ports/tbb/portfile.cmake")
