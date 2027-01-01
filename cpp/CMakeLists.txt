add_executable(znmno2_cpp znmno2.cpp)
# No fused multiply-add contraction: faithful mode reproduces the original programs exactly
target_compile_options(znmno2_cpp PRIVATE $<$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>>:-ffp-contract=off -Wall -Wextra>)

# The embedded solver against the library it was copied from (tests/test_band_copy.py). Both without contraction, so
# that they must agree exactly.
add_executable(band_copy ${PROJECT_SOURCE_DIR}/tests/band_copy.cpp)
target_link_libraries(band_copy PRIVATE bandsolver_cpp bandsolver_f)
target_compile_options(bandsolver_cpp PRIVATE $<$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>>:-ffp-contract=off>)
target_compile_options(band_copy PRIVATE $<$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>>:-ffp-contract=off -Wall -Wextra>)
