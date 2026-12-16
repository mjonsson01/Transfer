# Lints one file with clang-tidy (a build step made by cmake/Lint.cmake). Saves the output to RESULT_FILE and prints
# it when there are findings. Always succeeds: findings never stop the build.
#   cmake -DCLANG_TIDY=<exe> -DSOURCE_FILE=<file> -DRESULT_FILE=<file> -DFLAGS_FILE=<file> -P LintFile.cmake
file(READ "${FLAGS_FILE}" compile_flags) # a CMake list: one compiler flag per item

# --header-filter=^$ reports only the file being linted: every header gets its own step, so this keeps e.g. a
# Vector2 warning from being repeated once per file that includes Vector2.hpp. Naming the same variable for both
# outputs merges them in the order clang-tidy wrote them.
execute_process(
    COMMAND "${CLANG_TIDY}" --quiet "--header-filter=^$" "${SOURCE_FILE}" -- ${compile_flags}
    OUTPUT_VARIABLE tidy_output
    ERROR_VARIABLE tidy_output)

string(REGEX MATCHALL "(warning|error): " findings "${tidy_output}")
if(findings)
    message(STATUS "${tidy_output}")
endif()
file(WRITE "${RESULT_FILE}" "${tidy_output}") # last, so a run that dies halfway is redone next build
