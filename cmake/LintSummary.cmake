# Prints one lint pass's summary (run by the Lint target in cmake/Lint.cmake on every build), counted over the saved
# results of every file in the pass, not just the files linted in this build.
#   cmake -DPASS_NAME=<Engine|Game> -DLINT_DIR=<build/Lint> -P LintSummary.cmake
file(STRINGS "${LINT_DIR}/${PASS_NAME}Files.txt" result_files)

set(files_checked 0)
set(files_with_findings "")
foreach(result_file IN LISTS result_files)
    math(EXPR files_checked "${files_checked} + 1")
    file(READ "${result_file}" tidy_output)
    string(REGEX MATCHALL "(warning|error): " findings "${tidy_output}")
    list(LENGTH findings finding_count)
    if(finding_count GREATER 0)
        # build/Lint/Game/Scenes/VisorKey.cpp.txt -> Scenes/VisorKey.cpp
        file(RELATIVE_PATH source_name "${LINT_DIR}/${PASS_NAME}" "${result_file}")
        string(REGEX REPLACE "\\.txt$" "" source_name "${source_name}")
        list(APPEND files_with_findings "    ${source_name}: ${finding_count}")
    endif()
endforeach()

list(LENGTH files_with_findings files_with_findings_count)
if(files_with_findings_count EQUAL 0)
    message(STATUS "Lint (${PASS_NAME}): ${files_checked} files checked, all clean.")
else()
    list(JOIN files_with_findings "\n" findings_list)
    message(STATUS "Lint (${PASS_NAME}): ${files_checked} files checked, ${files_with_findings_count} with findings:\n${findings_list}")
endif()
