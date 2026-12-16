# ----------------------------------
# Lint (clang-tidy) as part of the build -- included from CMakeLists.txt
# ----------------------------------
# Two passes, Engine and Game, with the same rules (Transfer/src/.clang-tidy). Each file gets its own build step
# that saves clang-tidy's output in build/Lint/<Pass>/, so only files changed since the last build are linted again.
# The Lint target then prints each pass's summary, counted over the saved results of ALL files, on every build.
# Findings never stop the build. Turn off with -DTRANSFER_LINT=OFF (MakeTransfer: SKIP_TIDY=1).
# Limitation: a .cpp is linted again only when the .cpp itself changes, not when a header it includes changes.
option(TRANSFER_LINT "Lint engine and game files with clang-tidy during the build" ON)

if(TRANSFER_LINT)
    # --- Locate clang-tidy: PATH, then Homebrew LLVM, LLVM's Windows installer, VS Code's C/C++ extension ---
    # Set -DTRANSFER_CLANG_TIDY=<path> to use a specific one.
    file(GLOB vscode_clang_tidy_folders
        "$ENV{HOME}/.vscode/extensions/ms-vscode.cpptools-*/LLVM/bin"
        "$ENV{USERPROFILE}/.vscode/extensions/ms-vscode.cpptools-*/LLVM/bin")
    list(SORT vscode_clang_tidy_folders COMPARE NATURAL ORDER DESCENDING) # newest extension version first
    find_program(TRANSFER_CLANG_TIDY NAMES clang-tidy
        PATHS "/opt/homebrew/opt/llvm/bin" "C:/Program Files/LLVM/bin" ${vscode_clang_tidy_folders})
endif()

set(TRANSFER_LINT_DIR "${CMAKE_BINARY_DIR}/Lint")

if(NOT TRANSFER_LINT)
    add_custom_target(Lint ALL COMMAND ${CMAKE_COMMAND} -E echo "Lint: off (TRANSFER_LINT=OFF)." VERBATIM)
elseif(NOT TRANSFER_CLANG_TIDY)
    add_custom_target(Lint ALL
        COMMAND ${CMAKE_COMMAND} -E echo "Lint: clang-tidy not found, lint skipped. Install LLVM or the VS Code C/C++ extension."
        VERBATIM)
else()
    message(STATUS "Lint: using ${TRANSFER_CLANG_TIDY}")

    # --- Compiler flags for clang-tidy: -xc++ so headers are parsed as C++, third-party headers as system headers ---
    set(lint_compile_flags
        -xc++ -std=c++20
        "-I${CMAKE_SOURCE_DIR}/Transfer/src"
        -isystem "${TRANSFER_THIRD_PARTY_DIR}/SDL3/include"
        -isystem "${TRANSFER_THIRD_PARTY_DIR}/SDL3_ttf/include"
        -isystem "${TRANSFER_NLOHMANN_JSON_INCLUDE_DIR}")
    # The game's defines (e.g. TRANSFER_LEVELS_FOLDER), read from TransferLib so they're never listed twice
    get_target_property(game_compile_definitions TransferLib COMPILE_DEFINITIONS)
    foreach(definition IN LISTS game_compile_definitions)
        list(APPEND lint_compile_flags "-D${definition}")
    endforeach()
    # A standalone clang-tidy doesn't know where Apple keeps the C++ standard library headers: use Xcode's SDK
    if(APPLE)
        execute_process(COMMAND xcrun --show-sdk-path OUTPUT_VARIABLE apple_sdk_path OUTPUT_STRIP_TRAILING_WHITESPACE)
        list(APPEND lint_compile_flags -isysroot "${apple_sdk_path}")
    endif()
    # VS Code's bundled clang-tidy ships without clang's builtin headers (<stdarg.h> etc.): borrow a full clang's copy
    get_filename_component(clang_tidy_bin_folder "${TRANSFER_CLANG_TIDY}" DIRECTORY)
    if(NOT EXISTS "${clang_tidy_bin_folder}/../lib/clang")
        find_program(TRANSFER_CLANG_FOR_LINT NAMES clang)
        if(TRANSFER_CLANG_FOR_LINT)
            execute_process(COMMAND "${TRANSFER_CLANG_FOR_LINT}" -print-resource-dir
                OUTPUT_VARIABLE clang_resource_dir OUTPUT_STRIP_TRAILING_WHITESPACE)
            list(APPEND lint_compile_flags -resource-dir "${clang_resource_dir}")
        endif()
    endif()
    # Saved to a file, not passed on the command line (Windows limits command length). file(CONFIGURE) only
    # rewrites it when the flags change, so a plain reconfigure doesn't make every file lint again.
    set(lint_flags_file "${TRANSFER_LINT_DIR}/CompileFlags.txt")
    file(CONFIGURE OUTPUT "${lint_flags_file}" CONTENT "${lint_compile_flags}" @ONLY)

    # One build step per file: lint it, save the output to build/Lint/<pass_name>/<path>.txt
    # Fills <pass_name>_LINT_RESULT_FILES for the Lint target below.
    function(transfer_add_lint_pass pass_name)
        set(result_files "")
        foreach(source_file IN LISTS ARGN)
            file(RELATIVE_PATH relative_path "${CMAKE_SOURCE_DIR}/Transfer/src" "${source_file}")
            set(result_file "${TRANSFER_LINT_DIR}/${pass_name}/${relative_path}.txt")
            add_custom_command(OUTPUT "${result_file}"
                COMMAND ${CMAKE_COMMAND}
                    "-DCLANG_TIDY=${TRANSFER_CLANG_TIDY}" "-DSOURCE_FILE=${source_file}"
                    "-DRESULT_FILE=${result_file}" "-DFLAGS_FILE=${lint_flags_file}"
                    -P "${CMAKE_SOURCE_DIR}/cmake/LintFile.cmake"
                DEPENDS "${source_file}" "${CMAKE_SOURCE_DIR}/Transfer/src/.clang-tidy"
                    "${CMAKE_SOURCE_DIR}/cmake/LintFile.cmake" "${lint_flags_file}"
                COMMENT "Lint: ${relative_path}"
                VERBATIM)
            list(APPEND result_files "${result_file}")
        endforeach()
        # The summary reads this list, so a deleted source file's old result is never counted
        list(JOIN result_files "\n" result_list)
        file(WRITE "${TRANSFER_LINT_DIR}/${pass_name}Files.txt" "${result_list}\n")
        set(${pass_name}_LINT_RESULT_FILES ${result_files} PARENT_SCOPE)
    endfunction()

    transfer_add_lint_pass(Engine ${DYNAMO_ENGINE_SRC_FILES})
    transfer_add_lint_pass(Game ${TRANSFER_LIB_SRC_FILES} ${GAME_EXE_SRC_FILES})

    # No output file, so it runs on every build: lints the changed files (its DEPENDS), then prints both summaries
    add_custom_target(Lint ALL
        COMMAND ${CMAKE_COMMAND} -DPASS_NAME=Engine "-DLINT_DIR=${TRANSFER_LINT_DIR}"
            -P "${CMAKE_SOURCE_DIR}/cmake/LintSummary.cmake"
        COMMAND ${CMAKE_COMMAND} -DPASS_NAME=Game "-DLINT_DIR=${TRANSFER_LINT_DIR}"
            -P "${CMAKE_SOURCE_DIR}/cmake/LintSummary.cmake"
        DEPENDS ${Engine_LINT_RESULT_FILES} ${Game_LINT_RESULT_FILES}
        VERBATIM)
endif()
