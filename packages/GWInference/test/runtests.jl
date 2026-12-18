using TestItemRunner

const TEST_SELECTION = isempty(ARGS) ? "default" : only(ARGS)
TEST_SELECTION in ("default", "integration", "all") ||
    throw(ArgumentError("unknown test selection: $TEST_SELECTION"))

function selected_test(item)
    TEST_SELECTION == "all" && return true
    return (:integration in item.tags) == (TEST_SELECTION == "integration")
end

@run_package_tests filter = selected_test
