using TestItemRunner

length(ARGS) <= 1 ||
    throw(ArgumentError(
        "expected at most one test selection: default, integration, reference, reference-td, or all",
    ))
const TEST_SELECTION = isempty(ARGS) ? "default" : only(ARGS)
TEST_SELECTION in ("default", "integration", "reference", "reference-td", "all") ||
    throw(ArgumentError(
        "unknown test selection: $TEST_SELECTION (expected default, integration, reference, reference-td, or all)",
    ))

# The two LAL comparisons need different math libraries in the process. IMRPhenomT agrees with LAL only
# on glibc's `libm`, and aligned IMRPhenomXPHM only on the one Julia loads. So `:glibc` items have
# their own selection, to run with `LD_PRELOAD` set.
function selected_test(item)
    TEST_SELECTION == "all" && return true
    TEST_SELECTION == "reference-td" && return :glibc in item.tags
    :glibc in item.tags && return false
    TEST_SELECTION == "default" && return :integration ∉ item.tags
    TEST_SELECTION == "reference" && return :reference in item.tags
    return :integration in item.tags && :reference ∉ item.tags
end

@run_package_tests filter = selected_test
