using TestItemRunner

length(ARGS) <= 2 ||
    throw(ArgumentError("expected at most a test selection and an upstream package"))
const TEST_SELECTION = get(ARGS, 1, "default")
TEST_SELECTION in ("default", "integration", "reference", "all") ||
    throw(ArgumentError(
        "unknown test selection: $TEST_SELECTION (expected default, integration, reference, or all)",
    ))

# One process has one Python, and each upstream package has its own environment: without a second
# argument the configured Python must provide both.
const UPSTREAM = ("gwsurrogate", "seobnr")
const TEST_UPSTREAM = length(ARGS) == 2 ? (ARGS[2],) : UPSTREAM
TEST_UPSTREAM ⊆ UPSTREAM ||
    throw(ArgumentError(
        "unknown upstream package: $(only(TEST_UPSTREAM)) (expected gwsurrogate or seobnr)",
    ))

function selected_test(item)
    TEST_SELECTION == "all" && return true
    TEST_SELECTION == "default" && return :integration ∉ item.tags
    TEST_SELECTION == "reference" && return :reference in item.tags
    return :integration in item.tags && :reference ∉ item.tags
end

# Items without an upstream tag run with either.
function selected_upstream(item)
    needed = filter(in(item.tags), Symbol.(UPSTREAM))
    return needed ⊆ Symbol.(TEST_UPSTREAM)
end

selected(item) = selected_test(item) && selected_upstream(item)

@run_package_tests filter = selected
