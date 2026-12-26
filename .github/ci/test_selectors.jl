using Test

const ROOT = normpath(joinpath((@__DIR__), "..", ".."))
const PACKAGES = (
    "AbstractWaveforms",
    "AbstractWaveformsTests",
    "EOBWaveforms",
    "FrequencyDomainWaveforms",
    "GWDetectors",
    "GWDistributions",
    "GWMatchedFiltering",
    "GWNoise",
    "GWSourceParameters",
    "LALWaveforms",
    "PythonWaveforms",
    "SurrogatePyCallWaveforms",
    "SurrogateWaveforms",
    "TimeDomainWaveforms",
)

@testset "reference-aware selectors" begin
    for package in PACKAGES
        path = joinpath(ROOT, "packages", package, "test", "runtests.jl")
        source = read(path, String)
        selector = match(r"function selected_test\(item\).*?\nend"s, source)
        @test !isnothing(selector)
        scope = Module()
        Core.eval(scope, :(TEST_SELECTION = "default"))
        Base.include_string(scope, selector.match, path)
        select = Base.invokelatest(getproperty, scope, :selected_test)
        for (selection, expected) in (
                "default" => (true, true, false, false),
                "reference" => (false, true, false, true),
                "integration" => (false, false, true, false),
                "all" => (true, true, true, true),
            )
            Core.eval(scope, :(TEST_SELECTION = $selection))
            tags = (Symbol[], [:reference], [:integration], [:integration, :reference])
            @test map(t -> select((; tags = t)), tags) == expected
        end
    end
end
