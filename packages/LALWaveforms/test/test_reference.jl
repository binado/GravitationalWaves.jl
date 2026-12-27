using TestItems

@testsnippet Setup_reference begin
    using AbstractWaveformsTests

    using JSON
    using NPZ
end

@testitem "reference (bilby)" tags = [:reference] setup = [Common, Setup_reference] begin
    root = normpath((@__DIR__), "..", "..", "..")
    spec = JSON.parsefile(joinpath(root, "python", "cases.json"))
    refdir = joinpath(root, "reference")
    df = spec["frequency"]["delta_f"]
    fmax = spec["frequency"]["f_max"]
    f = range(0, fmax; step = df)
    # Julia loads libopenlibm globally, so on Linux LAL's libm calls bind to it rather than
    # glibc. Results are bit-identical to Python on macOS but differ at the ulp level on
    # Linux (amplified by sensitive models), hence the optional per-case `rtol`.

    missing_names = [
        c["name"]
        for c in spec["cases"]
        if !isfile(joinpath(refdir, c["name"] * ".npz"))
    ]
    if !isempty(missing_names)
        msg = "bilby reference fixtures missing in $refdir ($(join(missing_names, ", "))); " *
            "run `uv run --project python python python/generate.py`"
        if get(ENV, "CI", "") == "true"
            error(msg)
        else
            @warn msg
        end
    end

    for c in spec["cases"]
        file = joinpath(refdir, c["name"] * ".npz")
        isfile(file) || continue
        @testset "$(c["name"])" begin
            ref = npzread(file)
            # `julia_params` lets a case feed Julia a different (equivalent) parameterisation than bilby.
            params = NamedTuple(
                Symbol(k) => Float64(v)
                for (k, v) in get(c, "julia_params", c["params"])
            )
            # The fixtures use the names of bilby.
            names = Dict(
                "reference_frequency" => :fref,
                "minimum_frequency" => :fmin,
                "maximum_frequency" => :fmax,
            )
            kw = Dict{Symbol, Any}(
                get(names, k, Symbol(k)) => v
                for (k, v) in c["settings"]
            )
            if haskey(kw, :mode_array)
                kw[:mode_array] = [(Int(m[1]), Int(m[2])) for m in kw[:mode_array]]
            end
            settings = LALWaveformGenerator{FrequencyDomain}(c["approximant"]; kw...)

            h = hphc(f, params, settings)
            rtol = Float64(get(c, "rtol", spec["default_rtol"]))
            @test isapprox(h[:, 1], ref["plus"]; rtol)
            @test isapprox(h[:, 2], ref["cross"]; rtol)

            p = LALWaveforms.waveform_parameters(settings, params)
            spins = [p.iota, p.s1x, p.s1y, p.s1z, p.s2x, p.s2y, p.s2z]
            @test spins ≈ ref["spins"] atol = 1.0e-14
        end
    end
end
