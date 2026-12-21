using TestItems

@testsnippet Setup_projection begin
    using StaticArrays

    include("prototypes.jl")
    # A tiny shifted-axis vector verifies that equal lengths do not suffice.
    struct ShiftedVector{T} <: AbstractVector{T}
        data::Vector{T}
    end
    Base.size(v::ShiftedVector) = size(v.data)
    Base.axes(v::ShiftedVector) = (0:(length(v.data) - 1),)
    Base.getindex(v::ShiftedVector, i::Int) = v.data[i + 1]

    struct ShiftedMatrix{T} <: AbstractMatrix{T}
        data::Matrix{T}
    end
    Base.size(m::ShiftedMatrix) = size(m.data)
    Base.axes(m::ShiftedMatrix) = (Base.OneTo(size(m.data, 1)), 0:(size(m.data, 2) - 1))
    Base.getindex(m::ShiftedMatrix, i::Int, j::Int) = m.data[i, j + 1]

    function projection_allocations(out, input, sky, d, f, start_time)
        project_fd!(out, input, sky, d; frequencies = f, start_time)
        return @allocated project_fd!(out, input, sky, d; frequencies = f, start_time)
    end
end

@testitem "projection" setup = [Common, Setup_projection] begin
    d = detectors.H1
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    start_time = sky.geocent_time - 0.125
    for f in (
            range(0, 100; length = 11),
            range(0.1; step = 0.3, length = 11),
            12.5:23.0:104.5,
            range(0.0; step = 1, length = 0),
        )
        hp = complex.(1 .+ f / 100, f / 200)
        hc = complex.(f / 300, 2 .- f / 100)
        p = (; plus = hp, cross = hc)
        a = antenna_pattern(sky, d)
        dt = (sky.geocent_time - start_time) + time_delay_from_geocenter(sky, d)
        expected = (a.plus .* hp .+ a.cross .* hc) .* exp.(-2π * im .* f .* dt)
        h = project_fd(p, sky, d; frequencies = f, start_time = start_time)
        @test h ≈ expected atol = 1.0e-13
        matrix = hcat(hp, hc)
        @test project_fd(matrix, sky, d; frequencies = f, start_time = start_time) == h
        for input in (p, matrix)
            out = similar(h)
            @test project_fd!(
                out,
                input,
                sky,
                d;
                frequencies = f,
                start_time = start_time,
            ) ===
                out
            @test out == h
        end
        @test h !== hp
        @test eltype(h) <: Complex
        @test project_fd(
            (; plus = 2hp, cross = 2hc),
            sky,
            d;
            frequencies = f,
            start_time = start_time,
        ) ≈
            2h
        isempty(f) || first(f) != 0 || @test h[1] ≈ a.plus * hp[1] + a.cross * hc[1]
        ref = sky.geocent_time + 1000
        refsky = merge(sky, (; geocent_time = ref))
        r = antenna_pattern(refsky, d)
        expected_ref = (r.plus .* hp .+ r.cross .* hc) .* exp.(-2π * im .* f .* dt)
        @test project_fd(
            p,
            sky,
            d;
            frequencies = f,
            start_time = start_time,
            gmst_time = ref,
        ) ≈
            expected_ref atol = 1.0e-13
    end
    @test_throws DimensionMismatch project_fd(
        zeros(2, 3),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd!(
        zeros(ComplexF64, 1),
        zeros(2, 2),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd(
        zeros(1, 2),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd!(
        zeros(ComplexF64, 2),
        zeros(1, 2),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd(
        zeros(2, 2),
        sky,
        d;
        frequencies = 0:0,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd!(
        zeros(ComplexF64, 1),
        zeros(2, 2),
        sky,
        d;
        frequencies = 0:0,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd(
        (; plus = zeros(1), cross = zeros(1)),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd(
        (; plus = zeros(2), cross = zeros(2)),
        sky,
        d;
        frequencies = 0:0,
        start_time = start_time,
    )
    @test_throws ArgumentError project_fd(
        ShiftedMatrix(zeros(2, 2)),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws ArgumentError project_fd!(
        zeros(ComplexF64, 2),
        ShiftedMatrix(zeros(2, 2)),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd(
        (; plus = ShiftedVector(zeros(2)), cross = zeros(2)),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    @test_throws DimensionMismatch project_fd!(
        ShiftedVector(zeros(ComplexF64, 2)),
        zeros(2, 2),
        sky,
        d;
        frequencies = 0:1,
        start_time = start_time,
    )
    f_alloc = range(0, 100; length = 11)
    p_alloc = (;
        plus = complex.(1 .+ f_alloc / 100, f_alloc / 200),
        cross = complex.(f_alloc / 300, 2 .- f_alloc / 100),
    )
    mat_alloc = hcat(p_alloc.plus, p_alloc.cross)
    out_alloc = Vector{ComplexF64}(undef, length(f_alloc))
    @test projection_allocations(out_alloc, p_alloc, sky, d, f_alloc, start_time) == 0
    @test projection_allocations(out_alloc, mat_alloc, sky, d, f_alloc, start_time) == 0
    extra_sky = merge(sky, (; ignored = "extra", nested = (1, 2)))
    @test antenna_pattern(extra_sky, d) == antenna_pattern(sky, d)
    @test time_delay_from_geocenter(extra_sky, d) == time_delay_from_geocenter(sky, d)
    @test project_fd(p_alloc, extra_sky, d; frequencies = f_alloc, start_time) ==
        project_fd(p_alloc, sky, d; frequencies = f_alloc, start_time)
    domain = frequency_prototype(;
        frequencies = 0:20:20,
        start_time = start_time,
        channels = (:H1,),
    )
    @test_throws DimensionMismatch check_data(domain, ones(1))
    @test_throws ArgumentError check_data(domain, ShiftedVector(ones(2)))
    @test_throws ArgumentError check_data(domain, 1)
end
