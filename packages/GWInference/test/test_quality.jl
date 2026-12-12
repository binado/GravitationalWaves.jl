using TestItems

@testitem "Aqua" begin
    using Aqua
    Aqua.test_all(GWInference)
end
