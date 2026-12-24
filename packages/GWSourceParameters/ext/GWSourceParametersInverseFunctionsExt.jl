module GWSourceParametersInverseFunctionsExt

using GWSourceParameters:
    chirp_and_ratio,
    masses_from_chirp,
    masses_from_total,
    total_and_ratio
import InverseFunctions: inverse

inverse(::typeof(masses_from_chirp)) = chirp_and_ratio
inverse(::typeof(chirp_and_ratio)) = masses_from_chirp
inverse(::typeof(masses_from_total)) = total_and_ratio
inverse(::typeof(total_and_ratio)) = masses_from_total

end
