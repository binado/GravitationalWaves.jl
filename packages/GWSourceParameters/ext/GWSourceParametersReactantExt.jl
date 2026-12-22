module GWSourceParametersReactantExt

import GWSourceParameters: _aligned_component, require
using Reactant: TracedRNumber

# A traced condition has no value while compiling, so it cannot throw.
require(::TracedRNumber{Bool}, ::AbstractString) = nothing
require(::TracedRNumber{Bool}, exception, args...) = nothing

# Traced version of the exact sign flip at the anti-aligned tilt.
function _aligned_component(a::TracedRNumber, tilt::TracedRNumber)
    return ifelse(tilt == Float64(π), -a, a * cos(tilt))
end

end
