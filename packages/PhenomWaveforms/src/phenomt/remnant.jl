# Final black hole and its (2,2) quasinormal mode, with the final-state and ringdown fits of
# IMRPhenomXAS. `ring` and `alpha` are angular rates in units of the initial total mass.
function phenomt_remnant(m1, m2, chi1, chi2)
    (; a, Erad) = xas_final_state(m1, m2, chi1, chi2)
    f_rd, fdamp = xas_ringdown(a, Erad)
    return (;
        spin = a,
        mass = 1 - Erad,
        ring = 2pi * f_rd,
        alpha = 2pi * fdamp,
        alpha2 = 2pi * overtone_damping(a) / (1 - Erad),
    )
end
