function F.taylorf2_amplitude_phase(
    frequency,
    k::F.TaylorF2Kernel{<:Any, <:Any, <:TracedRNumber},
)
    active = frequency <= k.cutoff
    amp, phase = F.taylorf2_sample(min(frequency, k.cutoff), k)
    return ifelse(active, amp, zero(amp)), ifelse(active, phase, zero(phase))
end
