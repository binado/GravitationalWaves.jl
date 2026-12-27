using LALWaveforms

# Only the loader's missing-directory error is optional. Symbol resolution and
# waveform evaluation errors must remain visible, even on developer machines.
function lal_available(load = LALWaveforms.lal)
    try
        load()
        return true
    catch err
        err isa LALWaveforms.LALError && err.func === :libdir || rethrow()
        return false
    end
end
