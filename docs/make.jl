using Documenter
using DocumenterVitepress

import AbstractWaveforms
import EOBWaveforms
import FrequencyDomainWaveforms
import GWDetectors
import GWDistributions
import GWInference
import GWMatchedFiltering
import GWNoise
import GWSourceParameters
import LALWaveforms
import SurrogateWaveforms
import TimeDomainWaveforms

const REPO = "github.com/binado/GravitationalWaves.jl"
const DEVBRANCH = "main"

makedocs(;
    root = @__DIR__,
    sitename = "GravitationalWaves.jl",
    modules = [
        AbstractWaveforms,
        FrequencyDomainWaveforms,
        TimeDomainWaveforms,
        EOBWaveforms,
        LALWaveforms,
        SurrogateWaveforms,
        GWSourceParameters,
        GWDetectors,
        GWNoise,
        GWMatchedFiltering,
        GWInference,
        GWDistributions,
    ],
    checkdocs = :public,
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = REPO,
        devbranch = DEVBRANCH,
        devurl = "dev",
        inventory_version = "",
    ),
    pages = [
        "Home" => "index.md",
        "Getting Started" => "getting-started.md",
        "Examples" => [
            "Frequency-domain waveforms" => "examples/fd-waveforms.md",
            "Time-domain waveforms" => "examples/td-waveforms.md",
            "Populations" => "examples/population.md",
            "Detector PSDs and noise" => "examples/noise-and-psd.md",
            "Fisher matrix" => "examples/fisher.md",
        ],
        "Guides" => [
            "Waveforms" => "guides/waveforms.md",
            "Arrays and FFTs" => "guides/arrays.md",
            "Parameters and Coordinates" => "guides/parameters.md",
            "Detectors and Noise" => "guides/detectors-and-noise.md",
            "Matched Filtering and Inference" => "guides/inference.md",
            "Populations" => "guides/populations.md",
            "Renamed Functions" => "guides/renames.md",
        ],
        "API Reference" => [
            "AbstractWaveforms" => "api/abstract-waveforms.md",
            "FrequencyDomainWaveforms" => "api/frequency-domain-waveforms.md",
            "TimeDomainWaveforms" => "api/time-domain-waveforms.md",
            "EOBWaveforms" => "api/eob-waveforms.md",
            "LALWaveforms" => "api/lal-waveforms.md",
            "SurrogateWaveforms" => "api/surrogate-waveforms.md",
            "GWSourceParameters" => "api/gw-source-parameters.md",
            "GWDetectors" => "api/gw-detectors.md",
            "GWNoise" => "api/gw-noise.md",
            "GWMatchedFiltering" => "api/gw-matched-filtering.md",
            "GWInference" => "api/gw-inference.md",
            "GWDistributions" => "api/gw-distributions.md",
        ],
        "Developer Guide" => "developer.md",
    ],
)

if get(ENV, "GITHUB_ACTIONS", "") == "true" && !isempty(get(ENV, "GITHUB_TOKEN", ""))
    DocumenterVitepress.deploydocs(;
        root = @__DIR__,
        repo = REPO,
        target = "build",
        branch = "gh-pages",
        devbranch = DEVBRANCH,
        push_preview = false,
    )
end
