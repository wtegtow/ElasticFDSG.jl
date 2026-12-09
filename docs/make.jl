using ElasticFDSG
using Documenter

DocMeta.setdocmeta!(ElasticFDSG, :DocTestSetup, :(using ElasticFDSG); recursive=true)

makedocs(;
    modules=[ElasticFDSG],
    authors="William Tegtow <w.tegtow@gmail.com> and contributors",
    sitename="ElasticFDSG.jl",
    format=Documenter.HTML(;
        canonical="https://wtegtow.github.io/ElasticFDSG.jl",
        edit_link="main",
        assets=String[],
        collapselevel=1,
    ),
    pages=[
        "Home"            => "index.md",
        "User Guide" => [
            "Running a Simulation" => "userguide/running.md",
            "Velocity Model"       => "userguide/velmod.md",
            "Configuration"        => "userguide/config.md",
            "Source"               => "userguide/source.md",
            "Receivers"            => "userguide/receivers.md",
            "Results"              => "userguide/results.md",
            "GPU & Performance"    => "userguide/gpu.md",
            "Choosing Parameters"  => "userguide/parameters.md",
        ],
        "Theory" => [
            "Governing Equations"  => "theory/equations.md",
            "Anisotropy"           => "theory/material.md",
            "Discretization"       => "theory/scheme.md",
            "Absorbing Boundaries" => "theory/boundaries.md",
            "Source Injection"     => "theory/source.md",
            "Receivers & DAS"      => "theory/receivers.md",
            "References"           => "theory/references.md",
        ],
        "Validation"          => "validation.md",
        "Migration from v1.0" => "migration.md",
        "API Reference"       => "reference.md",
    ],
)

deploydocs(;
    repo="github.com/wtegtow/ElasticFDSG.jl",
    devbranch="main",
)
