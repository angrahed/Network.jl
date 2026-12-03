"""
    Ties

Network analysis for the social sciences. An edge table goes in, a network is
built once in a compact form, and measures come back as tables in the source's
own type:

```julia
using Ties

g = network(trade; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
nodes(g, pagerank(), strength(mode = :in), concentration(index = :hhi))
profile(g)
```

A weight is a tie's strength everywhere. Measures that need a length, such as
betweenness, take `cost =`; without it they count steps.
"""
module Ties

using DataAPI
using LinearAlgebra: LinearAlgebra
using PrecompileTools: @setup_workload, @compile_workload
using Printf: Printf
using Random: Random
using Tables

export network, nodes, ties, profile, notes, sizes
export nnodes, nties, neighbours, hastie, weight, isdirected, isweighted
export Network, Scores, Partition, Measure, TiesError
export degree, strength, pagerank, components, concentration, coreness
export closeness, harmonic, betweenness, tiebetweenness, eccentricity
export eigenvector, katz, bonacich, hubs, authorities
export clustering, triangles, transitivity, triads, dyads, embeddedness, overlap
export constraint, effectivesize, efficiency, hierarchy, brokerage
export assortativity, homophily, segregation, richclub, centralisation, centralization, diversity
export hhi, gini, theil, topshare, lorenz
export reciprocity
export distance, path, distances, reach, diameter, meandistance, cutpoints, bridges
export subnetwork, giant, ego, symmetrise, symmetrize, reweight, dichotomise, dichotomize, contract
export layout, seriate
export communities, modularity, compare, cliques, coreperiphery, backbone, project, nestedness
export rca, complexity, proximity, relatedness
export similarity, equivalence, concor, blockimage

include("errors.jl")
include("threads.jl")
include("codes.jl")
include("network.jl")
include("build.jl")
include("measures.jl")
include("results.jl")
include("kernels.jl")
include("centrality.jl")
include("components.jl")
include("paths.jl")
include("spectral.jl")
include("triangles.jl")
include("holes.jl")
include("mixing.jl")
include("concentration.jl")
include("communities.jl")
include("groups.jl")
include("backbone.jl")
include("twomode.jl")
include("complexity.jl")
include("similarity.jl")
include("infomap.jl")
include("reshape.jl")
include("layout.jl")
include("describe.jl")
include("datasets.jl")
include("precompile.jl")

end
