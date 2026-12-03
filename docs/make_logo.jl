# Writes docs/src/assets/logo.svg. Run from the repository root:  julia docs/make_logo.jl
#
# A network of twelve nodes in three communities, green, red and purple, placed as the Julia
# dots are, with a blue broker between them. Ties within a community are strong and drawn
# thick; ties between communities are blue and thinner. A node's area grows with its
# betweenness, computed here by Brandes' algorithm, so the broker is the largest.
using Printf

const DARK = Dict(:blue => "#4063D8", :green => "#389826", :red => "#CB3C33", :purple => "#9558B2")
const LIGHT = Dict(:blue => "#6682DF", :green => "#60AD51", :red => "#D5635C", :purple => "#AA79C1")
const NODES = [(250, 270, :blue),                                                 # the broker
               (262, 160, :green), (170, 92, :green), (318, 58, :green), (384, 146, :green),
               (148, 320, :red), (62, 258, :red), (70, 392, :red), (176, 440, :red),
               (362, 344, :purple), (452, 296, :purple), (436, 430, :purple)]
const TIES = [(1, 2), (1, 6), (1, 10),                                            # the broker's
              (2, 3), (2, 4), (3, 4), (2, 5), (4, 5),
              (6, 7), (6, 8), (7, 8), (6, 9), (8, 9),
              (10, 11), (10, 12), (11, 12),
              (9, 12)]                                                            # red to purple
const STRONG, WEAK = 14, 9          # stroke widths of ties within and between communities
const RMIN, RSPAN = 18, 22          # a node's radius is RMIN + RSPAN·√(betweenness / largest)

f(x) = @sprintf("%.1f", x)

function betweenness(n, ties)
    adj = [Int[] for _ in 1:n]
    for (a, b) in ties
        push!(adj[a], b); push!(adj[b], a)
    end
    score = zeros(n)
    for s in 1:n
        dist = fill(-1, n); dist[s] = 0
        paths = zeros(n); paths[s] = 1
        preds = [Int[] for _ in 1:n]
        queue, order = [s], Int[]
        while !isempty(queue)
            v = popfirst!(queue); push!(order, v)
            for w in adj[v]
                dist[w] < 0 && (dist[w] = dist[v] + 1; push!(queue, w))
                dist[w] == dist[v] + 1 && (paths[w] += paths[v]; push!(preds[w], v))
            end
        end
        δ = zeros(n)
        for w in reverse(order), v in preds[w]
            δ[v] += paths[v] / paths[w] * (1 + δ[w])
        end
        for v in 1:n
            v != s && (score[v] += δ[v])
        end
    end
    return score ./ 2
end

function logo()
    b = betweenness(length(NODES), TIES)
    radius = [RMIN + RSPAN * sqrt(x / maximum(b)) for x in b]
    # centre the drawing, nodes included
    x0, x1 = extrema(vcat([n[1] - r for (n, r) in zip(NODES, radius)], [n[1] + r for (n, r) in zip(NODES, radius)]))
    y0, y1 = extrema(vcat([n[2] - r for (n, r) in zip(NODES, radius)], [n[2] + r for (n, r) in zip(NODES, radius)]))
    dx, dy = 256 - (x0 + x1) / 2, 256 - (y0 + y1) / 2
    at(i) = (NODES[i][1] + dx, NODES[i][2] + dy)

    io = IOBuffer()
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" role="img" aria-labelledby="title desc">""")
    println(io, """  <title id="title">Ties.jl</title>""")
    println(io, """  <desc id="desc">A network of twelve nodes in three communities, green, red and purple, placed as """ *
                """the Julia dots are. Ties within a community are thick, strong ties; the ties between communities """ *
                """are blue and thinner. Each node's size grows with its betweenness centrality, so the blue broker """ *
                """in the middle, through which the communities reach one another, is the largest.</desc>""")
    println(io, """  <!-- Written by docs/make_logo.jl; change the network there. -->""")
    println(io, """  <g fill="none" stroke-linecap="round">""")
    println(io, """    <!-- Ties within each community. -->""")
    for c in (:green, :red, :purple)
        d = join(("M$(f(at(a)[1])) $(f(at(a)[2]))L$(f(at(z)[1])) $(f(at(z)[2]))"
                  for (a, z) in TIES if NODES[a][3] == NODES[z][3] == c), " ")
        println(io, """    <path d="$d" stroke="$(DARK[c])" stroke-width="$STRONG"/>""")
    end
    println(io, """    <!-- Ties between communities. -->""")
    d = join(("M$(f(at(a)[1])) $(f(at(a)[2]))L$(f(at(z)[1])) $(f(at(z)[2]))"
              for (a, z) in TIES if NODES[a][3] != NODES[z][3]), " ")
    println(io, """    <path d="$d" stroke="$(DARK[:blue])" stroke-width="$WEAK"/>""")
    println(io, "  </g>")
    println(io, """  <!-- Nodes, sized by betweenness: the broker, then each community's. -->""")
    for c in (:blue, :green, :red, :purple)
        println(io, """  <g fill="$(LIGHT[c])" stroke="$(DARK[c])" stroke-width="7">""")
        for i in eachindex(NODES)
            NODES[i][3] == c && println(io, """    <circle cx="$(f(at(i)[1]))" cy="$(f(at(i)[2]))" r="$(f(radius[i]))"/>""")
        end
        println(io, "  </g>")
    end
    println(io, "</svg>")
    return String(take!(io))
end

write(joinpath(@__DIR__, "src", "assets", "logo.svg"), logo())
