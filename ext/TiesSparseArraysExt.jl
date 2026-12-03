# Networks to and from sparse matrices.
module TiesSparseArraysExt

using Ties
using Ties: Network, Id, nnodes, outrange, TiesError
using SparseArrays: SparseArrays, SparseMatrixCSC, AbstractSparseMatrix, sparse, findnz

"""
    sparse(g)

The adjacency matrix of `g`: entry (i, j) is the weight of the tie from node i
to node j (1 in an unweighted network), nodes in the network's order. An
undirected network gives a symmetric matrix.
"""
function SparseArrays.sparse(g::Network)
    n = nnodes(g)
    I = Ties.entry_sources(g)
    J = g.outnbr
    V = g.outw === nothing ? ones(Int, length(J)) : copy(g.outw)
    sparse(Int.(I), Int.(J), V, n, n)
end

"""
    network(A::AbstractSparseMatrix; keys, key, directed)

A network from an adjacency matrix: a tie from i to j wherever `A[i, j]` is
not zero, weighted by it unless every entry is 1. A symmetric matrix gives an
undirected network unless `directed = true`.
"""
function Ties.network(A::AbstractSparseMatrix; keys = nothing, key = :node, directed = nothing)
    I, J, V = findnz(A)
    Ties.from_matrix(I, J, V, size(A), keys, key, directed, A == transpose(A))
end

end
