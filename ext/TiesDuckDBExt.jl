# Networks from data in DuckDB: a table, a file or a query.
#
# DuckDB numbers the distinct endpoints in order of first appearance, joins
# the numbers back, applies `multi` to repeated pairs and sends Julia integer
# pairs, sorted. No endpoint value crosses into Julia but the node keys, once
# each, so an edge table larger than memory is fine while the network fits.
# The measures that are sums over a node's ties (degree, strength and the
# concentration indices) can be computed in DuckDB without building a network.
module TiesDuckDBExt

using Ties
using Ties: TiesError, Measure, Id, BuildReport, RowFilter, assemble, thousands, kind, opt
using DuckDB
using Tables

const Database = Union{DuckDB.DB,DuckDB.Connection}

quoted(name) = "\"" * replace(string(name), "\"" => "\"\"") * "\""

# A table's name, a file's path or SQL, as SQL.
function source_sql(query::AbstractString)
    q = strip(query)
    occursin(r"\s", q) && return String(q)
    occursin(r"\.(parquet|csv|tsv|json|ndjson)(\.gz)?$"i, q) && return "SELECT * FROM '" * replace(q, "'" => "''") * "'"
    "SELECT * FROM " * quoted(q)
end

function run(con, sql::AbstractString)
    try
        Tables.columntable(DuckDB.query(con, sql))
    catch e
        e isa DuckDB.QueryException && throw(TiesError("DuckDB: " * sprint(showerror, e)))
        rethrow()
    end
end

const COUNTER = Threads.Atomic{Int}(0)

"""
Runs `f(names)` with the edge table staged in temporary tables: the rows
numbered, the endpoints renamed `a` and `b` and the weight `w`, and the node
ids. The tables are dropped afterwards.
"""
function staged(f, db::Database, query::AbstractString, from, to, weight)
    con = db                      # temporary tables belong to the connection, so all statements use this one
    k = Threads.atomic_add!(COUNTER, 1)
    src, ids = "__ties_src_$k", "__ties_ids_$k"
    w = weight === nothing ? "" : ", " * quoted(weight) * " AS w"
    try
        DuckDB.execute(con, "CREATE TEMP TABLE $src AS SELECT row_number() OVER () AS __row, $(quoted(from)) AS a, " *
                            "$(quoted(to)) AS b$w FROM ($(source_sql(query))) AS q")
        DuckDB.execute(con, """
            CREATE TEMP TABLE $ids AS
            SELECT k, CAST(row_number() OVER (ORDER BY p) AS UINTEGER) AS id FROM (
                SELECT k, min(p) AS p FROM (
                    SELECT a AS k, 2 * __row AS p FROM $src WHERE a IS NOT NULL
                    UNION ALL
                    SELECT b AS k, 2 * __row + 1 AS p FROM $src WHERE b IS NOT NULL
                ) GROUP BY k
            )""")
        return f(con, src, ids)
    catch e
        e isa DuckDB.QueryException && throw(TiesError("DuckDB: " * sprint(showerror, e)))
        rethrow()
    finally
        try
            DuckDB.execute(con, "DROP TABLE IF EXISTS $src")
            DuckDB.execute(con, "DROP TABLE IF EXISTS $ids")
        catch
        end
    end
end

# The rows a tie can come from: both ends known, the weight known and a number.
valid(weight) = "a IS NOT NULL AND b IS NOT NULL" * (weight === nothing ? "" : " AND w IS NOT NULL AND NOT isnan(CAST(w AS DOUBLE))")

# Each pair once, its weight combined by `multi`: SQL over the staged rows.
function pairs_sql(src, ids, weight, directed::Bool, multi, loops::Bool)
    s, d = directed ? ("ia.id", "ib.id") : ("least(ia.id, ib.id)", "greatest(ia.id, ib.id)")
    filter = valid(weight) * (loops ? "" : " AND a <> b")
    agg = if weight === nothing
        multi in (:sum, :count) ? ", count(*) AS w" : ""
    elseif multi === :count
        ", count(*) AS w"
    elseif multi === :first
        ", arg_min(w, __row) AS w"
    elseif multi === :last
        ", arg_max(w, __row) AS w"
    else
        ", sum(w) AS w"
    end
    """
    SELECT $s AS s, $d AS d$agg, count(*) AS n, min(__row) AS r
    FROM $src JOIN $ids ia ON a = ia.k JOIN $ids ib ON b = ib.k
    WHERE $filter
    GROUP BY 1, 2"""
end

"""
    network(db, query; from, to, weight, directed = true, key = :node, multi, loops = true, strict = false)

A network from data in DuckDB (`DuckDB.DB` or a connection): a table's name,
a file's path (Parquet, CSV, JSON) or a query. DuckDB codes the endpoints and
combines repeated pairs; only integer pairs and the node keys reach Julia.
The rules are those of `network(table; ...)`, and tables built from the
network are named tuples of vectors.
"""
function Ties.network(db::Database, query::AbstractString; from, to, weight = nothing, directed::Bool = true, key = :node,
                      multi = nothing, loops::Bool = true, strict::Bool = false)
    multi === nothing || multi in Ties.MULTI || throw(TiesError("`multi` is :sum, :count, :first or :last; got $(repr(multi))"))
    staged(db, query, from, to, weight) do con, src, ids
        c = run(con, """
            SELECT count(*) AS rows,
                   count(*) FILTER (WHERE a IS NULL OR b IS NULL) AS miss_end,
                   $(weight === nothing ? "0" : "count(*) FILTER (WHERE a IS NOT NULL AND b IS NOT NULL AND (w IS NULL OR isnan(CAST(w AS DOUBLE))))") AS miss_w,
                   count(*) FILTER (WHERE $(valid(weight)) AND a = b) AS loops
            FROM $src""")
        rows, miss_end, miss_w, nloops = only(c.rows), only(c.miss_end), only(c.miss_w), only(c.loops)
        if strict && miss_end + miss_w > 0
            throw(TiesError("$(thousands(miss_end + miss_w)) rows have a missing endpoint or weight, and `strict = true`"))
        end
        keys = run(con, "SELECT k FROM $ids ORDER BY id").k
        n = length(keys)
        agg = "SELECT * FROM (" * pairs_sql(src, ids, weight, directed, multi, loops) * ") ORDER BY s, d"
        if multi === nothing
            rep = run(con, "SELECT s, d, n FROM ($(pairs_sql(src, ids, weight, directed, :sum, loops))) WHERE n > 1 ORDER BY r LIMIT 1")
            if !isempty(rep.s)
                total = only(run(con, "SELECT sum(n - 1) AS x FROM ($(pairs_sql(src, ids, weight, directed, :sum, loops))) WHERE n > 1").x)
                arrow = directed ? " → " : " – "
                throw(TiesError("$(thousands(total)) $(total == 1 ? "row repeats" : "rows repeat") a pair already listed, such as $(repr(keys[only(rep.s)]))$arrow$(repr(keys[only(rep.d)])); " *
                                "pass `multi = :sum`, `:count`, `:first` or `:last` to say how to combine them."))
            end
        end
        t = run(con, agg)
        s, d = Id.(t.s), Id.(t.d)
        w = hasproperty(t, :w) ? weights_of(t.w) : nothing
        validrows = sum(t.n; init = 0)
        notes = String[]
        weight === nothing && multi in (:sum, :count) && push!(notes, "weights are the number of rows for each pair (multi = :$multi, no weight column)")
        report = BuildReport(rows, miss_end, miss_w, 0, loops ? 0 : nloops, validrows - length(s), multi, Symbol(from), Symbol(to),
                             weight === nothing ? nothing : Symbol(weight), :duckdb, 0, notes)
        assemble(RowFilter(s, d, w, true), n, directed, nothing, keys, Symbol(key), Pair{Symbol,AbstractVector}[],
                 Pair{Symbol,AbstractVector}[], nothing, (Symbol(from), Symbol(to)), weight === nothing ? :weight : Symbol(weight),
                 Tables.columntable, report)
    end
end

# DuckDB sums integers as 128-bit; weights come back as the 64-bit type the core uses.
function weights_of(col)
    T = Base.nonmissingtype(eltype(col))
    T <: Union{Int128,UInt128} && return Int64[Int64(x) for x in col]
    T <: Integer && return collect(Int64, col)
    collect(T, col)
end

"""
    nodes(db, query, measures...; from, to, weight, directed = true, key = :node, multi, loops = true)

Node measures computed in DuckDB, without building a network: `degree`,
`strength` and `concentration` (indices `:hhi`, `:effective`, `:entropy` and
`:theil`), each with its `mode`. Repeated pairs are combined by `multi`
first, as `network` would. Nodes come in the order `network` would give them.
A self-tie in an undirected network counts twice, as in `degree`, here in
the concentration indices too.
"""
function Ties.nodes(db::Database, query::AbstractString, measures...; from, to, weight = nothing, directed::Bool = true,
                    key = :node, multi = nothing, loops::Bool = true)
    named = Ties.named_measures(collect(Any, measures))
    staged(db, query, from, to, weight) do con, src, ids
        if multi === nothing
            dup = run(con, "SELECT count(*) AS x FROM ($(pairs_sql(src, ids, weight, directed, :sum, loops))) WHERE n > 1").x
            only(dup) > 0 && throw(TiesError("some rows repeat a pair already listed; pass `multi` to say how to combine them"))
        end
        wexpr = weight === nothing && !(multi in (:sum, :count)) ? "1" : "w"
        pairs = pairs_sql(src, ids, weight, directed, multi === nothing ? :sum : multi, loops)
        # each tie from each end that holds it: out from s, in to d (both ways when undirected)
        sides = directed ? "SELECT s AS v, 'out' AS side, $wexpr AS w FROM p UNION ALL SELECT d AS v, 'in' AS side, $wexpr AS w FROM p" :
                           "SELECT s AS v, 'out' AS side, $wexpr AS w FROM p UNION ALL SELECT d AS v, 'out' AS side, $wexpr AS w FROM p"
        cols = String[]
        for (nm, m) in named
            push!(cols, measure_sql(m, directed) * " AS " * quoted(nm))
        end
        t = run(con, """
            WITH p AS ($pairs), e AS ($sides)
            SELECT ids.id, ids.k, $(join(cols, ", "))
            FROM $ids ids LEFT JOIN e ON e.v = ids.id
            GROUP BY ids.id, ids.k ORDER BY ids.id""")
        out = Pair{Symbol,AbstractVector}[Symbol(key) => t.k]
        for (nm, m) in named
            col = getproperty(t, nm)
            kind(m) in (:degree,) ? push!(out, nm => Int[ismissing(x) ? 0 : Int(x) for x in col]) :
                                    push!(out, nm => Float64[ismissing(x) ? NaN : Float64(x) for x in col])
        end
        NamedTuple{Tuple(first.(out))}(Tuple(last.(out)))
    end
end

function measure_sql(m::Measure, directed::Bool)
    K = kind(m)
    default = K === :concentration ? :out : :all
    mode = directed ? opt(m, :mode, default) : :all
    cond = mode === :all ? "TRUE" : "side = '$mode'"
    if K === :degree
        return "count(e.v) FILTER (WHERE $cond)"
    elseif K === :strength
        return "coalesce(sum(e.w) FILTER (WHERE $cond), 0)"
    elseif K === :concentration
        index = opt(m, :index, :hhi)
        s = "sum(e.w) FILTER (WHERE $cond)"
        sq = "sum(e.w * e.w) FILTER (WHERE $cond)"
        wlogw = "sum(CASE WHEN e.w > 0 THEN e.w * ln(e.w) ELSE 0 END) FILTER (WHERE $cond)"
        k = "count(e.v) FILTER (WHERE $cond)"
        index === :hhi && return "CASE WHEN $s > 0 THEN $sq / ($s * $s) END"
        index === :effective && return "CASE WHEN $s > 0 THEN ($s * $s) / $sq END"
        index === :entropy && return "CASE WHEN $s > 0 THEN ln($s) - $wlogw / $s END"
        index === :theil && return "CASE WHEN $s > 0 THEN ln($k) - (ln($s) - $wlogw / $s) END"
    end
    throw(TiesError("`$(m)` cannot be computed in DuckDB; build the network with `network(db, query; …)` and use `nodes(g, …)`"))
end

end
