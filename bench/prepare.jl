# Writes the benchmark's inputs as raw little-endian arrays, so that every
# library loads the same numbers without parsing text:
#
#   data/<name>.src.i32, data/<name>.dst.i32   edge endpoints, as in the source files
#   data/baci2022.{i,j,k}.i32, data/baci2022.v.f64   one year of BACI: exporter, importer, product, value
#
# Run once from bench/: julia prepare.jl

function parse_pairs(cmd, out)
    src, dst = Int32[], Int32[]
    io = open(cmd)
    buf = read(io)
    close(io)
    i, n = 1, length(buf)
    @inbounds while i <= n
        if buf[i] == UInt8('#')
            while i <= n && buf[i] != UInt8('\n'); i += 1; end
            i += 1
            continue
        end
        a = 0
        while i <= n && UInt8('0') <= buf[i] <= UInt8('9'); a = 10a + (buf[i] - UInt8('0')); i += 1; end
        while i <= n && (buf[i] == UInt8('\t') || buf[i] == UInt8(' ')); i += 1; end
        b = 0
        while i <= n && UInt8('0') <= buf[i] <= UInt8('9'); b = 10b + (buf[i] - UInt8('0')); i += 1; end
        while i <= n && buf[i] != UInt8('\n'); i += 1; end
        i += 1
        push!(src, a); push!(dst, b)
    end
    write(joinpath("data", out * ".src.i32"), src)
    write(joinpath("data", out * ".dst.i32"), dst)
    println(out, ": ", length(src), " edges")
end

function parse_baci(cmd, out)
    I, J, K = Int32[], Int32[], Int32[]
    V = Float64[]
    for (r, line) in enumerate(eachline(open(cmd)))
        r == 1 && continue                         # t,i,j,k,v,q
        f = split(line, ',')
        push!(I, parse(Int32, f[2])); push!(J, parse(Int32, f[3])); push!(K, parse(Int32, f[4])); push!(V, parse(Float64, f[5]))
    end
    for (x, nm) in ((I, "i"), (J, "j"), (K, "k"))
        write(joinpath("data", "$out.$nm.i32"), x)
    end
    write(joinpath("data", "$out.v.f64"), V)
    println(out, ": ", length(I), " rows")
end

isfile("data/livejournal.src.i32") || parse_pairs(`gunzip -c data/soc-LiveJournal1.txt.gz`, "livejournal")
isfile("data/orkut.src.i32") || parse_pairs(`gunzip -c data/com-orkut.ungraph.txt.gz`, "orkut")
isfile("data/enron.src.i32") || parse_pairs(`gunzip -c data/email-Enron.txt.gz`, "enron")
isfile("data/baci2022.i.i32") || parse_baci(`unzip -p data/BACI_HS17_V202501.zip BACI_HS17_Y2022_V202501.csv`, "baci2022")
