#!/bin/sh
# Runs every benchmark in a fresh process and appends a line per run to
# results/results.csv: tool, threads, dataset, task, seconds (first call, second
# call), peak resident memory in bytes, and a summary of the answer.
# Run from bench/ after `julia prepare.jl`; a run longer than 30 minutes is cut off.
cd "$(dirname "$0")"
OUT=results/results.csv
[ -f "$OUT" ] || echo "tool,threads,dataset,task,first,second,peak_bytes,summary" > "$OUT"

one() {   # one <tool> <threads> <dataset> <task>
    case $1 in
        ties) cmd="julia --project=. -t $2 julia/ties.jl $3 $4" ;;
        graphs) cmd="julia --project=. julia/graphs.jl $3 $4" ;;
        *) cmd=".venv/bin/python python/bench.py $1 $2 $3 $4" ;;
    esac
    log=$(mktemp)
    # the cap is on the measured process itself (perl's alarm survives its exec), so a capped run leaves nothing behind
    /usr/bin/time -l perl -e 'alarm 1800; exec @ARGV' $cmd > "$log" 2>&1
    peak=$(grep "maximum resident set size" "$log" | awk '{print $1}')
    line=$(grep "^RESULT," "$log" | sed 's/^RESULT,//')
    if [ -z "$line" ]; then
        line="$1,$2,$3,$4,,,failed: $(grep -v 'RESULT' "$log" | grep -i -m1 -E 'error|killed|alarm' | tr ',' ';')"
        echo "$line" | awk -F, -v p="$peak" 'BEGIN{OFS=","} {print $1,$2,$3,$4,$5,$6,p,$7}' >> "$OUT"
    else
        echo "$line" | awk -F, -v p="$peak" 'BEGIN{OFS=","} {print $1,$2,$3,$4,$5,$6,p,$7}' >> "$OUT"
    fi
    echo "$1 $2 $3 $4: $(tail -1 $OUT)"
    rm -f "$log"
}

for ds in ${DATASETS:-livejournal orkut}; do
    for task in load memory build pagerank components coreness transitivity bfs; do
        one ties 1 $ds $task
        one ties 8 $ds $task
        one networkit 1 $ds $task
        one networkit 8 $ds $task
        one igraph 1 $ds $task
        one graphs 1 $ds $task
    done
done
for task in load build betweenness closeness pagerank components transitivity; do
    one ties 1 enron $task
    one ties 8 enron $task
    one networkit 1 enron $task
    one networkit 8 enron $task
    one igraph 1 enron $task
    one graphs 1 enron $task
    one networkx 1 enron $task
done
for task in load memory build; do
    one ties 1 baci2022 $task
    one ties 8 baci2022 $task
    one igraph 1 baci2022 $task
    one networkx 1 baci2022 $task
done
