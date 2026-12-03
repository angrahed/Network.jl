# igraph's and sna's answers for the test networks, written to
# test/data/expected.csv: one row per network, measure, options and node (or
# tie, or statistic). Run from the package folder:
#
#   R_MAKEVARS_USER=$PWD/.rlib/Makevars Rscript test/R/fixtures.R
#
# with igraph and sna installed in .rlib (see CLAUDE.md).

.libPaths(c(".rlib", .libPaths()))
suppressMessages(library(igraph))   # sna is called as sna:: only: it masks degree, betweenness and closeness
cat("igraph", as.character(packageVersion("igraph")), "sna", as.character(packageVersion("sna")), "\n")

out <- list()
emit <- function(net, measure, options, key, value) {
  out[[length(out) + 1]] <<- data.frame(network = net, measure = measure, options = options,
                                        key = as.character(key), value = as.numeric(value))
}

# ---- the networks ----
karate <- make_graph("Zachary")
V(karate)$name <- as.character(1:34)

fam <- c("Acciaiuoli", "Albizzi", "Barbadori", "Bischeri", "Castellani", "Ginori", "Guadagni", "Lamberteschi",
         "Medici", "Pazzi", "Peruzzi", "Pucci", "Ridolfi", "Salviati", "Strozzi", "Tornabuoni")
fe <- read.csv(text = "a,b
Acciaiuoli,Medici
Albizzi,Ginori
Albizzi,Guadagni
Albizzi,Medici
Barbadori,Castellani
Barbadori,Medici
Bischeri,Guadagni
Bischeri,Peruzzi
Bischeri,Strozzi
Castellani,Peruzzi
Castellani,Strozzi
Guadagni,Lamberteschi
Guadagni,Tornabuoni
Medici,Ridolfi
Medici,Salviati
Medici,Tornabuoni
Pazzi,Salviati
Peruzzi,Strozzi
Ridolfi,Strozzi
Ridolfi,Tornabuoni")
florentine <- graph_from_data_frame(fe, directed = FALSE, vertices = data.frame(name = fam))

d <- read.csv("test/data/directed.csv", colClasses = c("character", "character", "numeric"))
directed <- graph_from_data_frame(d, directed = TRUE)
u <- read.csv("test/data/undirected.csv")
un <- read.csv("test/data/undirected_nodes.csv")
u$a <- as.character(u$a); u$b <- as.character(u$b); un$id <- as.character(un$id)
undirected <- graph_from_data_frame(u[, c("a", "b", "w")], directed = FALSE, vertices = un)
E(undirected)$weight <- E(undirected)$w

nets <- list(karate = karate, florentine = florentine, directed = directed, undirected = undirected)

first_appearance <- function(m) match(m, unique(m))
edge_keys <- function(g) { e <- as_edgelist(g); paste(e[, 1], e[, 2], sep = "|") }

for (nm in names(nets)) {
  g <- nets[[nm]]
  keys <- V(g)$name
  isdir <- is_directed(g)
  hasw <- !is.null(E(g)$weight)
  w <- if (hasw) E(g)$weight else NULL
  modes <- if (isdir) c("out", "in", "all") else c("all")

  # ---- M0 ----
  for (md in modes) {
    emit(nm, "degree", md, keys, degree(g, mode = md))
    if (hasw) emit(nm, "strength", md, keys, strength(g, mode = md, weights = w))
  }
  emit(nm, "pagerank", "unweighted", keys, page_rank(g, weights = NA)$vector)
  if (hasw) emit(nm, "pagerank", "weighted", keys, page_rank(g, weights = w)$vector)
  emit(nm, "pagerank", "damping=0.7", keys, page_rank(g, damping = 0.7, weights = NA)$vector)
  pers <- rep(0, vcount(g)); pers[1:5] <- c(1, 2, 3, 4, 5)
  emit(nm, "pagerank", "personal", keys, page_rank(g, personalized = pers, weights = NA)$vector)
  emit(nm, "components", "weak", keys, first_appearance(components(g, mode = "weak")$membership))
  if (isdir) emit(nm, "components", "strong", keys, first_appearance(components(g, mode = "strong")$membership))
  emit(nm, "density", "", "", edge_density(g))
  emit(nm, "reciprocity", "", "", reciprocity(g))

  # ---- M1: centrality ----
  for (md in modes) {
    emit(nm, "closeness", md, keys, closeness(g, mode = md, weights = NA))
    emit(nm, "harmonic", md, keys, harmonic_centrality(g, mode = md, weights = NA))
    emit(nm, "eccentricity", md, keys, eccentricity(g, mode = md, weights = NA))   # igraph would read the weights as lengths
    emit(nm, "coreness", md, keys, coreness(g, mode = md))
    if (hasw) emit(nm, "closeness", paste0(md, ",cost=inv"), keys, closeness(g, mode = md, weights = 1 / w))
  }
  emit(nm, "betweenness", "", keys, betweenness(g, directed = TRUE, weights = NA))
  if (hasw) emit(nm, "betweenness", "cost=inv", keys, betweenness(g, directed = TRUE, weights = 1 / w))
  if (hasw) emit(nm, "betweenness", "cost=weight", keys, betweenness(g, directed = TRUE, weights = w))
  emit(nm, "tiebetweenness", "", edge_keys(g), edge_betweenness(g, directed = TRUE, weights = NA))
  if (hasw) emit(nm, "tiebetweenness", "cost=inv", edge_keys(g), edge_betweenness(g, directed = TRUE, weights = 1 / w))
  if (components(g)$no == 1 || !isdir) {
    emit(nm, "eigenvector", "unweighted", keys, eigen_centrality(g, directed = TRUE, weights = NA)$vector)
    if (hasw) emit(nm, "eigenvector", "weighted", keys, eigen_centrality(g, directed = TRUE, weights = w)$vector)
  }
  emit(nm, "katz", "alpha=0.1", keys, alpha_centrality(g, alpha = 0.1, exo = 1, weights = NA))
  emit(nm, "bonacich", "beta=0.1", keys, power_centrality(g, exponent = 0.1, rescale = FALSE))
  emit(nm, "bonacich", "beta=-0.1", keys, power_centrality(g, exponent = -0.1, rescale = FALSE))
  emit(nm, "hubs", "unweighted", keys, hits_scores(g, weights = NA)$hub)
  emit(nm, "authorities", "unweighted", keys, hits_scores(g, weights = NA)$authority)
  if (hasw) emit(nm, "hubs", "weighted", keys, hits_scores(g, weights = w)$hub)

  # ---- M1: triangles, clustering, censuses ----
  emit(nm, "clustering", "", keys, transitivity(g, type = "local"))
  if (hasw && !isdir) emit(nm, "clustering", "barrat", keys, transitivity(g, type = "barrat", weights = w))
  emit(nm, "transitivity", "", "", transitivity(g, type = "global"))
  emit(nm, "triangles", "", keys, count_triangles(g))
  if (isdir) {
    tc <- triad_census(g)
    emit(nm, "triads", "", c("003", "012", "102", "021D", "021U", "021C", "111D", "111U", "030T", "030C", "201",
                             "120D", "120U", "120C", "210", "300"), tc)
    dc <- dyad_census(g)
    emit(nm, "dyads", "", c("mutual", "asymmetric", "null"), c(dc$mut, dc$asym, dc$null))
  }

  # ---- M1: structural holes ----
  emit(nm, "constraint", "unweighted", keys, constraint(g, weights = rep(1, ecount(g))))
  if (hasw) emit(nm, "constraint", "weighted", keys, constraint(g, weights = w))

  # ---- M1: mixing ----
  emit(nm, "assortativity", "degree", "", assortativity_degree(g, directed = TRUE))
  if (nm == "undirected") {
    emit(nm, "assortativity", "size", "", assortativity(g, V(g)$size, directed = TRUE))
    emit(nm, "assortativity", "group", "", assortativity_nominal(g, as.integer(factor(V(g)$group)), directed = TRUE))
  }

  # ---- M1: paths ----
  emit(nm, "meandistance", "", "", mean_distance(g, directed = TRUE, unconnected = TRUE, weights = NA))
  emit(nm, "diameter", "", "", diameter(g, directed = TRUE, unconnected = TRUE, weights = NA))
  if (hasw) emit(nm, "diameter", "cost=inv", "", diameter(g, directed = TRUE, unconnected = TRUE, weights = 1 / w))
  D <- distances(g, mode = "out", weights = NA)
  emit(nm, "distance", "", paste(rep(keys, times = vcount(g)), rep(keys, each = vcount(g)), sep = "|"), as.vector(D))
  if (hasw) {
    Dw <- distances(g, mode = "out", weights = 1 / w)
    emit(nm, "distance", "cost=inv", paste(rep(keys, times = vcount(g)), rep(keys, each = vcount(g)), sep = "|"), as.vector(Dw))
  }
  ap <- articulation_points(g)
  emit(nm, "cutpoints", "", keys, as.integer(seq_len(vcount(g)) %in% as.integer(ap)))
  br <- bridges(g)
  emit(nm, "bridges", "", edge_keys(g), as.integer(seq_len(ecount(g)) %in% as.integer(br)))

  # ---- M1: centralisation (normalised, as igraph's centr_* functions) ----
  emit(nm, "centralisation", "degree", "", centr_degree(g, mode = "all", loops = FALSE, normalized = TRUE)$centralization)
  if (!isdir) {
    emit(nm, "centralisation", "betweenness", "", centr_betw(g, directed = FALSE, normalized = TRUE)$centralization)
    emit(nm, "centralisation", "closeness", "", centr_clo(g, mode = "all", normalized = TRUE)$centralization)
  }
}

# ---- sna: brokerage (Gould and Fernandez) on the directed network ----
g <- directed
groups <- (as.integer(sub("n", "", V(g)$name)) %% 3) + 1
A <- as.matrix(as_adjacency_matrix(g, sparse = FALSE))
b <- sna::brokerage(A, groups)
roles <- c("w_I", "w_O", "b_IO", "b_OI", "b_O")
for (r in roles) emit("directed", "brokerage", r, V(g)$name, b$raw.nli[, r])

res <- do.call(rbind, out)
write.csv(res, "test/data/expected.csv", row.names = FALSE)
cat(nrow(res), "rows written\n")
