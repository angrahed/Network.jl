# The reference answers for milestone 3 (groups and two modes), written to
# test/data/expected_groups.csv in the layout of expected.csv: one row per
# network, measure, options and node, pair ("a|b") or statistic. Run from the
# package folder:
#
#   R_MAKEVARS_USER=$PWD/.rlib/Makevars Rscript test/R/groups.R
#
# with igraph, sna, concorR, blockmodeling, backbone, vegan and
# economiccomplexity installed in .rlib (see CLAUDE.md).

.libPaths(c(".rlib", .libPaths()))
suppressMessages(library(igraph))
for (p in c("igraph", "sna", "concorR", "blockmodeling", "backbone", "vegan", "economiccomplexity"))
  cat(p, as.character(packageVersion(p)), "\n")

out <- list()
emit <- function(net, measure, options, key, value) {
  out[[length(out) + 1]] <<- data.frame(network = net, measure = measure, options = options,
                                        key = as.character(key), value = as.numeric(value))
}

# ---- the networks, as in fixtures.R ----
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

pairkey <- function(keys, i, j) paste(keys[i], keys[j], sep = "|")
adjacency <- function(g, weighted) {
  A <- as.matrix(as_adjacency_matrix(g, attr = if (weighted) "weight" else NULL, sparse = FALSE))
  A
}

for (nm in names(nets)) {
  g <- nets[[nm]]
  keys <- V(g)$name
  n <- vcount(g)
  isdir <- is_directed(g)
  hasw <- !is.null(E(g)$weight)
  w <- if (hasw) E(g)$weight else NA

  # ---- modularity of fixed partitions ----
  mod3 <- ((seq_len(n) - 1) %% 3) + 1
  mod4 <- ((seq_len(n) - 1) %% 4) + 1
  emit(nm, "partition", "mod3", keys, mod3)
  emit(nm, "partition", "mod4", keys, mod4)
  emit(nm, "modularity", "mod3", "all", modularity(g, mod3, weights = NA))
  emit(nm, "modularity", "mod3,resolution=0.5", "all", modularity(g, mod3, weights = NA, resolution = 0.5))
  if (hasw) emit(nm, "modularity", "mod3,weighted", "all", modularity(g, mod3, weights = w))
  comp <- components(g, mode = "weak")$membership
  emit(nm, "modularity", "components", "all", modularity(g, comp, weights = NA))

  # ---- comparing partitions ----
  for (m in c("vi", "nmi", "split.join", "rand", "adjusted.rand"))
    emit(nm, "compare", paste0("mod3,mod4,", m), "all", compare(mod3, mod4, method = m))
  for (m in c("vi", "nmi", "split.join", "rand", "adjusted.rand"))
    emit(nm, "compare", paste0("mod3,components,", m), "all", compare(mod3, comp, method = m))

  if (!isdir) {
    # ---- the best modularity igraph finds ----
    if (n <= 40) emit(nm, "optimal_modularity", "", "all", modularity(cluster_optimal(g, weights = NA)))
    best <- -Inf
    for (s in 1:100) {
      set.seed(s)
      r <- cluster_leiden(g, objective_function = "modularity", weights = NA, n_iterations = -1)
      best <- max(best, modularity(g, membership(r), weights = NA))
      set.seed(s)
      r <- cluster_louvain(g, weights = NA)
      best <- max(best, modularity(g, membership(r), weights = NA))
    }
    emit(nm, "best_modularity", "leiden,louvain", "all", best)
    if (hasw) {
      best <- -Inf
      for (s in 1:100) {
        set.seed(s)
        r <- cluster_leiden(g, objective_function = "modularity", weights = w, n_iterations = -1)
        best <- max(best, modularity(g, membership(r), weights = w))
      }
      emit(nm, "best_modularity", "leiden,weighted", "all", best)
    }

    # ---- Girvan and Newman ----
    eb <- cluster_edge_betweenness(g, weights = NA, modularity = TRUE)
    emit(nm, "girvannewman", "membership", keys, membership(eb))
    emit(nm, "girvannewman", "modularity", "all", max(eb$modularity))
  }

  # ---- Infomap (with teleportation, on every network) ----
  set.seed(1)
  # without e.weights, cluster_infomap would read the weight attribute
  im <- cluster_infomap(g, e.weights = rep(1, ecount(g)), nb.trials = 10)
  emit(nm, "infomap", "membership", keys, membership(im))
  emit(nm, "infomap", "codelength", "all", im$codelength)
  if (hasw) {
    set.seed(1)
    im <- cluster_infomap(g, e.weights = w, nb.trials = 10)
    emit(nm, "infomap", "membership,weighted", keys, membership(im))
    emit(nm, "infomap", "codelength,weighted", "all", im$codelength)
  }

  # ---- cliques ----
  cl <- max_cliques(g, min = 3)
  for (c in cl) emit(nm, "cliques", "min=3", paste(sort(keys[as.integer(c)]), collapse = "|"), length(c))
  emit(nm, "cliques_count", "min=1", "all", count_max_cliques(g, min = 1))

  # ---- similarity of neighbourhoods ----
  modes <- if (isdir) c("all", "out", "in") else c("all")
  for (md in modes) {
    for (m in c("jaccard", "dice", "invlogweighted")) {
      S <- similarity(g, method = m, mode = md)
      for (i in 1:(n - 1)) for (j in (i + 1):n) if (S[i, j] > 0) emit(nm, "similarity", paste0(m, ",", md), pairkey(keys, i, j), S[i, j])
    }
  }
  if (isdir) {
    # igraph's invlogweighted with mode = "all" counts a pair tied both ways twice; on the
    # collapsed undirected network each neighbour counts once, as in Ties
    S <- similarity(as_undirected(g, mode = "collapse"), method = "invlogweighted")
    for (i in 1:(n - 1)) for (j in (i + 1):n) if (S[i, j] > 0) emit(nm, "similarity", "invlogweighted,collapsed", pairkey(keys, i, j), S[i, j])
  }

  # ---- structural and regular equivalence ----
  A <- adjacency(g, hasw)
  S <- sna::sedist(A, method = "correlation")
  for (i in 1:(n - 1)) for (j in (i + 1):n) emit(nm, "similarity", "correlation", pairkey(keys, i, j), S[i, j])
  for (m in c("hamming", "euclidean")) {
    eq <- sna::equiv.clust(A, equiv.fun = sna::sedist, method = m, cluster.method = "complete", mode = if (isdir) "digraph" else "graph")
    for (k in c(2, 3, 4)) emit(nm, "equivalence", paste0(m, ",k=", k), keys, cutree(eq$cluster, k = k))
  }
  if (n <= 60) {
    E <- blockmodeling::REGE(A, iter = 3)$E
    for (i in 1:(n - 1)) for (j in (i + 1):n) emit(nm, "similarity", "regular", pairkey(keys, i, j), E[i, j])
    h <- hclust(as.dist(1 - E), method = "complete")
    for (k in c(2, 3)) emit(nm, "equivalence", paste0("regular,k=", k), keys, cutree(h, k = k))
  }

  # ---- CONCOR and the block image ----
  rownames(A) <- colnames(A) <- keys
  for (s in 1:2) {
    cc <- suppressWarnings(concorR::concor(list(A), nsplit = s))
    emit(nm, "concor", paste0("splits=", s), cc$vertex, cc$block)
  }
  bm <- sna::blockmodel(A, ec = mod3)$block.model
  for (i in 1:3) for (j in 1:3) emit(nm, "blockimage", "mod3", paste(i, j, sep = "|"), bm[i, j])

  # ---- backbones ----
  if (hasw) {
    W <- A
    diag(W) <- 0
    p <- backbone:::.disparity(W, FALSE, FALSE)$upper
    el <- as_edgelist(g, names = FALSE)
    for (e in seq_len(nrow(el))) {
      i <- el[e, 1]; j <- el[e, 2]
      if (i != j) emit(nm, "disparity", "pvalue", pairkey(keys, i, j), p[i, j])
    }
    kept <- suppressMessages(backbone::backbone_from_weighted(W, model = "disparity", alpha = 0.05))
    emit(nm, "disparity", "kept,alpha=0.05", "all", sum(kept != 0) / (if (isdir) 1 else 2))
    if (!isdir) emit(nm, "spanningtree", "weight", "all", sum(E(mst(g, weights = -w))$weight))
  }
}

# ---- two modes: nestedness ----
sw <- read.csv("test/data/southernwomen.csv")
Msw <- as.matrix(table(factor(sw$woman, levels = unique(sw$woman)), factor(sw$event, levels = unique(sw$event))))
nd <- vegan::nestednodf(Msw)$statistic
emit("southernwomen", "nestedness", "", c("columns", "rows", "nodf"), nd)

trade <- read.csv("test/data/trade.csv")
X <- as.matrix(xtabs(value ~ country, data = trade)); X <- NULL
Mt <- with(trade, tapply(value, list(factor(country, levels = unique(country)), factor(product, levels = unique(product))), sum))
Mt[is.na(Mt)] <- 0
nd <- vegan::nestednodf((Mt > 0) * 1)$statistic
emit("trade", "nestedness", "", c("columns", "rows", "nodf"), nd)

# ---- economic complexity: fitness ----
bi <- economiccomplexity::balassa_index(trade, country = "country", product = "product", value = "value")
for (it in c(20, 100)) {
  fm <- economiccomplexity::complexity_measures(bi, method = "fitness", iterations = it)
  emit("trade", "fitness", paste0("iterations=", it), names(fm$complexity_index_country), fm$complexity_index_country)
  emit("trade", "fitness_product", paste0("iterations=", it), names(fm$complexity_index_product), fm$complexity_index_product)
}

res <- do.call(rbind, out)
write.csv(res, "test/data/expected_groups.csv", row.names = FALSE)
cat(nrow(res), "values written\n")
