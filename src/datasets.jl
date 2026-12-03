# The textbook networks, for examples and tests.

const KARATE = [(1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7), (1, 8), (1, 9), (1, 11), (1, 12), (1, 13), (1, 14), (1, 18),
    (1, 20), (1, 22), (1, 32), (2, 3), (2, 4), (2, 8), (2, 14), (2, 18), (2, 20), (2, 22), (2, 31), (3, 4), (3, 8), (3, 28),
    (3, 29), (3, 33), (3, 10), (3, 9), (3, 14), (4, 8), (4, 13), (4, 14), (5, 7), (5, 11), (6, 7), (6, 11), (6, 17), (7, 17),
    (9, 31), (9, 33), (9, 34), (10, 34), (14, 34), (15, 33), (15, 34), (16, 33), (16, 34), (19, 33), (19, 34), (20, 34),
    (21, 33), (21, 34), (23, 33), (23, 34), (24, 26), (24, 28), (24, 33), (24, 34), (24, 30), (25, 26), (25, 28), (25, 32),
    (26, 32), (27, 30), (27, 34), (28, 34), (29, 32), (29, 34), (30, 33), (30, 34), (31, 33), (31, 34), (32, 33), (32, 34),
    (33, 34)]

"""
    Ties.karate()

Zachary's karate club (1977): 34 members of a university club, with a tie
between two who met outside it, 78 ties in all. Undirected; members are
numbered 1 to 34 as in igraph's `make_graph("Zachary")`, from which the ties
were copied.
"""
function karate()
    t = (a = first.(KARATE), b = last.(KARATE))
    network(t; from = :a, to = :b, directed = false, key = :member)
end

const FLORENTINE = [("Acciaiuoli", "Medici"), ("Albizzi", "Ginori"), ("Albizzi", "Guadagni"), ("Albizzi", "Medici"),
    ("Barbadori", "Castellani"), ("Barbadori", "Medici"), ("Bischeri", "Guadagni"), ("Bischeri", "Peruzzi"),
    ("Bischeri", "Strozzi"), ("Castellani", "Peruzzi"), ("Castellani", "Strozzi"), ("Guadagni", "Lamberteschi"),
    ("Guadagni", "Tornabuoni"), ("Medici", "Ridolfi"), ("Medici", "Salviati"), ("Medici", "Tornabuoni"),
    ("Pazzi", "Salviati"), ("Peruzzi", "Strozzi"), ("Ridolfi", "Strozzi"), ("Ridolfi", "Tornabuoni")]

const FAMILIES = ["Acciaiuoli", "Albizzi", "Barbadori", "Bischeri", "Castellani", "Ginori", "Guadagni", "Lamberteschi",
    "Medici", "Pazzi", "Peruzzi", "Pucci", "Ridolfi", "Salviati", "Strozzi", "Tornabuoni"]

"""
    Ties.florentine()

Padgett's marriages among sixteen Florentine families of the early fifteenth
century: 20 undirected ties. The Pucci married into none of the others and are
kept as a node with no ties (NetworkX's copy leaves them out). Families are in
alphabetical order.
"""
function florentine()
    t = (a = first.(FLORENTINE), b = last.(FLORENTINE))
    network(t; from = :a, to = :b, directed = false, nodes = (family = FAMILIES,), key = :family)
end

const SOUTHERN_WOMEN = [
    "Evelyn Jefferson" => [1, 2, 3, 4, 5, 6, 8, 9], "Laura Mandeville" => [1, 2, 3, 5, 6, 7, 8],
    "Theresa Anderson" => [2, 3, 4, 5, 6, 7, 8, 9], "Brenda Rogers" => [1, 3, 4, 5, 6, 7, 8],
    "Charlotte McDowd" => [3, 4, 5, 7], "Frances Anderson" => [3, 5, 6, 8], "Eleanor Nye" => [5, 6, 7, 8],
    "Pearl Oglethorpe" => [6, 8, 9], "Ruth DeSand" => [5, 7, 8, 9], "Verne Sanderson" => [7, 8, 9, 12],
    "Myra Liddel" => [8, 9, 10, 12], "Katherina Rogers" => [8, 9, 10, 12, 13, 14],
    "Sylvia Avondale" => [7, 8, 9, 10, 12, 13, 14], "Nora Fayette" => [6, 7, 9, 10, 11, 12, 13, 14],
    "Helen Lloyd" => [7, 8, 10, 11, 12], "Dorothy Murchison" => [8, 9], "Olivia Carleton" => [9, 11],
    "Flora Price" => [9, 11]]

"""
    Ties.southernwomen()

Davis, Gardner and Gardner's Southern Women (1941): 18 women of Natchez,
Mississippi, and the 14 social events of 1935 each attended, 89 ties. A
two-mode network with modes `woman` and `event`; events are named E1 to E14,
as in NetworkX's `davis_southern_women_graph`, from which the ties were copied.
"""
function southernwomen()
    woman = String[]
    event = String[]
    for (w, es) in SOUTHERN_WOMEN, e in es
        push!(woman, w)
        push!(event, "E$e")
    end
    network((woman = woman, event = event); modes = (:woman, :event))
end
