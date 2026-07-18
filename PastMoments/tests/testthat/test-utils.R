test_that("make_tips_contemporaneous extends selected terminal branches", {
    tree <- ape::read.tree(text = "((a:1,b:0.5):1,(c:0.25,d:1):1);")
    original_lengths <- tree$edge.length

    result <- make_tips_contemporaneous(tree, c("b", "c", "d"))
    report <- attr(result, "contemporaneous_tips")

    expect_s3_class(result, "phylo")
    expect_equal(report$tip, c("b", "c", "d"))
    expect_equal(report$old_time, c(1.5, 1.25, 2))
    expect_equal(report$new_time, rep(2, 3))
    expect_equal(report$terminal_edge_change, c(0.5, 0.75, 0))

    selected_edges <- match(match(c("b", "c", "d"), tree$tip.label),
                            tree$edge[, 2])
    expect_equal(result$edge.length[-selected_edges],
                 original_lengths[-selected_edges])
})


test_that("make_tips_contemporaneous accepts indices and an explicit target", {
    tree <- ape::read.tree(text = "((a:1,b:0.5):1,(c:0.25,d:1):1);")

    result <- make_tips_contemporaneous(tree, c(1L, 2L), target_time = 1.75)
    report <- attr(result, "contemporaneous_tips")

    expect_equal(report$tip, c("a", "b"))
    expect_equal(report$new_time, c(1.75, 1.75))
    expect_equal(result$edge.length[match(1:2, result$edge[, 2])],
                 c(0.75, 0.75))
})


test_that("make_tips_contemporaneous validates tips and target time", {
    tree <- example_tree()

    expect_error(make_tips_contemporaneous(tree, "missing"),
                 "Unknown tip labels")
    expect_error(make_tips_contemporaneous(tree, 0L),
                 "between 1 and the number of tips")
    expect_error(make_tips_contemporaneous(tree, "a", target_time = 0.5),
                 "precedes the parent node")
})
