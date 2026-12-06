test_that("test_differential_linkages runs", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]

    out <- test_differential_linkages(
        link_summary = tiny_linkage_summary,
        cluster = clust,
        group.by = "group",
        linkage = "rec"
    )

    expect_s3_class(out, "data.frame")
})

test_that("test_differential_linkages runs with > 2 groups", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]
    tiny_linksum3 <- tiny_linkage_summary
    tiny_linksum3@subject_meta$group2 <- c("A", "B", "C")

    expect_no_error(out <- test_differential_linkages(
        link_summary = tiny_linksum3,
        cluster = clust,
        group.by = "group2",
        linkage = "rec"
    ))

    expect_s3_class(out, "data.frame")
    expect_all_equal(out$odds.ratio, NA_real_)
})

test_that("test_differential_linkages defaults to include all subjects", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]

    out_full <- test_differential_linkages(
        link_summary = tiny_linkage_summary,
        cluster = clust,
        group.by = "group",
        linkage = "rec"
    )
    out_restricted <- test_differential_linkages(
        link_summary = tiny_linkage_summary,
        cluster = clust,
        group.by = "group",
        linkage = "rec",
        subject_names = c("dom1", "dom2", "dom3")
    )

    expect_equal(out_full, out_restricted)
    expect_equal(out_full$total_n, c(3, 3))
    expect_equal(out_full$A_n, c(2, 2))
    expect_equal(out_full$B_n, c(1, 1))
})

test_that("test_differential_linkages counts reflect only the included subjects, not the full link_summary", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]
    tiny_linksum3 <- tiny_linkage_summary
    tiny_linksum3@subject_meta$group2 <- c("A", "B", "C")

    out <- test_differential_linkages(
        link_summary = tiny_linksum3,
        cluster = clust,
        group.by = "group2",
        linkage = "rec",
        subject_names = c("dom1", "dom2")
    )

    expect_equal(out$total_n, c(2, 2))
    expect_equal(out$A_n, c(1, 1))
    expect_equal(out$B_n, c(1, 1))
    expect_false("C_n" %in% colnames(out))
})

test_that("test_differential_linkages errors when subject_names leaves fewer than 2 groups", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]

    expect_error(
        test_differential_linkages(
            link_summary = tiny_linkage_summary,
            cluster = clust,
            group.by = "group",
            linkage = "rec",
            subject_names = c("dom1", "dom2")
        ),
        "At least 2 groups"
    )
})

test_that("test_differential_linkages errors on subject_names not present in link_summary", {
    clust <- names(tiny_linkage_summary@subject_linkages[[1]])[1]

    expect_error(
        test_differential_linkages(
            link_summary = tiny_linkage_summary,
            cluster = clust,
            group.by = "group",
            linkage = "rec",
            subject_names = c("dom1", "bogus")
        ),
        "bogus"
    )
})

test_that("test_differential_linkages returns expected results when no features exist for linkage", {
    missing_links <- tiny_linkage_summary
    missing_links@subject_linkages <- lapply(missing_links@subject_linkages, FUN = function(x) {
        x[[1]][["rec"]] <- character(0)
        return(x)
    })

    expect_no_error(missing_diff <- test_differential_linkages(
        link_summary = missing_links,
        cluster = names(tiny_linkage_summary@subject_linkages[[1]])[1],
        group.by = "group",
        linkage = "rec"
    ))

    full_diff <- test_differential_linkages(
        link_summary = tiny_linkage_summary,
        cluster = names(tiny_linkage_summary@subject_linkages[[1]])[1],
        group.by = "group",
        linkage = "rec"
    )
    # an empty result has the same columns, in the same order and of the same class, as a non-empty one
    expect_shape(missing_diff, dim = c(0, ncol(full_diff)))
    expect_identical(lapply(missing_diff, class), lapply(full_diff, class))
    expect_true(all(is.na(missing_diff[1 , ])))
    })
