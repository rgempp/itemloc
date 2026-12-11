# Builds the two example data sets of the package from the copies that the
# 'mirt' package distributes under GPL (>= 3). Run from the package root:
#   Rscript data-raw/datasets.R
# The data are small and are saved in the version 2 format, so the package
# does not need R (>= 3.5.0) on their account.

stopifnot(requireNamespace("mirt", quietly = TRUE))

# science: four items on attitudes to science and technology, four ordered
# response options scored from 1 to 4
science <- mirt::Science
science[] <- lapply(science, as.integer)
rownames(science) <- NULL
stopifnot(identical(dim(science), c(392L, 4L)),
          identical(names(science), c("Comfort", "Work", "Future", "Benefit")),
          all(vapply(science, function(v) all(v %in% 1:4), logical(1))))

# lsat7: five dichotomous items; 'mirt' keeps the 32 response patterns with
# their frequencies, and the table is expanded here to one row per examinee
lsat7 <- mirt::expand.table(mirt::LSAT7)
lsat7 <- as.data.frame(lapply(as.data.frame(lsat7), as.integer))
names(lsat7) <- paste0("item", 1:5)
rownames(lsat7) <- NULL
stopifnot(identical(dim(lsat7), c(1000L, 5L)),
          all(vapply(lsat7, function(v) all(v %in% 0:1), logical(1))))

save(science, file = "data/science.rda", version = 2, compress = "bzip2")
save(lsat7, file = "data/lsat7.rda", version = 2, compress = "bzip2")
