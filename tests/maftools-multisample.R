library(CNAqc)

sample_with_driver <- function(gene, position) {
    mutations <- data.frame(
        chr = c("chr1", "chr1"), from = c(position, position + 1L),
        to = c(position, position + 1L), ref = c("A", "A"), alt = c("C", "T"),
        is_driver = c(TRUE, FALSE), driver_label = c(gene, "passenger"),
        annotated_gene = c(gene, "passenger"),
        consequence = rep("Missense_Mutation", 2L)
    )
    structure(list(mutations = mutations), class = "cnaqc")
}

samples <- list(tumour_A = sample_with_driver("TP53", 101L),
                tumour_B = sample_with_driver("KRAS", 207L))
maf <- CNAqc:::multisample_cnaqc_to_maftools(samples, "annotated_gene", "consequence")
stopifnot(
    length(maf) == 2L,
    identical(vapply(maf, function(x) x$Tumor_Sample_Barcode, character(1L)), names(samples)),
    identical(vapply(maf, function(x) x$Hugo_Symbol, character(1L)), c("TP53", "KRAS")),
    identical(vapply(maf, function(x) x$Start_Position, integer(1L)), c(101L, 207L))
)
