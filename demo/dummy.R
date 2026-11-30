# Quick check that the package and Beagle work: masks a small subset of the
# example data and imputes it with Beagle. Run with demo("dummy", package = "ASRimpute").
main <- function() {
        local({
                library(ASRimpute)

                data(geno.sealice)
                set.seed(123)
                m_reference <- geno.sealice[1:15, sort(sample(seq_len(ncol(geno.sealice)), 100))]

                m_reference[c(1, 4)] <- NA

                m_na <- delete.random(M = m_reference, p.miss = 0.1, seed = 123, message = FALSE)
                m_beagle <- impute.beagle(M = m_na, seed = 123, message = FALSE)

                cat("-- reference\n")
                m_reference |>
                        head(c(4, 4)) |>
                        print()
                cat("-- imputed with Beagle\n")
                m_beagle |>
                        head(c(4, 4)) |>
                        print()
        })
}

main()
