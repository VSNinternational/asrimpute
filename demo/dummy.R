# This is a dummy test to the library for production purposes.
main <- function() {
        local({
                library(ASRimpute)

                data(geno.sealice)
                m_reference <- geno.sealice[1:15, sort(sample(seq_len(ncol(geno.sealice)), 100))]

                m_reference[c(1, 4)] <- NA

                m_na <- delete.random(M = m_reference, p.miss = 0.1, message = FALSE)
                m_beagle <- impute.beagle(M = m_na, message = FALSE)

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
