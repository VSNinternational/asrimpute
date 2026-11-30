data(geno.sealice)
data(map.sealice)
set.seed(123)
M.ref <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
M_reference <- M.ref
map_reference <- map.sealice[map.sealice$marker %in% colnames(M.ref), ]
M.miss <- delete.random(M = M.ref, p.miss = 0.1)
M_NA <- M.miss
M.imp <- impute.naive(M.miss, method = "mean")
allele_f <- data.frame(
  ref = rep("G", ncol(M.miss)),
  alt = rep("C", ncol(M.miss))
)
