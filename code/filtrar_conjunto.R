.a <- commandArgs(trailingOnly = FALSE); .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
if (length(.f)) setwd(dirname(normalizePath(.f)))   # run from anywhere

# From the Monte Carlo sample to the behavioural ensemble.
# The three acceptance criteria, as stated in the methods:
#   1. KGE' of daily streamflow in calibration >= 0.65
#   2. glacier mass balance 2010-2019 within -0.65 +/- 0.20 m w.e./a
#   3. KGE' of daily snow cover >= 0.60
ps <- read.csv(Sys.getenv("IN", "param_sets_v13b.csv"))
keep <- ps$kge_cal >= 0.65 &
        abs(ps$mb_2010_2019 + 0.65) <= 0.20 &
        ps$sca_kge >= 0.60
write.csv(ps[keep, ], Sys.getenv("OUT", "conjunto_comportamiento_v13b.csv"), row.names = FALSE)
cat(sprintf("%d of %d parameter sets retained\n", sum(keep), nrow(ps)))
