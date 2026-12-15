# Required check: with subl = 0 and z_pmax = Inf, v13 must reproduce v11.
SOLO_FUNCIONES_V13 <- TRUE; source("calib_v13.R")
v13 <- run_model2; forc13 <- forcing; sca13 <- sca_sim; mb13 <- glacier_mb

ref <- readRDS("ref_v11.rds")   # v11 corrido en proceso aparte

beh <- read.csv("conjunto_comportamiento_v12.csv")
nm11 <- setdiff(rownames(rng), c("subl", "z_pmax"))
err <- c()
for (i in 1:5) {
  p <- unlist(beh[i, rownames(rng)])
  p["subl"] <- 0; p["z_pmax"] <- Inf
  a <- v13(p)
  r <- ref[[i]]
  d <- max(abs(a[, "total"] - r$q))
  err <- c(err, d)
  cat(sprintf("set %d: dif maxima en caudal diario %.3e mm/d | Q medio v13 %.5f  v11 %.5f\n",
              i, d, mean(a[, "total"]), mean(r$q)))
  cat(sprintf("        mass balance v13 %.4f  v11 %.4f | mean SCA v13 %.4f  v11 %.4f\n",
              mb13(p), r$mb, mean(sca13(p)$basin), r$sca))
}
cat(sprintf("\n%s\n", if (max(err) < 1e-9) "OK: v13 with subl=0 and z_pmax=Inf reproduces v11"
            else "FALLA: la reescritura no reproduce v11"))

# actual effect of subl and z_pmax, now that they do enter the model
p <- unlist(beh[1, rownames(rng)])
cat("\neffect of the parameters v12 was not applying (set 1):\n")
for (lab in c("subl=0,zmax=Inf", "subl=0.5,zmax=Inf", "subl=0,zmax=4300", "subl=0.5,zmax=4300")) {
  pp <- p
  pp["subl"]   <- if (grepl("subl=0.5", lab)) 0.5 else 0
  pp["z_pmax"] <- if (grepl("zmax=4300", lab)) 4300 else Inf
  o <- v13(pp)
  cat(sprintf("  %-18s mean Q %.4f mm/d | mass balance %+.3f m w.e./a\n",
              lab, mean(o[, "total"]), mb13(pp)))
}
