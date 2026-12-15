# ==================================================================================================================
# Assemble the union of the per-task media vectors written by extract_eval.R into the single vector the analysis
# reads. Run once per condition, after that condition's extraction array has finished.
#
#   Usage: Rscript merge_mediac.R <condition>
#   where condition is the directory suffix used by extract_eval.R, for example no_treat_breast, pro_breast,
#   hmo_formula, supp_breast_d1, syn_formula_d10
#
# Each extraction task writes its own media vector under its own name, so concurrent array tasks never collide on a
# shared file. The union across tasks is also the correct quantity to keep: the media vector of one subject can
# miss a substance whose exchange reaction no organism of that community carries, so the longest single vector is
# not necessarily the complete one.
# ==================================================================================================================
.libPaths("/home/sli/personal/sli/R_libs/4.3")
args = commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript merge_mediac.R <condition>")
}
Cond = args[1]

setwd("~/personal/sli/New_BacArena_project/")

out_dir = paste0("extracted_", Cond)
if (!dir.exists(out_dir)) stop("No such directory: ", out_dir)

f = list.files(out_dir, pattern = "^_mediac_.*\\.rds$", full.names = TRUE)
if (length(f) == 0) {
  stop("No per-task media vectors in ", out_dir,
       ". Either the extraction array has not run, or it ran with a version of extract_eval.R that wrote a single",
       " shared _mediac.rds instead.")
}

v = lapply(f, readRDS)
lens = vapply(v, length, integer(1))
m = unlist(v, use.names = TRUE)
m = m[!duplicated(m)]

saveRDS(m, file.path(out_dir, "_mediac.rds"))

cat(Cond, ": ", length(f), " tasks, per-task lengths ", min(lens), " to ", max(lens),
    ", union ", length(m), "\n", sep = "")
if (length(m) > max(lens)) {
  cat("  The union is longer than any single task, so ", length(m) - max(lens),
      " substances appear in some communities and not others.\n", sep = "")
}
