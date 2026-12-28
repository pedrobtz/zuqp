#!/bin/sh
# Apply one named mutation, run test-binary-check.R, restore.
cd "$(dirname "$0")/.."
m=$1
python3 work/mutate-r.py $m || exit 1
Rscript -e 'Sys.setenv(NOT_CRAN = "true"); r <- as.data.frame(devtools::test(filter = "binary-check", reporter = "silent", stop_on_failure = FALSE)); bad <- r$test[r$failed > 0 | r$error]; cat(if (length(bad)) paste0("  FAILS: ", bad, collapse = "\n") else "  NOT DETECTED", "\n")' 2>&1 | grep "FAILS\|NOT DETECTED\|Error"
for f in zqp_result.c zqp_pack.c zqp_model.c zqp_scale.c; do cp work/$f.keep src/$f; done
