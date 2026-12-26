# R_init_zuqp is the only symbol the shared object exports (design section
# 3, R3): $(C_VISIBILITY) in src/Makevars hides the rest, and the routines
# are reached through registration only.

test_that("the shared object exports only R_init_zuqp", {
  expect_identical(exported_symbols(zuqp_shared_object()), "R_init_zuqp")
})

test_that("routines are reached through registration only", {
  # R's own record of the DLL, set by R_useDynamicSymbols(dll, FALSE) and
  # R_forceSymbols(dll, TRUE) in R_init_zuqp.
  dll <- unclass(getLoadedDLLs()[["zuqp"]])
  expect_false(dll[["dynamicLookup"]])
  expect_true(dll[["forceSymbols"]])
})

test_that("windows_exports() reads objdump's export table", {
  # The export table of `objdump -p` for a DLL exporting two functions, in
  # the newer "+base[ n]" row form, followed by the next section.
  out <- c(
    "The Export Tables (interpreted .edata section contents)",
    "",
    "[Ordinal/Name Pointer] Table -- Ordinal Base 1",
    "\t[   0] +base[   1]  0000 R_init_t",
    "\t[   1] +base[   2]  0001 probe_one",
    "",
    "The Function Table (interpreted .pdata section contents)"
  )
  expect_identical(windows_exports(out), c("R_init_t", "probe_one"))
  # The older form, "[   0] name".
  expect_identical(
    windows_exports(c("[Ordinal/Name Pointer] Table", "\t[   0] R_init_t")),
    "R_init_t"
  )
  expect_identical(windows_exports(character()), character())
})

test_that("readobj_exports() reads llvm-readobj's export listing", {
  # llvm-readobj 19.1.7's --coff-exports output for a DLL exporting two
  # functions, as Rtools45-aarch64 printed it on a windows-11-arm runner
  # (zuprima#77).
  out <- c(
    "",
    "File: t.dll",
    "Format: COFF-ARM64",
    "Arch: aarch64",
    "AddressSize: 64bit",
    "Export {",
    "  Ordinal: 1",
    "  Name: R_init_t",
    "  RVA: 0x14B8",
    "}",
    "Export {",
    "  Ordinal: 2",
    "  Name: probe_one",
    "  RVA: 0x14A8",
    "}"
  )
  expect_identical(readobj_exports(out), c("R_init_t", "probe_one"))
  expect_identical(readobj_exports(character()), character())
})

test_that("only the linker's and an instrumented build's runtime symbols are ignored", {
  # foreign_symbol() decides what exported_symbols() leaves out; leaving out
  # too much would let a leaked export pass.
  names <- c(
    "R_init_zuqp",
    "zqp_leak",
    "mangle_path",
    "writeout_fn_list",
    "__gcov_init",
    "_init"
  )
  expect_identical(
    names[foreign_symbol(names, instrumented = FALSE)],
    "_init"
  )
  expect_identical(
    names[foreign_symbol(names, instrumented = TRUE)],
    c("mangle_path", "writeout_fn_list", "__gcov_init", "_init")
  )
})
