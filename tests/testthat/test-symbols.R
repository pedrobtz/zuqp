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

test_that("zuqp's and DAQP's objects reference no exit, abort, stdio or system RNG", {
  # The shared native-code rule and R's compiled-code check: nothing linked
  # may end the process, write to its streams or draw from the C library's
  # random number generator (design section 4).
  symbols <- object_symbols()
  # The listing is not empty: DAQP's eleven objects and zuqp's own. Not
  # every object need list a reference: built for link-time optimisation
  # (as in the gcc-asan container), an object is the compiler's IR, whose
  # listing leaves out what the link resolves, so the shared object is
  # checked below too.
  daqp <- names(symbols)[startsWith(names(symbols), "vendor/daqp/src/")]
  expect_length(daqp, 11L)
  expect_true("zuqp.o" %in% names(symbols))
  expect_gt(sum(lengths(symbols[daqp])), 0L)
  # "object: symbol" for each forbidden reference, so a failure names both.
  bad <- unlist(lapply(names(symbols), function(object) {
    s <- symbols[[object]]
    s <- s[forbidden_symbol(s)]
    if (length(s) > 0) paste0(object, ": ", s)
  }))
  expect_null(bad)
})

test_that("the shared object references no exit, abort, stdio or system RNG", {
  # What R's compiled-code check reads: the linked code, whatever the
  # objects were built as.
  skip_on_os("windows") # the import table; the objects above cover it
  path <- zuqp_shared_object()
  skip_if(
    coverage_instrumented(path),
    "a coverage build links gcov's runtime, which writes its files with stdio"
  )
  undefined <- undefined_symbols(path)
  # R_init_zuqp registers the routines, so a real listing names
  # R_registerRoutines; qp_solve() reaches DAQP's setup, so even a build
  # optimised at link time (the lto job, the gcc-asan container) keeps
  # DAQP's allocations, malloc and free.
  expect_true("R_registerRoutines" %in% undefined)
  expect_true(all(c("malloc", "free") %in% undefined))
  expect_identical(undefined[forbidden_symbol(undefined)], character())
})

test_that("forbidden_symbol() catches every C name R's compiled-code check reports", {
  # forbidden_symbol() is the check's whole judgement: a name it misses is a
  # reference that passes. R's own table, as this platform spells it, is
  # the oracle.
  table <- get("so_symbol_names_table", envir = asNamespace("tools"))
  c_names <- table[table[, "language"] == "C", , drop = FALSE]
  expect_gt(nrow(c_names), 10L)
  missed <- c_names[!forbidden_symbol(c_names[, "osname"]), "osname"]
  expect_identical(missed, character())
  expect_true(all(forbidden_symbol(c_names[, "ssname"])))
})

test_that("forbidden_symbol() catches the relatives and lets the allocators through", {
  forbidden <- c(
    "fprintf",
    "__fprintf_chk",
    "__printf_chk",
    "vfprintf",
    "fputs",
    "fwrite",
    "putc",
    "perror",
    "stdin",
    "___stderrp",
    "__acrt_iob_func",
    "__imp___acrt_iob_func",
    "__imp_printf",
    "__mingw_printf",
    "_wassert",
    "__assert_fail",
    "drand48",
    "lrand48",
    # In R's table for Linux (srandom_r) and Solaris (__assert_c99), which
    # the macOS and Windows legs do not see; random_r is srandom_r's pair.
    "srandom_r",
    "random_r",
    "__assert_c99",
    "exit@GLIBC_2.2.5",
    "_Exit"
  )
  allowed <- c(
    "malloc",
    "calloc",
    "free",
    "memcpy",
    "__memcpy_chk",
    "memmove",
    "memset",
    "bzero",
    "sqrt",
    "fabs",
    "clock_gettime",
    "QueryPerformanceCounter",
    "__imp_QueryPerformanceFrequency",
    "snprintf",
    "atexit",
    "__cxa_atexit",
    "__stack_chk_fail",
    "__ubsan_handle_add_overflow",
    "__gcov_merge_add",
    "R_init_zuqp",
    "R_registerRoutines",
    "daqp_quadprog"
  )
  expect_identical(forbidden[!forbidden_symbol(forbidden)], character())
  expect_identical(allowed[forbidden_symbol(allowed)], character())
})

test_that("tools/verify-vendor applies the same pattern to nm -u", {
  # The check with no R, in vendor.yaml, and this one must not drift apart.
  dir <- zuqp_source_dir()
  script <- if (!is.null(dir)) file.path(dir, "tools", "verify-vendor")
  skip_if(
    is.null(script) || !file.exists(script),
    "tools/verify-vendor is not beside the tests (it is not in the tarball)"
  )
  line <- grep("^forbidden='", readLines(script), value = TRUE)
  expect_length(line, 1L)
  expect_identical(sub("^forbidden='(.*)'$", "\\1", line), forbidden_pattern())
})
