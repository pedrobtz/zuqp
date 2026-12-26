# Reading the built shared object's export table, for test-symbols.R.
# Ported from zuprima's helper of the same name, which met each platform's
# tools on CI first (zuprima#77: Windows on arm64).
#
# The only reason to skip is a missing tool: nm, or on Windows the tool
# that reads a DLL's export table, where its exports are rather than in its
# symbol table. Every CI leg has binutils or LLVM's equivalent, so there the
# check runs.

zuqp_shared_object <- function() {
  dll <- getLoadedDLLs()[["zuqp"]]
  if (is.null(dll)) {
    fail("zuqp's shared object is not loaded")
  }
  dll[["path"]]
}

# The tool's output, one line per element. A missing tool skips, saying
# which; a non-zero exit fails, since an empty listing would pass a check.
symbol_tool <- function(tool, args) {
  path <- Sys.which(tool)
  if (!nzchar(path)) {
    skip(paste(tool, "is not on the PATH, so the symbol table cannot be read"))
  }
  out <- suppressWarnings(system2(path, args, stdout = TRUE, stderr = FALSE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    fail(paste(tool, "exited with status", status))
  }
  out
}

# Symbols the linker or a coverage runtime defines, not zuqp. A build
# instrumented for coverage (covr, or coverage.yaml's native job) links
# libgcov or LLVM's profile runtime, which export their own symbols:
# libgcov's mangle_path (GCC 13 and later), and the reset_fn_list and
# writeout_fn_list of LLVM's gcov-compatible runtime (Apple clang). Those
# are dropped only when the object is instrumented, so the same name in an
# ordinary build still fails the check.
foreign_symbol <- function(names, instrumented) {
  linker <- names %in% c("_init", "_fini", "_edata", "_end", "__bss_start")
  runtime <- grepl("^(__gcov_|__llvm_)", names) |
    names %in% c("mangle_path", "reset_fn_list", "writeout_fn_list")
  linker | (instrumented & runtime)
}

# TRUE when the object carries a coverage runtime: its full symbol table
# names gcov's or LLVM's profiling entry points.
coverage_instrumented <- function(path) {
  all <- symbol_tool("nm", shQuote(path))
  any(grepl("__gcov_|__llvm_profile_", all))
}

# Names of the symbols the shared object at `path` exports.
exported_symbols <- function(path) {
  if (.Platform$OS.type == "windows" && R.version$arch == "aarch64") {
    # Rtools' aarch64 toolchain is LLVM's and has no objdump.exe, so
    # "objdump" on the PATH is some other toolchain's, x86_64 binutils on
    # GitHub's runners, which cannot read an arm64 DLL.
    names <- readobj_exports(
      symbol_tool("llvm-readobj", c("--coff-exports", shQuote(path)))
    )
  } else if (.Platform$OS.type == "windows") {
    names <- windows_exports(symbol_tool("objdump", c("-p", shQuote(path))))
  } else {
    darwin <- Sys.info()[["sysname"]] == "Darwin"
    # macOS: external and defined. ELF: the dynamic symbol table, defined.
    args <- if (darwin) "-gU" else c("-D", "--defined-only")
    out <- symbol_tool("nm", c(args, shQuote(path)))
    fields <- strsplit(trimws(out[nzchar(trimws(out))]), "[[:space:]]+")
    # Absolute symbols ("A") are the linker's, not the package's.
    absolute <- vapply(
      fields,
      function(x) length(x) >= 2 && x[[length(x) - 1]] == "A",
      logical(1)
    )
    names <- vapply(fields[!absolute], function(x) x[[length(x)]], "")
    names <- sub("@.*$", "", names)
    if (darwin) {
      names <- sub("^_", "", names)
    }
  }
  instrumented <- .Platform$OS.type != "windows" &&
    coverage_instrumented(path)
  sort(unique(names[!foreign_symbol(names, instrumented)]))
}

# The names in `objdump -p`'s export table: the rows after its header, up to
# the first blank line. Rows read "[   0] name" or, in newer binutils,
# "+base[   1]  0000 name"; the name is the last field.
windows_exports <- function(out) {
  start <- grep("[Ordinal/Name Pointer] Table", out, fixed = TRUE)
  if (length(start) == 0) {
    return(character())
  }
  rows <- out[-seq_len(start[[1]])]
  end <- which(!nzchar(trimws(rows)))
  if (length(end) > 0) {
    rows <- rows[seq_len(end[[1]] - 1)]
  }
  rows <- rows[grepl("\\[\\s*[0-9]+\\]", rows)]
  sub("^.*\\s", "", trimws(rows))
}

# The names in `llvm-readobj --coff-exports`: one "Export {" block per
# export, its name on a "Name: <symbol>" line.
readobj_exports <- function(out) {
  rows <- trimws(out)
  rows <- rows[startsWith(rows, "Name:")]
  trimws(sub("^Name:", "", rows))
}

# The undefined symbols of the shared object at `path`, as R's
# compiled-code check reads them: ELF's dynamic symbol table, or Mach-O's
# symbol table without its underscore. Not on Windows, where a DLL's
# references are its import table.
undefined_symbols <- function(path) {
  darwin <- Sys.info()[["sysname"]] == "Darwin"
  args <- if (darwin) "-u" else c("-D", "--undefined-only")
  out <- symbol_tool("nm", c(args, shQuote(path)))
  fields <- strsplit(trimws(out[nzchar(trimws(out))]), "[[:space:]]+")
  names <- vapply(fields, function(x) x[[length(x)]], "")
  names <- sub("@.*$", "", names)
  if (darwin) {
    names <- sub("^_", "", names)
  }
  sort(unique(names))
}

# The undefined symbols of each of zuqp's object files, DAQP's included: a
# named list, one character vector per object, named by its path under
# src/ ("vendor/daqp/src/api.o"). Prefers libs/symbols.rds, the table
# R CMD INSTALL writes under R CMD check; otherwise runs `nm -u` on the
# objects devtools::test(), covr or `R CMD INSTALL .` built in the source
# tree. Skips only when neither exists. Ported from zuprima's helper.
object_symbols <- function() {
  if (is.null(object_symbols_cache$symbols)) {
    object_symbols_cache$symbols <- read_object_symbols()
  }
  object_symbols_cache$symbols
}

object_symbols_cache <- new.env()

read_object_symbols <- function() {
  rds <- system.file("libs", .Platform$r_arch, "symbols.rds", package = "zuqp")
  if (nzchar(rds)) {
    tables <- readRDS(rds)
    symbols <- lapply(tables, function(tab) {
      unname(tab[tab[, "type"] == "U", "name"])
    })
  } else {
    dir <- zuqp_source_dir()
    objects <- if (is.null(dir)) {
      character()
    } else {
      list.files(file.path(dir, "src"), pattern = "\\.o$", recursive = TRUE)
    }
    if (length(objects) == 0) {
      skip("neither libs/symbols.rds nor built objects in src/ to read")
    }
    symbols <- lapply(objects, function(o) {
      out <- symbol_tool("nm", c("-u", shQuote(file.path(dir, "src", o))))
      out <- trimws(out[nzchar(trimws(out))])
      vapply(strsplit(out, "[[:space:]]+"), function(x) x[[length(x)]], "")
    })
    names(symbols) <- objects
  }
  if (Sys.info()[["sysname"]] == "Darwin") {
    # Mach-O prefixes every C name with an underscore.
    symbols <- lapply(symbols, function(s) sub("^_", "", s))
  }
  symbols
}

# TRUE for the names R's compiled-code check reports
# (tools:::so_symbol_names_table) and their relatives: the C library's
# exit, abort, assert, stdio and system random number generator, under
# every platform's spelling. Leading underscores cover Mach-O's prefix and
# glibc's fortified (__printf_chk) and internal (__assert_fail) names,
# `__imp_` a Windows import, `@...` a glibc symbol version. It is the
# pattern tools/verify-vendor applies to `nm -u` in vendor.yaml.
forbidden_symbol <- function(names) {
  grepl(forbidden_pattern(), names)
}

forbidden_pattern <- function() {
  paste0(
    "^(__imp_)?_*(",
    "abort|exit|Exit|",
    "(mingw_)?v?f?d?s?printf|v?f?s?printf_chk|",
    "puts|putchar|putc|fputs|fputc|fwrite|fflush|perror|",
    "std(in|out|err)p?|acrt_iob_func|iob_func|",
    "s?rand(_r)?|s?random(_r)?|[delmnjs]rand48|",
    "assert|assert_c99|assert_fail(_base)?|assert_rtn|wassert",
    ")(@.*)?$"
  )
}
