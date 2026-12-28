# ctest: DAQP as zuqp compiles it, built and run without R (roadmap Stage
# 1), and zuqp's own C that includes no R header (Stage 7). The objects and
# the preprocessor flags are read from src/Makevars, so this builds exactly
# what R CMD INSTALL builds, and the programs include DAQP through
# src/zqp_daqp.h. tools/ci/platform.sh runs it on Linux, macOS and Windows;
# .github/workflows/mutation.yaml builds `programs` with Mull and runs
# zqp-test.
#
#   make                  build DAQP, zuqp's plain C, daqp-test, zqp-test
#                         and zqp-alloc-test with $(CC), fail on any
#                         compiler message about the code from src/, run
#                         them
#   make canary           the checks are seen to fail: daqp-test --perturb,
#                         zqp-test --perturb and zqp-alloc-test --perturb
#                         must fail every group, a
#                         build without -DPROFILING must fail the timer, and
#                         a deliberate warning must fail the warnings gate
#   make sanitize         the same run under ASan and UBSan (clang or gcc;
#                         not on Windows), but for zqp-alloc-test, whose
#                         failed allocations the sanitizers would report
#   make programs         build, run nothing
#   make clean
#
# Each build lives in build/<compiler><variant>/. GNU make: this is a CI
# tool, never part of the package build.

CC = cc
SRC = ../src
# The language standard and the strict warnings of the family's lint flags
# (design section 13). STD_DEFS is for the C library's feature-test macro
# where a strict standard hides POSIX (see tools/ci/platform.sh).
STD = -std=c99
STD_DEFS =
WARN = -Wall -Wextra -pedantic -Wstrict-prototypes -Wmissing-prototypes \
  -Wshadow
CFLAGS = -O2 -g
LDFLAGS =
LIBS = -lm
VARIANT =

# From src/Makevars: DAQP's objects, and PKG_CPPFLAGS with its include path
# made relative to here.
DAQP_OBJECTS := $(shell sed -n 's|^  *\(vendor/daqp/src/[^ ]*\.o\).*|\1|p' $(SRC)/Makevars)
PKG_CPPFLAGS := $(subst -Ivendor/,-I$(SRC)/vendor/,$(shell sed -n 's/^PKG_CPPFLAGS *= *//p' $(SRC)/Makevars))
CPPFLAGS = $(PKG_CPPFLAGS) -I$(SRC) $(STD_DEFS)

ifeq ($(OS),Windows_NT)
EXE = .exe
else
EXE =
endif

# zuqp's files without R's headers (CLAUDE.md, Architecture): every other
# file of src/ includes them.
ZQP_OBJECTS = zqp_run.o zqp_scale.o zqp_polish.o zqp_model_run.o

B = build/$(notdir $(firstword $(CC)))$(VARIANT)
OBJECTS = $(addprefix $(B)/,$(DAQP_OBJECTS)) $(B)/generate.o
PROGRAM = $(B)/daqp-test$(EXE)
ZQP_OBJS = $(addprefix $(B)/src/,$(ZQP_OBJECTS))
ZQP_PROGRAM = $(B)/zqp-test$(EXE)
# zuqp#38: DAQP again, each file built with -include hook.h, so that its
# malloc() and calloc() go through hook.c's counter; for zqp-alloc-test
# only. ALLOC_RUN = no leaves it out of the run (make sanitize).
HOOK_OBJECTS = $(addprefix $(B)/hook/,$(DAQP_OBJECTS))
ALLOC_PROGRAM = $(B)/zqp-alloc-test$(EXE)
ALLOC_RUN = yes

.NOTPARALLEL:
.PHONY: all test programs warnings canary canary-perturb canary-profiling \
  canary-warnings sanitize clean

all: test

ifeq ($(strip $(DAQP_OBJECTS)),)
$(error no DAQP objects in $(SRC)/Makevars)
endif

# Each compile keeps its messages in <object>.err, for the warnings gate.
$(B)/vendor/%.o: $(SRC)/vendor/%.c
	@mkdir -p $(dir $@)
	$(CC) $(STD) $(CPPFLAGS) $(CFLAGS) $(WARN) -c $< -o $@ 2> $@.err; s=$$?; cat $@.err; exit $$s

$(B)/src/%.o: $(SRC)/%.c $(SRC)/zqp.h $(SRC)/zqp_daqp.h
	@mkdir -p $(dir $@)
	$(CC) $(STD) $(CPPFLAGS) $(CFLAGS) $(WARN) -c $< -o $@ 2> $@.err; s=$$?; cat $@.err; exit $$s

$(B)/hook/vendor/%.o: $(SRC)/vendor/%.c hook.h hook-api.h
	@mkdir -p $(dir $@)
	$(CC) $(STD) $(CPPFLAGS) -include hook.h -I. $(CFLAGS) $(WARN) -c $< -o $@ 2> $@.err; s=$$?; cat $@.err; exit $$s

$(B)/%.o: %.c generate.h hook-api.h $(SRC)/zqp_daqp.h $(SRC)/zqp.h
	@mkdir -p $(dir $@)
	$(CC) $(STD) $(CPPFLAGS) $(CFLAGS) $(WARN) -c $< -o $@ 2> $@.err; s=$$?; cat $@.err; exit $$s

$(PROGRAM): $(B)/daqp-test.o $(OBJECTS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(B)/daqp-test.o $(OBJECTS) $(LIBS)

$(ZQP_PROGRAM): $(B)/zqp-test.o $(ZQP_OBJS) $(OBJECTS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(B)/zqp-test.o $(ZQP_OBJS) $(OBJECTS) $(LIBS)

$(ALLOC_PROGRAM): $(B)/alloc-test.o $(B)/hook.o $(ZQP_OBJS) $(HOOK_OBJECTS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(B)/alloc-test.o $(B)/hook.o $(ZQP_OBJS) $(HOOK_OBJECTS) $(LIBS)

programs: $(PROGRAM) $(ZQP_PROGRAM) $(ALLOC_PROGRAM)

# R CMD check reports compiler warnings; so does this, for DAQP's files and
# the programs, under stricter flags than R's.
warnings: programs
	@if cat $(addsuffix .err,$(OBJECTS) $(ZQP_OBJS) $(HOOK_OBJECTS) $(B)/daqp-test.o $(B)/zqp-test.o $(B)/alloc-test.o $(B)/hook.o) | grep . > /dev/null; then \
	  echo "FAIL compiler messages about the code ($(CC) $(STD)):"; \
	  cat $(addsuffix .err,$(OBJECTS) $(ZQP_OBJS) $(HOOK_OBJECTS) $(B)/daqp-test.o $(B)/zqp-test.o $(B)/alloc-test.o $(B)/hook.o); exit 1; \
	else echo "ok   no compiler message about DAQP's files, zuqp's plain C or ctest/ ($(CC) $(STD) $(WARN))"; fi

test: warnings
	$(PROGRAM)
	$(ZQP_PROGRAM)
ifeq ($(ALLOC_RUN),yes)
	$(ALLOC_PROGRAM)
endif

canary: canary-perturb canary-profiling canary-warnings

canary-perturb: programs
	$(PROGRAM) --perturb
	$(ZQP_PROGRAM) --perturb
	$(ALLOC_PROGRAM) --perturb

# Without PROFILING DAQP never reads its clock (design D10): the timer group
# must then fail, and the run with it.
canary-profiling:
	@$(MAKE) --no-print-directory VARIANT=$(VARIANT)-noprofiling \
	  PKG_CPPFLAGS="$(filter-out -DPROFILING,$(PKG_CPPFLAGS))" programs > /dev/null
	@out=$$(build/$(notdir $(firstword $(CC)))$(VARIANT)-noprofiling/daqp-test$(EXE)); s=$$?; \
	if [ $$s -ne 0 ] && printf '%s\n' "$$out" | grep -q '^FAIL timer'; then \
	  echo "ok   canary: without -DPROFILING the timer group fails"; \
	else printf '%s\n' "$$out"; echo "FAIL canary: without -DPROFILING the timer group passed"; exit 1; fi

# A file with a deliberate warning, through the same rule and gate.
canary-warnings:
	@mkdir -p build/canary-warnings
	@printf 'int zqp_unused(int x);\nint zqp_unused(int x) { int y; return x; }\n' > build/canary-warnings/w.c
	@$(CC) $(STD) $(CPPFLAGS) $(CFLAGS) $(WARN) -c build/canary-warnings/w.c \
	  -o build/canary-warnings/w.o 2> build/canary-warnings/w.o.err || true
	@if grep . build/canary-warnings/w.o.err > /dev/null; then \
	  echo "ok   canary: the flags report a deliberate warning"; \
	else echo "FAIL canary: the flags report no warning for an unused variable"; exit 1; fi

# ASan and UBSan, failing on the first report.
SAN = -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
sanitize:
	@$(MAKE) --no-print-directory VARIANT=$(VARIANT)-san \
	  CFLAGS="-O1 -g $(SAN)" LDFLAGS="$(SAN)" ALLOC_RUN=no test

clean:
	rm -rf build
