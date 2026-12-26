#!/usr/bin/env bash
# zuqp's own per-OS checks, one job per OS: r-actions' platforms.yml
# (.github/workflows/platforms.yaml) runs
#
#   bash tools/ci/platform.sh <macos | windows | ubuntu>
#
# from the repository root, with R release installed (and so Rtools on
# Windows) and R_ACTIONS_PROFILE set to `quick` or `full`.
#
# ctest/ on every OS (roadmap Stage 1): DAQP built as src/Makevars builds
# it, without R, under the family's strict C99 flags with no compiler
# message allowed, and run against the documented example, generated
# problems with a known solution, and the timer; then its canaries, and
# on Linux and macOS the same run under ASan and UBSan. Linux builds it
# with gcc and clang, macOS with Apple's clang, Windows with Rtools' gcc,
# the compiler R builds zuqp with there.
set -euo pipefail

os=${1:?usage: tools/ci/platform.sh macos|windows|ubuntu}
profile=${R_ACTIONS_PROFILE:-full}
step() {
  echo "::endgroup::"
  echo "::group::$*"
}
echo "::group::platform.sh $os (profile: $profile)"

make=make
if ! command -v make > /dev/null 2>&1; then
  if command -v mingw32-make > /dev/null 2>&1; then
    make=mingw32-make
  else
    echo "no make on the PATH" >&2
    exit 1
  fi
fi

case "$os" in
  ubuntu)
    # glibc hides clock_gettime() and CLOCK_MONOTONIC under a strict
    # -std=c99, which DAQP's timer uses (design section 9). R builds C in
    # a GNU mode, which shows them, so this only bites the strict build
    # here; the measurement is printed, not gated, and the strict build
    # defines the POSIX feature-test macro, the narrow exception design
    # section 13 allows.
    step "measure: DAQP's utils.c under gcc -std=c99 -DPROFILING on glibc"
    if gcc -std=c99 -DPROFILING -Isrc/vendor/daqp/include -c src/vendor/daqp/src/utils.c \
      -o /dev/null 2> utils-c99.log; then
      echo "compiles without _POSIX_C_SOURCE"
    else
      echo "does not compile without _POSIX_C_SOURCE:"
    fi
    cat utils-c99.log
    rm -f utils-c99.log
    posix="STD_DEFS=-D_POSIX_C_SOURCE=199309L"

    step "ctest: gcc, -std=c99"
    gcc --version | head -n 1
    $make -C ctest CC=gcc "$posix"
    step "ctest: clang, -std=c99"
    clang --version | head -n 1
    $make -C ctest CC=clang "$posix"
    step "ctest: canaries (gcc)"
    $make -C ctest CC=gcc "$posix" canary
    step "ctest: ASan and UBSan (clang)"
    $make -C ctest CC=clang "$posix" sanitize
    ;;
  macos)
    step "ctest: Apple clang, -std=c99"
    cc --version | head -n 1
    $make -C ctest CC=cc
    step "ctest: canaries"
    $make -C ctest CC=cc canary
    step "ctest: ASan and UBSan"
    $make -C ctest CC=cc sanitize
    ;;
  windows)
    # Rtools' compiler; utils.h includes <windows.h> under PROFILING there
    # (design section 9), and the timer is QueryPerformanceCounter().
    cc=$(R CMD config CC)
    step "ctest: Rtools ($cc), -std=c99"
    $cc --version | head -n 1
    $make -C ctest CC="$cc"
    step "ctest: canaries"
    $make -C ctest CC="$cc" canary
    ;;
  *)
    echo "unknown OS: $os" >&2
    exit 2
    ;;
esac
echo "::endgroup::"
