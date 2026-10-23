#!/bin/bash
#
# Source this file before rebuilding for perf or Nsight Compute annotation:
#     source /path/to/DGFoam/etc/use-profiling.sh
#
# Keep the Opt compiler rules and OpenFOAM libraries, but use a separate
# WM_OPTIONS suffix for DGFoam objects, libraries, and executables. Add DWARF
# debug information for perf. This script only configures the environment;
# it does not clean, compile, or run code. Build CPU dependencies before GPU code.

DG_PROFILING_SCRIPT_PATH="${BASH_SOURCE[0]:-${(%):-%x}}"
. "$(dirname "$DG_PROFILING_SCRIPT_PATH")/use-opt.sh" || return 1 2>/dev/null || exit 1
unset DG_PROFILING_SCRIPT_PATH

# wmake selects compiler rules with WM_COMPILE_OPTION and object directories
# with WM_OPTIONS. Preserve the OpenFOAM Opt paths established by use-opt.sh.
export WM_OPTIONS="${WM_ARCH}${WM_COMPILER}${WM_PRECISION_OPTION}${WM_LABEL_OPTION}Profile"
. "$DG_ROOT/etc/bashrc" || return 1 2>/dev/null || exit 1

# Set these after sourcing OpenFOAM, whose bashrc resets the extra flags.
# DWARF call-stack collection in perf works without changing frame pointers.
export FOAM_EXTRA_CFLAGS="${FOAM_EXTRA_CFLAGS:+$FOAM_EXTRA_CFLAGS }-g"
export FOAM_EXTRA_CXXFLAGS="${FOAM_EXTRA_CXXFLAGS:+$FOAM_EXTRA_CXXFLAGS }-g"
# wmake's implicit OpenFOAM platforms path uses WM_OPTIONS. Explicitly link
# against the existing Opt OpenFOAM libraries instead of requiring a rebuild.
export FOAM_EXTRA_LDFLAGS="${FOAM_EXTRA_LDFLAGS:+$FOAM_EXTRA_LDFLAGS }-L${FOAM_LIBBIN}"

# AllmakeGPU uses an isolated CMake cache and RelWithDebInfo in this mode.
# CUDA targets already receive -lineinfo from DGFoamGpuCommon.cmake; keep
# device optimization enabled for Nsight Compute measurements.
export DG_GPU_PROFILING=1

echo "CPU profiling: separate Profile build, Opt rules with debug symbols (-g)"
echo "  WM_OPTIONS         : $WM_OPTIONS"
echo "  OpenFOAM libraries : $FOAM_LIBBIN"
echo "  FOAM_EXTRA_CFLAGS  : $FOAM_EXTRA_CFLAGS"
echo "  FOAM_EXTRA_CXXFLAGS: $FOAM_EXTRA_CXXFLAGS"
echo "Build DGFoam CPU code with:"
echo "  cd \"$DG_ROOT\" && ./AllwmakeCPU"
echo "For a clean rebuild of Profile objects only, run ./AllwcleanCPU first."
echo "Then build GPU code with ./AllmakeGPU (outside the sandbox):"
echo "  CMake build directory: $DG_ROOT/build/$WM_OPTIONS"
echo "  GPU outputs          : $DG_LIBBIN and $DG_APPBIN"
echo "  GPU configuration    : RelWithDebInfo, CUDA -lineinfo, optimized kernels"
echo "Record a new perf profile after rebuilding."
