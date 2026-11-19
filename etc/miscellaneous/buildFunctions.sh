#!/bin/sh
# Shared environment and parallel-job setup for DGFoam build entry points.

dg_build_environment()
{
    if [ -z "${WM_PROJECT_DIR:-}" ] || [ -z "${WM_OPTIONS:-}" ] ||
       [ -z "${FOAM_SRC:-}" ] || [ -z "${FOAM_LIBBIN:-}" ]; then
        echo "Error: source OpenFOAM etc/bashrc before building or cleaning DGFoam." >&2
        return 1
    fi

    case "${WM_PRECISION_OPTION:-}" in
        SP) DG_BUILD_PRECISION="FP32" ;;
        DP) DG_BUILD_PRECISION="FP64" ;;
        SPDP) DG_BUILD_PRECISION="mixed SPDP" ;;
        *)
            echo "Error: unsupported OpenFOAM precision: ${WM_PRECISION_OPTION:-unset}" >&2
            return 1
            ;;
    esac

    case "${WM_LABEL_SIZE:-}" in
        32|64) ;;
        *)
            echo "Error: WM_LABEL_SIZE must be 32 or 64; source OpenFOAM again." >&2
            return 1
            ;;
    esac
    if [ "${WM_LABEL_OPTION:-}" != "Int$WM_LABEL_SIZE" ]; then
        echo "Error: WM_LABEL_OPTION and WM_LABEL_SIZE disagree; source OpenFOAM again." >&2
        return 1
    fi
    case "${FOAM_API:-}" in
        ''|*[!0-9]*)
            echo "Error: FOAM_API is missing or invalid; source OpenFOAM again." >&2
            return 1
            ;;
    esac

    DG_FOAM_MODE="${WM_ARCH}${WM_COMPILER}${WM_PRECISION_OPTION}${WM_LABEL_OPTION}${WM_COMPILE_OPTION}"
    case "$WM_OPTIONS" in
        "$DG_FOAM_MODE") ;;
        "${WM_ARCH}${WM_COMPILER}${WM_PRECISION_OPTION}${WM_LABEL_OPTION}Profile")
            if [ "$WM_COMPILE_OPTION" != Opt ]; then
                echo "Error: Profile builds require OpenFOAM Opt libraries." >&2
                return 1
            fi
            ;;
        *)
            echo "Error: WM_OPTIONS does not match the sourced OpenFOAM settings." >&2
            echo "Source OpenFOAM again with WM_PRECISION_OPTION=SP or DP." >&2
            return 1
            ;;
    esac
    case "$FOAM_LIBBIN" in
        */platforms/"$DG_FOAM_MODE"/lib) ;;
        *)
            echo "Error: FOAM_LIBBIN does not match $DG_FOAM_MODE: $FOAM_LIBBIN" >&2
            return 1
            ;;
    esac
    if [ "${1:-build}" != clean ] && [ ! -f "$FOAM_LIBBIN/libOpenFOAM.so" ]; then
        echo "Error: build OpenFOAM $DG_BUILD_PRECISION first: $FOAM_LIBBIN/libOpenFOAM.so is missing." >&2
        return 1
    fi

    export DG_SRC="$DG_ROOT/src"
    export DG_APP="$DG_ROOT/applications"
    export DGFOAM_TUTORIALS="$DG_ROOT/tutorials"
    export DG_THIRD_PARTY="$DG_ROOT/thirdPartySources"
    export DG_LIBBIN="$DG_ROOT/platforms/$WM_OPTIONS/lib"
    export DG_APPBIN="$DG_ROOT/platforms/$WM_OPTIONS/bin"

    # Remove the previous DGFoam mode after switching the OpenFOAM environment.
    DG_BUILD_PATH="$("$WM_PROJECT_DIR/bin/foamCleanPath" "$PATH" "$DG_ROOT/platforms/")" || return 1
    export PATH="$DG_APPBIN${DG_BUILD_PATH:+:$DG_BUILD_PATH}"
    DG_BUILD_PATH="$("$WM_PROJECT_DIR/bin/foamCleanPath" "${LD_LIBRARY_PATH:-}" "$DG_ROOT/platforms/")" || return 1
    export LD_LIBRARY_PATH="$DG_LIBBIN${DG_BUILD_PATH:+:$DG_BUILD_PATH}"
    unset DG_BUILD_PATH DG_FOAM_MODE

    echo "==> OpenFOAM ${WM_PROJECT_VERSION:-}: $DG_BUILD_PRECISION ($WM_OPTIONS)"
    echo "==> OpenFOAM libraries: $FOAM_LIBBIN"
    echo "==> DGFoam outputs: $DG_ROOT/platforms/$WM_OPTIONS"
}

dg_build_jobs()
{
    if [ -z "${BUILD_JOBS:-}" ]; then
        DG_DEFAULT_JOBS="${WM_NCOMPPROCS:-}"
        if [ -z "$DG_DEFAULT_JOBS" ] && command -v nproc >/dev/null 2>&1; then
            DG_DEFAULT_JOBS="$(nproc)"
        fi
        DG_DEFAULT_JOBS="${DG_DEFAULT_JOBS:-4}"
        if [ -t 0 ]; then
            printf 'Number of parallel build jobs [%s]: ' "$DG_DEFAULT_JOBS"
            read -r BUILD_JOBS
        fi
        BUILD_JOBS="${BUILD_JOBS:-$DG_DEFAULT_JOBS}"
        unset DG_DEFAULT_JOBS
    fi
    case "$BUILD_JOBS" in
        ''|*[!0-9]*|0*)
            echo "Error: BUILD_JOBS must be a positive integer." >&2
            return 1
            ;;
    esac
    export BUILD_JOBS
}
