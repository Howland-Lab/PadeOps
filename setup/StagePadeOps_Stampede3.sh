
#!/bin/bash

stage_padeops() {
    if [[ ! "${SLURM_JOB_ID:-}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: Missing or invalid SLURM_JOB_ID" >&2
        return 1
    fi
    local SOLVER_SRC="$1"
    local STAGE_DIR="/scratch/10829/kali/PadeOpsSims/.staging/${SLURM_JOB_ID}"
    local LIB_DIR="${STAGE_DIR}/lib"
    local OFFSCRATCH='^/(work2?|home[0-9]*)/'
    local LDD_BEFORE LDD_OUT name path

    # Path returned to the caller
    STAGED_SOLVER="${STAGE_DIR}/$(basename "${SOLVER_SRC}")"
    export STAGED_SOLVER

    # Create staging directory
    mkdir -p "${LIB_DIR}" || return 1

    # Copy executable
    test -x "${SOLVER_SRC}" || return 1
    cp -p -- "${SOLVER_SRC}" "${STAGED_SOLVER}.tmp" || return 1
    mv -f -- "${STAGED_SOLVER}.tmp" "${STAGED_SOLVER}" || return 1

    # Inspect dependencies
    LDD_BEFORE="$(ldd "${STAGED_SOLVER}")" || return 1
    printf '%s\n' "${LDD_BEFORE}" > "${STAGE_DIR}/ldd_before.log" || return 1

    if grep -q 'not found' <<< "${LDD_BEFORE}"; then
        echo "ERROR: Missing libraries before staging" >&2
        return 1
    fi

    # Reject absolute-path dependencies outside scratch
    if awk -v re="${OFFSCRATCH}" \
        '$1 ~ re {found=1; print} END {exit !found}' \
        <<< "${LDD_BEFORE}" >&2; then
        echo "ERROR: Absolute-path dependency outside scratch" >&2
        return 1
    fi

    # Copy off-scratch libraries under their requested names
    while read -r name path; do
        cp -pL -- "${path}" "${LIB_DIR}/${name}.tmp" || return 1
        mv -f -- "${LIB_DIR}/${name}.tmp" "${LIB_DIR}/${name}" || return 1
    done < <(
        awk -v re="${OFFSCRATCH}" \
            '$2 == "=>" && $3 ~ re {print $1, $3}' \
            <<< "${LDD_BEFORE}" | sort -u
    )

    # Make staged libraries available to the dynamic linker
    export LD_LIBRARY_PATH="${LIB_DIR}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"

    # Verify dependencies after staging
    LDD_OUT="$(ldd "${STAGED_SOLVER}")" || return 1
    printf '%s\n' "${LDD_OUT}" > "${STAGE_DIR}/ldd_after.log" || return 1

    if grep -E \
        'not found|(^|[[:space:]])/(work2?|home[0-9]*)/' \
        <<< "${LDD_OUT}" >&2; then
        echo "ERROR: Unresolved or off-scratch dependencies" >&2
        return 1
    fi

    echo "Staged executable: ${STAGED_SOLVER}" >&2
    echo "Staged libraries:   ${LIB_DIR}" >&2
}

cleanup_padeops() {
    if [[ ! "${SLURM_JOB_ID:-}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: Missing or invalid SLURM_JOB_ID" >&2
        return 1
    fi
    local status="${1:-0}"
    local STAGE_DIR="/scratch/10829/kali/PadeOpsSims/.staging/${SLURM_JOB_ID}"

    if (( status == 0 )); then
        rm -rf -- "${STAGE_DIR}"
    else
        echo "Job failed with exit status ${status}" >&2
        echo "Staged files preserved at ${STAGE_DIR}" >&2
    fi
}

run_staged_padeops() {

    local -x LD_LIBRARY_PATH="${LD_LIBRARY_PATH-}"
    local -x OMP_NUM_THREADS=1
    local -x MKL_NUM_THREADS=1

    local ORIGINAL_LD_LIBRARY_PATH="${LD_LIBRARY_PATH}"
    local STAGED_SOLVER
    local MAX_ATTEMPTS=5
    local RETRY_DELAY=30
    local attempt

    PADEOPS_STAGED=0

    # Stage executable and libraries, with retries
    for ((attempt=1; attempt<=MAX_ATTEMPTS; attempt++)); do

        # Reset environment before each attempt
        LD_LIBRARY_PATH="${ORIGINAL_LD_LIBRARY_PATH}"

        if stage_padeops "${solver}"; then
            PADEOPS_STAGED=1
            break
        fi

        if (( attempt == MAX_ATTEMPTS )); then
            echo "[ERROR] PadeOps staging failed after ${MAX_ATTEMPTS} attempts." >&2
            return 1
        fi

        echo "[WARNING] PadeOps staging failed (${attempt}/${MAX_ATTEMPTS}). Retrying in ${RETRY_DELAY}s..." >&2

        sleep "${RETRY_DELAY}"

    done

    if ! command -v ibrun > /dev/null 2>&1; then
        echo "[ERROR] ibrun is not available." >&2
        return 1
    fi
    echo "[INFO] MPI launcher: $(command -v ibrun)"
    echo "[INFO] Solver:       ${solver}"
    echo "[INFO] Input file:   ${inputFile}"
    echo "[INFO] Working dir:  $(pwd -P)"

    # Use staged executable without modifying global solver
    local solver="${STAGED_SOLVER}"

    echo "[INFO] Launching staged solver: ${solver}"

    # Launch directly and return MPI launcher PID
    ibrun --distribution=block:block "${solver}" "${inputFile}" &
    MPI_PID=$!
}
