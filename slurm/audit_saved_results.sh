#!/bin/bash
#SBATCH --job-name=mdscope_audit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH -p normal_q
#SBATCH -A bevanlab
#SBATCH --output=slurm-out/mdscope/%x-%j.out
#SBATCH --error=slurm-out/mdscope/%x-%j.err
# Saved-data acceptance only. Run from an installed candidate checkout.
set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "${ROOT}"
# shellcheck source=slurm/job_env.sh
source "${ROOT}/slurm/job_env.sh"
mdscope_activate_env
mdscope_preflight
if (($# < 3)); then
    echo 'Usage: sbatch slurm/audit_saved_results.sh CONFIG EXISTING_RESULTS NEW_OUTPUT [BASELINE_REF] [WORKERS ...]' >&2
    exit 2
fi
CONFIG="$(realpath "$1")"
SOURCE="$(realpath "$2")"
OUTPUT="$(realpath -m "$3")"
BASELINE="$(git rev-parse "${4:-429768a}^{commit}")"
CANDIDATE="$(git rev-parse HEAD)"
if [[ -e "${OUTPUT}" ]]; then
    echo "Use a new audit output directory: ${OUTPUT}" >&2
    exit 2
fi
if [[ -n "$(git status --porcelain)" ]]; then
    echo 'Commit/stash checkout changes before production acceptance.' >&2
    exit 2
fi
mkdir -p "${OUTPUT}"
cp "${CONFIG}" "${OUTPUT}/submitted.yaml"
python -m pip freeze > "${OUTPUT}/environment.txt"
printf '%s\n' "${SLURM_JOB_ID:-local}" > "${OUTPUT}/job_id.txt"
printf '%s\n' "${BASELINE}" "${CANDIDATE}" > "${OUTPUT}/revisions.txt"
shift 3
if (($#)); then shift; fi
WORKERS=("${@:-1}")
BASE_WORKTREE="${OUTPUT}/baseline-checkout"
git worktree add --detach "${BASE_WORKTREE}" "${BASELINE}"
# Invoked indirectly by the EXIT trap below.
# shellcheck disable=SC2329
cleanup() {
    git worktree remove "${BASE_WORKTREE}" || true
    if [[ -n "${SLURM_JOB_ID:-}" ]]; then
        sacct -j "${SLURM_JOB_ID}" --parsable2 --units=M \
            --format=JobID,State,ExitCode,Elapsed,AllocCPUS,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite \
            > "${OUTPUT}/sacct-at-exit.txt" || true
        scontrol show job "${SLURM_JOB_ID}" > "${OUTPUT}/scontrol.txt" || true
    fi
}
trap 'cleanup' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
FAILED=0
for VERSION in baseline candidate; do
    IMPLEMENTATION="${ROOT}/src"
    if [[ "${VERSION}" == baseline ]]; then IMPLEMENTATION="${BASE_WORKTREE}/src"; fi
    # The candidate harness measures both implementations. Staging copies are
    # made BEFORE each timer; source products are never modified or linked.
    PYTHONPATH="${IMPLEMENTATION}:${ROOT}" python scripts/benchmark_workflow.py \
        --audit "${OUTPUT}/${VERSION}" --workloads finalization \
        --saved-results "${SOURCE}" --config "${CONFIG}" \
        --workers "${WORKERS[@]}" --repeat 3 --instrument || FAILED=1
 done
if [[ -f "${OUTPUT}/baseline/audit.json" && -f "${OUTPUT}/candidate/audit.json" ]]; then
    python scripts/benchmark_workflow.py --compare \
        "${OUTPUT}/baseline/audit.json" "${OUTPUT}/candidate/audit.json" \
        --comparison-output "${OUTPUT}/comparison.json" --require-parity || FAILED=1
fi
# sacct may not yet contain final batch accounting here. Collect once more
# from the login node after completion, using the persisted job_id.txt.
exit "${FAILED}"
