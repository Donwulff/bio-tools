#!/bin/sh
set -eu

SCRIPT_DIR=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
python3 "${SCRIPT_DIR}/test_compare_marker_status_sets.py"
python3 "${SCRIPT_DIR}/test_marker_provenance.py"
python3 "${SCRIPT_DIR}/test_marker_crosswalk.py"
python3 "${SCRIPT_DIR}/test_liftover_rejects.py"
python3 "${SCRIPT_DIR}/test_allele_depth.py"
python3 "${SCRIPT_DIR}/test_reference_utils.py"
python3 "${SCRIPT_DIR}/test_liftover_resources.py"
python3 "${SCRIPT_DIR}/test_liftover_backend.py"
python3 "${SCRIPT_DIR}/test_process_supervisor.py"
python3 "${SCRIPT_DIR}/test_liftover_batch.py"
python3 "${SCRIPT_DIR}/test_y_haplo_from_markers.py"
python3 "${SCRIPT_DIR}/test_y_path_rank.py"
python3 "${SCRIPT_DIR}/test_replay_placements.py"
python3 "${SCRIPT_DIR}/test_replay_native_y.py"
python3 "${SCRIPT_DIR}/test_review_y_divergence.py"
python3 "${SCRIPT_DIR}/test_review_y_specificity.py"
python3 "${SCRIPT_DIR}/test_ytree.py"
