#!/usr/bin/env bash
set -euo pipefail
export HOME="${COTRA_RESULTS_DIR:-/results}"
mkdir -p "$HOME" "${COTRA_DATA_DIR:-/data}"
exec R --vanilla -q -e 'options(shiny.host=Sys.getenv("COTRA_HOST","0.0.0.0"), shiny.port=as.integer(Sys.getenv("COTRA_PORT","3838"))); CoTRA::runCoTRA(install_missing=FALSE, ask=FALSE, launch.browser=FALSE)'
