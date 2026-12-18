#!/bin/bash
# Starts the bigfish-pypeline app on macOS: double-click this file in Finder.

# The conda environment that holds bigfish-pypeline.
ENV_NAME="bigfish-msp"
if [ -n "${BIGFISH_PYPELINE_ENV:-}" ]; then
    ENV_NAME="$BIGFISH_PYPELINE_ENV"
fi

# Shows a problem, waits for Enter when there is a window to read it in, and stops.
stop_with_problem() {
    echo
    for line in "$@"; do
        echo "$line"
    done
    if [ -t 0 ]; then
        echo
        read -r -p "Press Enter to close this window. " _
    fi
    exit "${EXIT_CODE:-1}"
}

# Loads conda's shell set-up from an installation folder; fails if the folder holds none.
load_conda_from() {
    [ -f "$1/etc/profile.d/conda.sh" ] || return 1
    . "$1/etc/profile.d/conda.sh"
}

# Loads conda's shell set-up for a given `conda` program (in `bin/` or `condabin/`).
load_conda_for_program() {
    [ -x "$1" ] || return 1
    load_conda_from "$(dirname "$(dirname "$1")")" && return 0
    eval "$("$1" shell.bash hook 2>/dev/null)" && type conda >/dev/null 2>&1
}

echo "Starting bigfish-pypeline. The app will open in your web browser in a moment."
echo "Keep this window open while you use the app. Closing it, or pressing Ctrl+C here, stops the app."
echo "A batch that has already started keeps running after the app stops; to stop a batch, use Cancel on the Batch page."
echo

# Usual installation folders, Miniforge first.
found=""
for place in \
    "$HOME/miniforge3" \
    "$HOME/mambaforge" \
    "$HOME/miniconda3" \
    "$HOME/anaconda3" \
    "/opt/homebrew/Caskroom/miniforge/base" \
    "/usr/local/Caskroom/miniforge/base"; do
    if load_conda_from "$place"; then
        found="yes"
        break
    fi
done
if [ -z "$found" ] && [ -n "${CONDA_EXE:-}" ] && load_conda_for_program "$CONDA_EXE"; then
    found="yes"
fi
if [ -z "$found" ] && conda_program="$(command -v conda)" && load_conda_for_program "$conda_program"; then
    found="yes"
fi
if [ -z "$found" ]; then
    stop_with_problem \
        "Problem: conda was not found on this computer, so the app cannot start." \
        "bigfish-pypeline needs Miniforge, which provides conda. Download it from https://conda-forge.org/download/" \
        "then set up bigfish-pypeline as described under Installation in README.md, in the bigfish-pypeline folder."
fi

if ! conda activate "$ENV_NAME"; then
    stop_with_problem \
        "Problem: the conda environment $ENV_NAME was not found, so the app cannot start." \
        "Create it as described under Installation in README.md, in the bigfish-pypeline folder."
fi

command_path="${CONDA_PREFIX:-}/bin/bigfish-pypeline"
if [ -z "${CONDA_PREFIX:-}" ] || [ ! -x "$command_path" ]; then
    stop_with_problem \
        "Problem: the conda environment $ENV_NAME does not hold the bigfish-pypeline command, so the app cannot start." \
        "Set up the environment again as described under Installation in README.md, in the bigfish-pypeline folder."
fi

"$command_path" app "$@"
EXIT_CODE=$?
if [ "$EXIT_CODE" -ne 0 ]; then
    stop_with_problem "The app stopped because of a problem; the message above says what went wrong."
fi
exit 0
