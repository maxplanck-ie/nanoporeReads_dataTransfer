#!/usr/bin/env bash
#
# install_ont.sh - create a version-named conda env for nanoporeReads_dataTransfer
# (the `ont` command) and install a tagged release into it non-editably. Not
# part of the Python package; a local ops convenience script run after pulling
# a new release.
#
# Usage: ./install_ont.sh [-t <tag>] [-p <prefix>] [-k <n>] [-f] [-h]

set -euo pipefail

usage() {
  cat <<'EOF2'
Usage: install_ont.sh [-t <tag>] [-p <prefix>] [-k <n>] [-f] [-h]

Create a version-named conda env (e.g. ont_v4.6.0) and install
nanoporeReads_dataTransfer into it from a git tag, then prune old versioned envs.

Options:
  -t <tag>     Install this tag instead of the latest reachable tag
               (e.g. v4.5.3). Default: latest tag from `git describe`.
  -p <prefix>  Env name prefix. Default: ont_v
  -k <n>       Number of versioned envs to keep (newest first). Default: 5
  -f           Force: remove the target env first if it already exists.
  -h           Show this help and exit.
EOF2
}

prefix="ont_v"
keep=5
tag=""
force=0

while getopts ":t:p:k:fh" opt; do
  case "$opt" in
    t) tag="$OPTARG" ;;
    p) prefix="$OPTARG" ;;
    k) keep="$OPTARG" ;;
    f) force=1 ;;
    h) usage; exit 0 ;;
    \?) echo "Unknown option: -$OPTARG" >&2; usage; exit 1 ;;
    :) echo "Option -$OPTARG requires an argument" >&2; usage; exit 1 ;;
  esac
done

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$script_dir"

command -v conda >/dev/null 2>&1 || { echo "conda not found on PATH" >&2; exit 1; }
command -v git   >/dev/null 2>&1 || { echo "git not found on PATH" >&2; exit 1; }
# .git is a file (not a dir) in a git worktree, so test with -e.
[ -e .git ] || { echo "$script_dir is not a git repository" >&2; exit 1; }

git fetch --tags --quiet

if [ -z "$tag" ]; then
  tag="$(git describe --tags --abbrev=0)"
fi

if ! git rev-parse "refs/tags/$tag" >/dev/null 2>&1; then
  echo "Tag '$tag' not found (did you git fetch --tags?)" >&2
  exit 1
fi

version="${tag#v}"
envname="${prefix}${version}"

# Build from a throwaway worktree at the tag rather than checking out this
# repo in place - avoids touching the caller's working tree (which may hold
# this very script, absent from older tags) or requiring it to be clean.
# The package version comes from setuptools_scm, which reads the tag from
# the worktree's git metadata.
worktree_dir="$(mktemp -d "${TMPDIR:-/tmp}/ont_install_${version}.XXXXXX")"
cleanup() { git worktree remove --force "$worktree_dir" >/dev/null 2>&1 || rm -rf "$worktree_dir"; }
trap cleanup EXIT

echo "Checking out $tag into $worktree_dir..."
git worktree add --quiet --detach "$worktree_dir" "$tag"

env_exists=0
conda env list | awk '{print $1}' | grep -qx "$envname" && env_exists=1

if [ "$force" -eq 1 ]; then
  # Unconditional: env listings can lag behind actual env directories on
  # some shared filesystems, so don't trust env_exists alone to decide
  # whether removal is needed - just make removal a no-op if absent.
  echo "Removing existing env $envname (forced, if present)..."
  conda env remove -n "$envname" --yes >/dev/null 2>&1 || true
elif [ "$env_exists" -eq 1 ]; then
  echo "Env '$envname' already exists. Use -f to remove and recreate it." >&2
  exit 1
fi

# Only python and pip are needed here: the Python dependencies come from
# pyproject.toml, and the snakemake rules build their own conda envs at
# run time (so `conda` must also be on PATH when `ont` runs).
echo "Creating env $envname..."
conda create --yes --name "$envname" --override-channels -c conda-forge "python=3.12" pip

echo "Installing nanoporeReads_dataTransfer $tag into $envname..."
conda run --no-capture-output -n "$envname" pip install "$worktree_dir"

echo "Pruning old '$prefix*' envs, keeping newest $keep..."
mapfile -t old_envs < <(
  conda env list | awk '{print $1}' \
    | grep -E "^${prefix}[0-9]" \
    | sort -Vr \
    | tail -n +"$((keep + 1))"
)
for old in "${old_envs[@]:-}"; do
  [ -z "$old" ] && continue
  echo "Removing old env: $old"
  conda env remove -n "$old" --yes
done

cat <<EOF2

Installed nanoporeReads_dataTransfer $tag into env '$envname'.
To use it: conda activate $envname
Remember to restart your ont process in the new env.
EOF2
