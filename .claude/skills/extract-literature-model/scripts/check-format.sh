#!/usr/bin/env bash
# Fail when an R file this branch changed is not air-formatted.
#
# The extraction skill has told tasks to run `air format` since the gate was
# written, and the `format-check` CI job fails on unformatted R code. Ng 2022's
# three model files still reached a consolidation branch unformatted, because an
# instruction in prose is not a gate: nothing refused the push. This is the
# refusal.
#
# Scope is the R files the branch changed against its merge base, not the whole
# tree: a task must not be blocked by formatting it did not introduce, and the
# repository is not uniformly formatted.
#
# Usage:
#   check-format.sh [base-ref] [-- path...]
#
# Exit codes:
#   0  every changed R file is formatted (or the branch changed none)
#   1  at least one changed R file is unformatted
#   3  environment problem: not a git repository, or `air` is unavailable
set -uo pipefail

die() {
  printf 'check-format: %s\n' "$1" >&2
  exit 3
}

git rev-parse --git-dir >/dev/null 2>&1 || die "not inside a git repository"

base=${1:-}
if [ -z "$base" ]; then
  # The task branch's fork point. origin/main is the repository's base; fall
  # back to main where origin is not configured, as in a bare test fixture.
  for candidate in origin/main origin/master main master; do
    if git rev-parse --verify --quiet "$candidate" >/dev/null; then
      base=$candidate
      break
    fi
  done
fi
[ -n "$base" ] || die "no base ref found (tried origin/main, origin/master, main, master)"

merge_base=$(git merge-base HEAD "$base" 2>/dev/null) || merge_base=$base

# -z plus a NUL read: model and vignette paths are ASCII today, but a path with
# a space would otherwise split into two nonexistent files and pass vacuously.
changed=()
while IFS= read -r -d '' path; do
  case $path in
  *.R | *.r) [ -f "$path" ] && changed+=("$path") ;;
  esac
done < <(git diff -z --name-only --diff-filter=d "$merge_base" -- 2>/dev/null)

if [ ${#changed[@]} -eq 0 ]; then
  echo "check-format: no changed R files against ${base}; nothing to check"
  exit 0
fi

command -v air >/dev/null 2>&1 || die \
  "air is not on PATH; install the version CI pins: curl -LsSf https://github.com/posit-dev/air/releases/download/0.11.0/air-installer.sh | sh"

if air format --check "${changed[@]}"; then
  printf 'check-format: %d changed R file(s) formatted\n' "${#changed[@]}"
  exit 0
fi

cat >&2 <<EOF

check-format: the R files listed above are not formatted, so this push is
refused. Format them and amend nothing -- make a new commit:

    air format ${changed[*]}

The format-check CI job fails on exactly this, so pushing would only move the
failure to CI.
EOF
exit 1
