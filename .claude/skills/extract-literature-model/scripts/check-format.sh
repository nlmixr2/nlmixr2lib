#!/usr/bin/env bash
# Fail when an R file a commit range adds or changes is not air-formatted.
#
# Checks the COMMITTED content at <to>, never the working tree: the question is
# whether what would be pushed is formatted, and a tree that was formatted after
# the commit answers a different question.
#
# Scope is the R files the range changed, not the whole tree, so that a branch
# is never blocked by formatting it did not introduce.
#
# Usage:
#   check-format.sh [<from-ref> [<to-ref>]]
#
# <from-ref> defaults to the merge base with the repository's base branch, and
# <to-ref> to HEAD.
#
# Exit codes:
#   0  every R file the range changed is formatted (or it changed none)
#   1  at least one is not formatted
#   3  the check could not run: bad ref, no air, git or air failed
set -uo pipefail

die() {
  printf 'check-format: %s\n' "$1" >&2
  exit 3
}

git rev-parse --git-dir >/dev/null 2>&1 || die "not inside a git repository"

# git diff --name-only prints paths from the repository root, so every later
# path test and the archive extraction have to run from there. Run from a
# subdirectory without this and no path resolves, leaving an empty file list
# that reads as "nothing to check".
toplevel=$(git rev-parse --show-toplevel) || die "cannot find the repository root"
cd "$toplevel" || die "cannot enter $toplevel"

to=${2:-HEAD}
git rev-parse --verify --quiet "${to}^{commit}" >/dev/null || die "not a commit: ${to}"

from=${1:-}
if [ -z "$from" ]; then
  for candidate in origin/main origin/master main master; do
    if git rev-parse --verify --quiet "${candidate}^{commit}" >/dev/null; then
      from=$(git merge-base "$candidate" "$to") ||
        die "no merge base between ${candidate} and ${to}"
      break
    fi
  done
  [ -n "$from" ] || die "no base ref found (tried origin/main, origin/master, main, master)"
else
  git rev-parse --verify --quiet "${from}^{commit}" >/dev/null || die "not a commit: ${from}"
fi

work=$(mktemp -d) || die "cannot create a temporary directory"
trap 'rm -rf "$work"' EXIT

# A failed diff must not read as an empty file list, so its status is checked
# rather than piped into a loop whose own status is all that survives.
list=$work/changed
if ! git diff -z --name-only --diff-filter=d "$from" "$to" -- '*.R' '*.r' >"$list"; then
  die "git diff ${from}..${to} failed"
fi

changed=()
while IFS= read -r -d '' path; do
  changed+=("$path")
done <"$list"

if [ ${#changed[@]} -eq 0 ]; then
  printf 'check-format: %s..%s changes no R files; nothing to check\n' \
    "$(git rev-parse --short "$from")" "$(git rev-parse --short "$to")"
  exit 0
fi

command -v air >/dev/null 2>&1 || die \
  "air is not on PATH; install the version CI pins: curl -LsSf https://github.com/posit-dev/air/releases/download/0.11.0/air-installer.sh | sh"

# Export the committed blobs, with air.toml at the export root so air applies
# the repository's own settings and exclusions to them.
archive_paths=("${changed[@]}")
git cat-file -e "${to}:air.toml" 2>/dev/null && archive_paths+=(air.toml)
git archive --format=tar "$to" -- "${archive_paths[@]}" | (cd "$work" && tar -xf -) ||
  die "could not export the committed files at ${to}"

# `--` so a file named `-m.R` or `--help.R` is an operand and not an option.
( cd "$work" && air format --check -- "${changed[@]}" )
status=$?

case $status in
0)
  printf 'check-format: %d R file(s) changed in %s..%s, all formatted\n' \
    "${#changed[@]}" "$(git rev-parse --short "$from")" "$(git rev-parse --short "$to")"
  exit 0
  ;;
1) ;; # air's own "would be reformatted" listing is above
*)
  # 255 covers a parse error and a missing file. Telling the author to run
  # `air format` on a file that does not parse sends them in a circle, so this
  # is an environment failure, not an unformatted verdict.
  die "air exited ${status}; it could not format-check the files above (a parse error, not a formatting difference)"
  ;;
esac

{
  printf '\ncheck-format: the R files listed above are not formatted, so this push is refused.\n'
  # `--` in the suggestion too, not only in the check above: without it a file
  # named `-m.R` is read as an option and the pasted command silently formats
  # nothing. %q alone does not help, because the problem is option parsing
  # rather than word splitting.
  printf 'Format them, then commit the change:\n\n    air format --'
  printf ' %q' "${changed[@]}"
  printf '\n\nThe format-check CI job fails on exactly this, so pushing would only move\nthe failure to CI.\n'
} >&2
exit 1
