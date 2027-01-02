#!/usr/bin/env bash
# Offline known-answer tests for check-format.sh and the pre-push hook.
#
# Each case builds a throwaway git repository in a temporary directory, so
# nothing here touches the checkout it runs in. Run directly:
#
#   bash .claude/skills/extract-literature-model/scripts/test-check-format.sh
#
# Exits 1 on the first failed expectation, which fails the CI step.
set -uo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
check=$here/check-format.sh
hook=$here/hooks/pre-push

fails=0
ok() { printf '  ok   %s\n' "$1"; }
bad() {
  printf '  FAIL %s\n' "$1" >&2
  fails=$((fails + 1))
}

expect_status() {
  local label=$1 expected=$2 actual=$3
  if [ "$actual" -eq "$expected" ]; then
    ok "$label (exit $actual)"
  else
    bad "$label: expected exit $expected, got $actual"
  fi
}

# A PATH holding everything the scripts need EXCEPT air, so the air-missing
# case exercises the air branch. Emptying PATH instead makes the shell unable
# to find `bash` itself and the case exits 127 without running the script --
# which is an exit code no branch of the gate produces, so it would look like a
# failure of the gate rather than of the harness.
airless_path() {
  local dir=$1 tool src
  mkdir -p "$dir"
  for tool in bash sh git cat mktemp rm dirname; do
    src=$(command -v "$tool" 2>/dev/null) || continue
    ln -sf "$src" "$dir/$tool"
  done
  printf '%s' "$dir"
}

# A repository with `main` as the base and a branch holding $1 as its content.
make_repo() {
  local content=$1 dir
  dir=$(mktemp -d)
  git -C "$dir" init -q -b main
  git -C "$dir" config user.email test@example.invalid
  git -C "$dir" config user.name "check-format test"
  printf 'x <- 1\n' >"$dir/untouched.R"
  git -C "$dir" add -A
  git -C "$dir" commit -q -m "base"
  git -C "$dir" checkout -q -b task
  printf '%s' "$content" >"$dir/model.R"
  git -C "$dir" add -A
  git -C "$dir" commit -q -m "task work"
  printf '%s' "$dir"
}

echo "check-format.sh"

# air's own formatting of this snippet, so the check must accept it.
formatted='foo <- function() {
  x <- 1
  x + 1
}
'
# Extra internal spacing that air rewrites; deliberately not merely indentation
# so the case does not depend on one narrow rule.
unformatted='foo<-function(){
x<-1
      x+1
}
'

if ! command -v air >/dev/null 2>&1; then
  echo "  air not on PATH: running only the cases that do not need it" >&2
  repo=$(make_repo "$formatted")
  (cd "$repo" && PATH=/nonexistent bash "$check" >/dev/null 2>&1)
  expect_status "air missing is an environment error, not a pass" 3 $?
  rm -rf "$repo"
else
  repo=$(make_repo "$formatted")
  (cd "$repo" && bash "$check" >/dev/null 2>&1)
  expect_status "formatted changed file passes" 0 $?
  rm -rf "$repo"

  repo=$(make_repo "$unformatted")
  (cd "$repo" && bash "$check" >/dev/null 2>&1)
  expect_status "unformatted changed file fails" 1 $?
  rm -rf "$repo"

  # The guarantee that keeps the gate from blocking work it did not cause:
  # an unformatted file already on the base is not the branch's problem.
  repo=$(mktemp -d)
  git -C "$repo" init -q -b main
  git -C "$repo" config user.email test@example.invalid
  git -C "$repo" config user.name "check-format test"
  printf '%s' "$unformatted" >"$repo/legacy.R"
  git -C "$repo" add -A
  git -C "$repo" commit -q -m "base with unformatted legacy file"
  git -C "$repo" checkout -q -b task
  printf 'Sys.time()\n' >"$repo/notes.txt"
  git -C "$repo" add -A
  git -C "$repo" commit -q -m "change no R files"
  (cd "$repo" && bash "$check" >/dev/null 2>&1)
  expect_status "pre-existing unformatted file on the base is not flagged" 0 $?
  rm -rf "$repo"

  repo=$(make_repo "$formatted")
  stub=$(airless_path "$(mktemp -d)/bin")
  (cd "$repo" && PATH=$stub "$BASH" "$check" >/dev/null 2>&1)
  expect_status "air missing is an environment error, not a pass" 3 $?
  rm -rf "$repo" "$(dirname "$stub")"
fi

outside=$(mktemp -d)
(cd "$outside" && bash "$check" >/dev/null 2>&1)
expect_status "outside a git repository is an environment error" 3 $?
rm -rf "$outside"

echo "hooks/pre-push"

if command -v air >/dev/null 2>&1; then
  repo=$(make_repo "$unformatted")
  (cd "$repo" && bash "$hook" >/dev/null 2>&1)
  expect_status "hook refuses an unformatted branch" 1 $?
  rm -rf "$repo"

  repo=$(make_repo "$formatted")
  (cd "$repo" && bash "$hook" >/dev/null 2>&1)
  expect_status "hook allows a formatted branch" 0 $?
  rm -rf "$repo"

  # Exit 3 from the check must become a refusal, not a pass: "could not check"
  # is not "clean".
  repo=$(make_repo "$formatted")
  stub=$(airless_path "$(mktemp -d)/bin")
  (cd "$repo" && PATH=$stub "$BASH" "$hook" >/dev/null 2>&1)
  expect_status "hook refuses when the check cannot run" 1 $?
  rm -rf "$repo" "$(dirname "$stub")"
else
  echo "  air not on PATH: hook cases skipped" >&2
fi

if [ "$fails" -ne 0 ]; then
  printf '\n%d check(s) failed\n' "$fails" >&2
  exit 1
fi
echo
echo "all checks passed"
